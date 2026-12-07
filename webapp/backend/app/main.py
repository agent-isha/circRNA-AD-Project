"""FastAPI backend for circRNA-AD Predictor. Prediction only: nothing is trained or tuned here.

The frozen research model is loaded once when this module is imported (once per server process). If loading
or any artifact check fails, the server still starts, reports the exact reason on /api/health and /api/model,
and refuses predictions with 503 instead of guessing.
"""

from __future__ import annotations

import logging
import os
import platform
import re
import time
import warnings
from contextlib import asynccontextmanager
from dataclasses import asdict

import sklearn
from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, PlainTextResponse, Response
from pydantic import BaseModel, Field

from app import devtools
from app.constants import DISCLAIMER
from app.diagnostics import APP_VERSION, Stats
from app.model import MODEL_DIR, ModelState, Predictor, load_model
from app.paths import SERVABLE
from app.report import build_pdf
from app.validation import (CELL_TYPE_LABEL, MAX_CSV_BYTES, MAX_SAMPLES, SUPPORTED_CELL_TYPE, SampleInput, parse_csv,
                            validate)

# The saved pipeline was fitted on arrays; it is called with a named DataFrame in the same column order.
warnings.filterwarnings("ignore", message="X has feature names, but DetectionFilter was fitted without feature names")

log = logging.getLogger("circrna")
if not log.handlers:
    _h = logging.StreamHandler()
    _h.setFormatter(logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", datefmt="%H:%M:%S"))
    log.addHandler(_h)
    log.setLevel(logging.INFO)
    log.propagate = False

MAX_BODY_BYTES = MAX_CSV_BYTES + 500_000  # whole request, checked before parsing
TOP_N = 15

log.info("[STARTUP] FastAPI application starting (circRNA-AD Predictor %s, Python %s, scikit-learn %s)",
         APP_VERSION, platform.python_version(), sklearn.__version__)
STATE: ModelState = load_model(MODEL_DIR)
predictor: Predictor | None = STATE.predictor  # kept for tests and scripts
ALL_INPUTS = STATE.predictor.input_set if STATE.loaded else set()
stats = Stats()


@asynccontextmanager
async def lifespan(_app: FastAPI):
    if STATE.loaded:
        log.info("[STARTUP] Ready: model loaded, %d features, dev tools %s", len(STATE.predictor.features),
                 "ON" if devtools.dev_tools_enabled() else "off")
    else:
        log.error("[STARTUP] Started WITHOUT a model; predictions will return 503. Reason: %s", STATE.error)
    yield
    log.info("[STARTUP] Shutting down")


app = FastAPI(title="circRNA-AD Predictor API", version=APP_VERSION, lifespan=lifespan)
_origins = os.getenv("ALLOWED_ORIGINS")
app.add_middleware(
    CORSMiddleware,
    # Explicit list in production; in development any localhost port (Vite may use 5173, 5174, ...).
    allow_origins=_origins.split(",") if _origins else [],
    allow_origin_regex=None if _origins else r"^https?://(localhost|127\.0\.0\.1)(:\d+)?$",
    allow_methods=["GET", "POST"], allow_headers=["Content-Type", "X-Dev-Tools"])
app.include_router(devtools.router)


@app.middleware("http")
async def guard_and_count(request: Request, call_next):
    size = request.headers.get("content-length")
    if size and size.isdigit() and int(size) > MAX_BODY_BYTES:
        stats.error(request.method, request.url.path, 413, "request body too large")
        log.warning("[API] %s %s refused: body %s bytes > limit %d", request.method, request.url.path, size, MAX_BODY_BYTES)
        return JSONResponse({"detail": {"message": f"Request is larger than {MAX_BODY_BYTES // 1_000_000} MB."}}, 413)
    response = await call_next(request)
    if response.status_code >= 400 and request.url.path.startswith("/api/"):  # ignore favicon/probe noise
        stats.error(request.method, request.url.path, response.status_code, f"HTTP {response.status_code}")
        log.warning("[API] %s %s -> %d", request.method, request.url.path, response.status_code)
    return response


@app.exception_handler(Exception)
async def unexpected_error(request: Request, exc: Exception):
    # Full traceback in the server log; the client gets the error type only (no paths or data).
    log.exception("[ERROR] Unhandled %s on %s %s", type(exc).__name__, request.method, request.url.path)
    stats.error(request.method, request.url.path, 500, type(exc).__name__)
    return JSONResponse({"detail": {"message": f"Internal server error ({type(exc).__name__}). "
                                               "Details are in the backend log.", "code": "internal_error"}}, 500)


def model() -> Predictor:
    if not STATE.loaded:
        raise HTTPException(503, detail={"message": f"Model is not loaded: {STATE.error}", "code": "model_not_loaded"})
    return STATE.predictor


class SamplePayload(BaseModel):
    sample_id: str = Field(max_length=200)
    cell_type: str | None = Field(default=None, max_length=50)
    unit: str = Field(max_length=50)
    total_mapped_reads: float | int | str | None
    values: dict[str, float | int | str | None] = Field(max_length=20_000)


class PredictRequest(BaseModel):
    samples: list[SamplePayload] = Field(min_length=1, max_length=MAX_SAMPLES)


class CsvRequest(BaseModel):
    csv_text: str = Field(max_length=MAX_CSV_BYTES)


def classify(p: float) -> str:
    # Strictly greater, matching the saved model's own predict() (decision value > 0).
    return "AD-class" if p > model().card["threshold"] else "Control-class"


def run(sample: SampleInput) -> dict:
    m = model()
    v = validate(sample, m.card, m.input_set)
    out = {"sample_id": v.sample_id, "valid": v.ok, "issues": [asdict(i) for i in v.issues], "unit": sample.unit,
           "cell_type": (sample.cell_type or "").strip(),
           "out_of_range": v.out_of_range, "profile": v.profile}
    if not v.ok:
        return out
    pred = m.predict(v.counts, v.total_mapped_reads)
    out.update(probability=pred["probability"], classification=classify(pred["probability"]),
               total_mapped_reads=v.total_mapped_reads, n_detected=int((v.counts > 0).sum()),
               top_contributions=[asdict(c) for c in pred["contributions"][:TOP_N]],
               other_contribution=float(sum(c.contribution for c in pred["contributions"][TOP_N:])),
               intercept=m.intercept)
    return out


def run_all(samples: list[SampleInput], source: str) -> list[dict]:
    model()  # 503 before doing any work if the model is missing
    results = [run(s) for s in samples]
    ok = [r for r in results if r["valid"]]
    stats.prediction(len(ok), len(results) - len(ok))
    if len(ok) < len(results):
        log.info("[PREDICTION] Input validation: %d of %d sample(s) refused (%s)", len(results) - len(ok), len(results),
                 "; ".join(sorted({i["message"][:60] for r in results if not r["valid"] for i in r["issues"]
                                   if i["level"] == "error"}))[:300])
    if ok:
        log.info("[PREDICTION] Input validation successful for %d sample(s)", len(ok))
        log.info("[PREDICTION] Prediction completed (%s): %d sample(s), %d AD-class, probabilities %s", source, len(ok),
                 sum(r["classification"] == "AD-class" for r in ok),
                 ", ".join(f"{r['probability']:.3f}" for r in ok[:10]) + (" ..." if len(ok) > 10 else ""))
    return results


def to_input(s: SamplePayload) -> SampleInput:
    return SampleInput(s.sample_id, s.unit, s.total_mapped_reads, s.values, s.cell_type)


def model_status() -> dict:
    status = {"loaded": STATE.loaded, "error": STATE.error, "preprocessing_verified": STATE.preprocessing_verified,
              "checks": STATE.checks, "artifact": {k: v for k, v in STATE.artifact.items() if k != "sha256"},
              "loaded_at": STATE.loaded_at}
    if STATE.loaded:
        pipe = STATE.predictor.pipeline
        status.update(model_type=f"{type(pipe).__name__}: " + " -> ".join(type(s).__name__ for _, s in pipe.steps),
                      classifier=type(pipe.named_steps["clf"]).__name__, feature_count=len(STATE.predictor.features),
                      n_inputs=len(STATE.predictor.all_inputs),
                      n_after_detection_filter=int(pipe.named_steps["detect"].get_support().sum()),
                      threshold=STATE.predictor.card["threshold"])
    return status


@app.api_route("/", methods=["GET", "HEAD"])
def root() -> dict:
    """The backend is an API only; the web page is served by the frontend (Vite)."""
    return {"service": "circRNA-AD Predictor API", "status": "ok" if STATE.loaded else "degraded",
            "version": APP_VERSION, "model_loaded": STATE.loaded,
            "note": "This is the backend API. Open the frontend URL printed by `npm run dev` to use the app.",
            "docs": "/docs", "health": "/api/health"}


_last_health_log = {"at": 0.0, "ok": None}


@app.get("/api/health")
def health() -> JSONResponse:
    stats.health()
    ok = STATE.loaded
    now = time.time()
    if ok != _last_health_log["ok"] or now - _last_health_log["at"] > 60:  # avoid one log line per poll
        log.info("[API] Health check %s", "successful" if ok else f"DEGRADED: {STATE.error}")
        _last_health_log.update(at=now, ok=ok)
    body = {"status": "ok" if ok else "degraded", "model_loaded": ok, "version": APP_VERSION,
            "model_sha256": STATE.artifact.get("sha256"), "error": STATE.error,
            "uptime_s": round(now - stats.started_at, 1)}
    return JSONResponse(body, 200 if ok else 503)


@app.get("/api/model")
def model_info() -> dict:
    c = model().card
    log.info("[API] Model information requested")
    return {k: c[k] for k in ("model_name", "trained_on", "genome", "transform", "units_accepted", "threshold",
                              "threshold_justification", "cv_performance", "cv_auc_ci95", "permutation_p",
                              "train_total_mapped_reads", "train_detected_features")} | {
        "supported_cell_type": {"code": SUPPORTED_CELL_TYPE, "label": CELL_TYPE_LABEL},
        "features": [{k: f[k] for k in ("feature_id", "host_gene", "hg38_id", "weight", "train_detected_fraction")}
                     for f in c["features"]], "disclaimer": DISCLAIMER, "status": model_status()}


@app.get("/api/diagnostics")
def diagnostics() -> dict:
    return {"backend": "online", "version": APP_VERSION, "server_time": time.time(),
            "build": {"app_version": APP_VERSION, "python": platform.python_version(),
                      "scikit_learn": sklearn.__version__, "model_sha256_short": STATE.artifact.get("sha256_short")},
            "model": model_status(), "stats": stats.snapshot(), "dev_tools_enabled": devtools.dev_tools_enabled()}


@app.get("/api/pipeline-status")
def pipeline_status() -> dict:
    return devtools.pipeline_status() | {"dev_tools_enabled": devtools.dev_tools_enabled(),
                                         "servable_artifacts": sorted(SERVABLE)}


@app.get("/api/template.csv", response_class=PlainTextResponse)
def template() -> Response:
    model()
    return Response((MODEL_DIR / "template.csv").read_text(), media_type="text/csv",
                    headers={"Content-Disposition": "attachment; filename=circRNA_AD_template.csv"})


@app.post("/api/predict")
def predict(req: PredictRequest) -> dict:
    log.info("[PREDICTION] JSON request received: %d sample(s)", len(req.samples))
    ids = [s.sample_id for s in req.samples]
    file_issues = [{"level": "error", "message": "Duplicate sample_id values."}] if len(set(ids)) != len(ids) else []
    if file_issues:
        log.info("[PREDICTION] Request refused: duplicate sample_id values")
    results = [] if file_issues else run_all([to_input(s) for s in req.samples], "manual/JSON")
    return {"file_issues": file_issues, "results": results, "disclaimer": DISCLAIMER}


@app.post("/api/predict-csv")
def predict_csv(req: CsvRequest) -> dict:
    model()
    samples, issues = parse_csv(req.csv_text)
    log.info("[PREDICTION] CSV uploaded: %d bytes, %d sample row(s)", len(req.csv_text.encode()), len(samples))
    blocked = any(i.level == "error" for i in issues)
    if blocked:
        log.info("[PREDICTION] CSV refused: %s", "; ".join(i.message for i in issues if i.level == "error")[:300])
    return {"file_issues": [asdict(i) for i in issues], "results": [] if blocked else run_all(samples, "CSV"),
            "disclaimer": DISCLAIMER}


class CsvReportRequest(CsvRequest):
    sample_id: str = Field(max_length=200)


def safe_filename(sample_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]", "_", sample_id)[:60] or "sample"


def pdf_response(sample: SampleInput) -> Response:
    """Recomputes the prediction from the inputs (the client's result is never trusted) and returns a PDF."""
    result = run(sample)
    if not result["valid"]:
        log.info("[REPORT] Refused: input not valid")
        raise HTTPException(422, detail={"message": "Input is not valid; no report generated.", "issues": result["issues"]})
    pdf = build_pdf(result, model().card)
    stats.report()
    log.info("[REPORT] PDF generated (%d bytes, probability %.3f)", len(pdf), result["probability"])
    return Response(pdf, media_type="application/pdf",
                    headers={"Content-Disposition": f"attachment; filename=circRNA_AD_report_{safe_filename(result['sample_id'])}.pdf"})


@app.post("/api/report")
def report(sample: SamplePayload) -> Response:
    return pdf_response(to_input(sample))


@app.post("/api/report-csv")
def report_csv(req: CsvReportRequest) -> Response:
    model()
    samples, issues = parse_csv(req.csv_text)
    if any(i.level == "error" for i in issues):
        raise HTTPException(422, detail={"message": "CSV is not valid; no report generated.", "issues": [asdict(i) for i in issues]})
    match = [s for s in samples if s.sample_id == req.sample_id]
    if not match:
        raise HTTPException(404, detail={"message": "That sample_id was not found in the CSV."})
    return pdf_response(match[0])
