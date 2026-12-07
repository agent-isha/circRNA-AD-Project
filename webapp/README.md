# circRNA-AD Predictor

An academic research prototype that estimates an Alzheimer's disease (AD) class probability from circRNA expression,
using the **final Elastic-Net model from this research project** (`final_research_results/Machine_Learning/final_model/`).

> This application is an academic research prototype. Its output represents a machine-learning model estimate and is
> not a clinically validated diagnosis or medical recommendation.

## What it does

1. **Input:** choose the cell type (only temporal-cortex pyramidal neurons are supported), then enter values for the
   model's 139 circRNAs by hand, or upload a CSV (one row per sample, up to 100).
2. **Validation:** the backend checks feature names, duplicates, missing values, units and library size. It also checks
   whether the sample looks like the training data. If anything is wrong, it explains the problem and does **not**
   predict.
3. **Prediction:** values are converted exactly as in training and passed to the saved scikit-learn pipeline.
4. **Results:** the AD-class probability, the model output at the pre-specified 0.5 threshold, a probability chart,
   the top 15 contributing circRNAs (with values and contributions), the validation status, and a PDF report.

Nothing is trained, tuned or stored by the app.

## The model (from the research project)

| | |
|---|---|
| Model | Elastic-Net logistic regression (`C = 1.0`, `l1_ratio = 0.2`) |
| Training data | GSE218203: 83 laser-captured temporal-cortex pyramidal-neuron samples (43 AD, 40 control) |
| Pipeline | 8,381 circRNAs → detection filter (254 kept) → standardisation → Elastic-Net; **139** circRNAs have non-zero weight |
| Cross-validated performance | ROC-AUC 0.72 (95% CI 0.62–0.83), balanced accuracy 0.64, sensitivity 0.65, specificity 0.63 |
| Threshold | 0.5, fixed before any results were seen; never tuned |
| Limitations | Not tested on independent data; probabilities not calibrated; trained on one cell type from one study |

### Exact preprocessing

The app accepts **raw back-splice read counts** or **RPM** (reads × 10⁶ / total mapped reads), plus each sample's
**total mapped reads**. RPM is converted back to whole read counts, and inputs that don't give whole counts are rejected.
Every value then goes through the training transform:

```
log2((count + 0.5) / (total_mapped_reads + 1) * 1e6)
```

The other 8,242 pipeline inputs are filled with the sample's zero-read value. They are either removed by the detection
filter or multiplied by a zero weight, so they cannot change the result. The tests confirm that the app reproduces the
saved model's output on all 83 training samples (difference < 1e-12).

**Contribution** of a circRNA = model weight × standardised log2 value, in log-odds. All 139 contributions plus the
intercept add up to the model's log-odds.

### Out-of-distribution rules (fixed in advance)

| Check | Warning | Refused |
|---|---|---|
| Total mapped reads | outside the training range (43.3M–111.4M) | below half the minimum or above twice the maximum |
| Model circRNAs detected (count > 0) | outside 16–95 | fewer than 8 |
| circRNA value outside its training range | 1–13 circRNAs | more than 13 (10%) |
| Whole-profile similarity to the training neurons (Spearman correlation with the training mean; RMS z-score distance) | — | less similar than every training sample was when scored against the other 82 (correlation < 0.091 or distance > 1.456) |

All 83 training samples pass these checks.

### Cell-type rule

Every sample must declare its **cell type** (a form field, and the `cell_type` CSV column). Only `TCPY`
(laser-captured temporal-cortex pyramidal neurons, the training cell type) is accepted; anything else is refused.

Why: in testing on real samples (`test_data/`), the data checks above refused both blood (PBMC) samples, one
fibroblast and one motor-cortex sample. They did **not** catch both dopamine-neuron (SNDA) samples or the other
fibroblast, which were predicted "AD-class" with high probability even though all were controls. The 139 circRNAs
cannot reliably tell cell types apart. The app can't verify the declared cell type, so a wrongly labelled sample can
still get through: the declaration makes the model's scope explicit and stops accidental misuse.

### Test data

`test_data/` holds blinded CSVs built from real public GSE218203 samples (`backend/scripts/make_test_data.py`),
with the truth in `answer_key.csv`:

- `A_training_donors.csv`: 10 training donors (in-sample, so results are optimistic).
- `B_unseen_motor_neurons.csv`: 3 unseen control motor-cortex neurons.
- `C_other_cell_types.csv`: blood, fibroblast and dopamine-neuron controls (outside the model's scope).

Each file's `cell_type` column holds the sample's real cell type, so files B and C are refused by the cell-type rule.
To see how the data checks alone behave, change their `cell_type` to `TCPY`.

No unseen AD sample exists in this dataset, so none of these files tests AD detection on new people.

## Project layout

```
webapp/
├── backend/
│   ├── app/
│   │   ├── main.py            FastAPI routes
│   │   ├── model.py           loads the saved pipeline, transform, prediction, contributions
│   │   ├── validation.py      CSV parsing, input and out-of-distribution checks
│   │   ├── report.py          PDF report (reportlab)
│   │   └── ml_components.py   copy of the research pipeline classes (needed to load the model)
│   ├── model/                 final_model.joblib, model_card.json, template.csv, example_sample.json
│   ├── scripts/export_model.py  copies the model from the research project and writes the card and template
│   ├── scripts/verify_pipeline.py  read-only research-vs-app verification (writes verification/*.json)
│   └── tests/
└── frontend/                  React + Vite + Tailwind CSS + Plotly
    └── src/ (App.jsx, api.js, components/, lib/validate.js, test/)
```

## Run locally

Requirements: Python 3.11+ and Node.js 20+. Ports are set once in `webapp/dev.env` (backend `127.0.0.1:8002`,
frontend `5173`); the scripts and `vite.config.js` all read that file. An environment variable with the same name
overrides it for one run, e.g. `BACKEND_PORT=8003 ./start_backend.sh` and `BACKEND_PORT=8003 ./start_frontend.sh`.

**One-time setup** (skip if `backend/.venv` and `frontend/node_modules` already exist):

```bash
cd webapp/backend && python3 -m venv .venv && .venv/bin/pip install -r requirements-dev.txt
cd ../frontend && npm install
```

**Start** (two terminals, both from `webapp/`):

```bash
./start_backend.sh     # FastAPI on http://127.0.0.1:8002, dev tools on
./start_frontend.sh    # Vite on http://localhost:5173 (or 5174... if taken); /api is proxied to 8002
```

If the frontend shows "Cannot reach the backend at http://127.0.0.1:8002", the backend is not running on the port in
`dev.env`. In production there is no proxy: set `VITE_API_URL` (frontend) and `ALLOWED_ORIGINS` (backend).

### Pages

* **Predictor**: manual input or CSV upload, probability, class at the frozen 0.5 threshold, contributions, PDF.
* **System Diagnostics & Test Monitor**: backend online/offline, health, model loaded, model type and feature count,
  startup artifact checks, prediction/error counters for the running process, and live pytest results.
* **ML Pipeline Status**: the 8 verification stages from `verify_pipeline.sh`, with their evidence and report links.

### Tests and verification

```bash
./run_tests.sh               # backend pytest -v, then frontend Vitest; prints every test and its result
./run_tests.sh --backend     # backend only (extra arguments go to pytest, e.g. -k report)
./verify_model.sh            # app model artifacts + genuine inference smoke test (verification/model_report.json)
./verify_pipeline.sh         # full chain: cleaned data -> preprocessing -> features -> model -> inference -> evaluation
```

Every pytest run (terminal, VS Code test explorer, or the dashboard button) writes its progress to
`backend/test_results/` via `backend/tests/conftest.py`, so the diagnostics page shows the real results, including a
run still in progress. In VS Code, run `./run_tests.sh` in the integrated terminal, or point the Python test explorer at
`webapp/backend` (pytest, `tests/`).

### Logs

The backend prints tagged lines for real events only: `[STARTUP]`, `[MODEL]`, `[PREPROCESSING]`, `[API]`,
`[PREDICTION]`, `[REPORT]`, `[DEV]`, `[ERROR]`. Uploaded values and whole files are never logged (counts, sizes and
probabilities only). Health checks are logged when the status changes and at most once a minute.

### Development-only tools

`/api/dev/*` (run the fixed pytest command, run pipeline verification, open allow-listed report files) works only
when `CIRCRNA_DEV_TOOLS=1` (set by `start_backend.sh`), only for requests from this computer, and only with the
`X-Dev-Tools` header. The browser never sends a command or a file path. Do not set `CIRCRNA_DEV_TOOLS` on a public
server; without it these endpoints return 403.

### Professor demonstration (about 5 minutes)

1. Terminal 1: `./start_backend.sh`. Point out the `[MODEL] Model loaded successfully`, `[MODEL] Feature count
   verified` and `[PREPROCESSING] Artifacts verified` lines.
2. Terminal 2: `./start_frontend.sh`, then open the printed URL.
3. **System Diagnostics & Test Monitor**: Backend *Online*, API health *ok*, model *Loaded*, 139 features,
   preprocessing *Verified*, all startup checks *OK*.
4. Press **Run backend tests** (or run `./run_tests.sh --backend` in a terminal) and watch the tests complete live.
5. **ML Pipeline Status** → **Run verification**: all 8 stages, e.g. app inference equals the saved research pipeline
   on all 83 training donors, and the app model is byte-identical to the research model.
6. **Predictor** → CSV upload → `test_data/manual_check_20_donors.csv` → Predict. The probabilities match
   `test_data/manual_check_answer_key.csv` (`app_probability_expected`). Explain honestly: these donors were in
   training, so the app gets 20/20; the cross-validated estimate (`cv_probability`) gets 11/20.
7. Upload `test_data/C_other_cell_types.csv` to show the refusals, then download a PDF report.
8. Back on the diagnostics page: the prediction counter and last prediction time have changed; terminal 1 shows the
   matching `[PREDICTION]` and `[REPORT]` lines.

### Re-exporting the model

Only needed if the research model changes. Run from `webapp/backend`, with the research project two levels up:

```bash
.venv/bin/python scripts/export_model.py
```

## API

| Method | Path | Purpose |
|---|---|---|
| GET | `/api/health` | `ok` (200) or `degraded` (503, with the reason) and the model checksum |
| GET | `/api/model` | features, units, threshold, metrics, disclaimer, and `status` (loaded, type, feature count, checks) |
| GET | `/api/diagnostics` | model status, build info, counters for this process |
| GET | `/api/pipeline-status` | latest `verify_pipeline.sh` report |
| GET | `/api/template.csv` | CSV template (header + one example row) |
| POST | `/api/predict` | `{"samples": [{sample_id, cell_type, unit, total_mapped_reads, values: {feature_id: value}}]}` |
| POST | `/api/predict-csv` | `{"csv_text": "..."}` |
| POST | `/api/report` | one sample (same shape as above) → PDF |
| POST | `/api/report-csv` | `{"csv_text": "...", "sample_id": "..."}` → PDF |

Reports are always recomputed from the inputs on the server. Interactive docs are at `/docs`. If the model cannot be
loaded, the server still starts, `/api/health` says why, and prediction endpoints return 503 instead of a guess.
Requests over 2.5 MB return 413; files may hold at most 100 samples.

## Deployment

The backend and frontend deploy separately. Both work on free tiers.

**Backend (e.g. Render, Railway or Fly.io)**
1. Create a Python web service with root directory `webapp/backend`.
2. Build command: `pip install -r requirements.txt`
3. Start command: `uvicorn app.main:app --host 0.0.0.0 --port $PORT`
4. Environment variable: `ALLOWED_ORIGINS=https://<your-frontend-domain>`
5. Keep `scikit-learn==1.7.2`: the saved model must be loaded with the version it was saved with.

**Frontend (e.g. Vercel, Netlify or Cloudflare Pages)**
1. Root directory `webapp/frontend`; build command `npm run build`; output directory `dist`.
2. Environment variable: `VITE_API_URL=https://<your-backend-domain>` (read at build time).

After deploying, open `https://<backend>/api/health` and check that `model_sha256` matches `backend/model/model_card.json`.

## Scientific notes

- The probability is a model estimate from 83 donors of one cell type. It is not a diagnosis.
- Individual circRNAs were not significant after FDR correction in this data. Contributions describe how the model
  uses its inputs, not biological causes.
- About 17 of the 25 most important features correlate with sequencing depth (research proxy check), so library-size
  differences can influence the output.
