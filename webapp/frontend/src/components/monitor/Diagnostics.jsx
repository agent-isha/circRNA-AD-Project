import { useCallback, useEffect, useState } from "react";
import { getDiagnostics, getHealth } from "../../api";
import TestMonitor from "./TestMonitor";
import { Badge, Card, Row, fmtAgo, fmtTime } from "./ui";

const POLL_MS = 5000;

// Every value shown here comes from /api/health and /api/diagnostics; nothing is assumed.
export default function Diagnostics() {
  const [health, setHealth] = useState(null); // {ok, status, body} or {offline, error}
  const [diag, setDiag] = useState(null);
  const [checkedAt, setCheckedAt] = useState(null);

  const refresh = useCallback(async () => {
    try {
      setHealth(await getHealth());
    } catch (e) {
      setHealth({ offline: true, error: e.message });
    }
    try {
      setDiag(await getDiagnostics());
    } catch {
      setDiag(null);
    }
    setCheckedAt(Date.now() / 1000);
  }, []);

  useEffect(() => {
    refresh();
    const id = setInterval(refresh, POLL_MS);
    return () => clearInterval(id);
  }, [refresh]);

  const offline = !health || health.offline || health.status === 502;
  const model = diag?.model;
  const s = diag?.stats;

  return (
    <div className="space-y-6">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <h2 className="text-lg font-semibold">System Diagnostics &amp; Test Monitor</h2>
        <button onClick={refresh} className="rounded-md border border-line bg-white px-3 py-1.5 text-sm hover:border-ink">
          Refresh now
        </button>
      </div>

      <div className="grid gap-4 md:grid-cols-2">
        <Card title="Backend" right={
          !health ? <Badge>Checking…</Badge> : offline ? <Badge tone="bad">Offline</Badge> : <Badge tone="good">Online</Badge>}>
          {offline && health && (
            <p className="mb-2 text-sm text-red-700" data-testid="offline-reason">
              {health.body?.detail?.message || health.error || `HTTP ${health.status}`}
            </p>
          )}
          <Row label="API health">
            {!health || offline ? "—" : health.body?.status === "ok" ? <Badge tone="good">ok</Badge> :
              <Badge tone="bad">{health.body?.status || `HTTP ${health.status}`}</Badge>}
          </Row>
          <Row label="Last health check (this page)">{checkedAt ? fmtTime(checkedAt) : "—"}</Row>
          <Row label="Backend uptime">{s ? `${Math.round(s.uptime_s)} s` : "—"}</Row>
          <Row label="Version / build">
            {diag ? `${diag.build.app_version} · Python ${diag.build.python} · scikit-learn ${diag.build.scikit_learn}` : "—"}
          </Row>
          <Row label="Model checksum">{diag?.build.model_sha256_short ? <code>{diag.build.model_sha256_short}</code> : "—"}</Row>
        </Card>

        <Card title="ML model" right={
          !model ? <Badge>Unknown</Badge> : model.loaded ? <Badge tone="good">Loaded</Badge> : <Badge tone="bad">Not loaded</Badge>}>
          {model?.error && <p className="mb-2 text-sm text-red-700">{model.error}</p>}
          <Row label="Model type">{model?.classifier ? `Elastic-Net ${model.classifier}` : "—"}</Row>
          <Row label="Pipeline">{model?.model_type ? <span className="text-xs">{model.model_type.split(": ")[1]}</span> : "—"}</Row>
          <Row label="Model features">{model?.feature_count ?? "—"}</Row>
          <Row label="Inputs → after detection filter">
            {model?.n_inputs ? `${model.n_inputs.toLocaleString()} → ${model.n_after_detection_filter}` : "—"}
          </Row>
          <Row label="Preprocessing">
            {!model ? "—" : model.preprocessing_verified ? <Badge tone="good">Verified</Badge> : <Badge tone="bad">Not verified</Badge>}
          </Row>
          <Row label="Loaded at">{fmtTime(model?.loaded_at)}</Row>
        </Card>

        <Card title="Activity in this backend process">
          <Row label="Successful predictions">{s?.predictions_ok ?? "—"}</Row>
          <Row label="Samples refused by validation">{s?.samples_refused ?? "—"}</Row>
          <Row label="Last successful prediction">{s ? `${fmtTime(s.last_prediction_at)} (${fmtAgo(s.last_prediction_at)})` : "—"}</Row>
          <Row label="PDF reports generated">{s?.reports_ok ?? "—"}</Row>
          <Row label="API request errors (HTTP ≥ 400)">{s?.request_errors ?? "—"}</Row>
          {s?.last_error && (
            <p className="mt-2 text-xs text-muted">
              Last error: {s.last_error.method} {s.last_error.path} → {s.last_error.status} ({s.last_error.message}),{" "}
              {fmtAgo(s.last_error.at)}
            </p>
          )}
          <p className="mt-2 text-xs text-muted">Counters reset when the backend restarts; nothing is stored.</p>
        </Card>

        <Card title="Model artifact checks (run at startup)">
          {model?.checks?.length ? (
            <ul className="space-y-1 text-sm">
              {model.checks.map((c) => (
                <li key={c.name} className="flex gap-2">
                  <Badge tone={c.ok ? "good" : "bad"}>{c.ok ? "OK" : "FAIL"}</Badge>
                  <span><span className="font-medium">{c.name}</span> <span className="text-muted">— {c.detail}</span></span>
                </li>
              ))}
            </ul>
          ) : <p className="text-sm text-muted">No check results available.</p>}
        </Card>
      </div>

      <TestMonitor devTools={diag?.dev_tools_enabled} backendOnline={!offline} />
    </div>
  );
}
