import { useCallback, useEffect, useState } from "react";
import { artifactUrl, getPipelineStatus, runPipelineVerification } from "../../api";
import { Badge, fmtTime } from "./ui";

const TONE = { Completed: "good", Running: "busy", Failed: "bad", "Not Run": "idle", "Missing Artifact": "warn" };
const ARTIFACT_KEYS = {
  "final_cleaned_datasets/Reports/validation_results.json": "data_validation",
  "final_research_results/Machine_Learning/model_selection.json": "model_selection",
  "final_research_results/Machine_Learning/model_comparison.csv": "model_comparison",
  "final_research_results/Machine_Learning/nested_cv_metrics_per_seed.csv": "nested_cv_per_seed",
  "final_research_results/Machine_Learning/permutation_LR_ElasticNet_all.json": "permutation",
  "final_research_results/Machine_Learning/final_model/final_model_metadata.json": "final_model_metadata",
  "final_research_results/Machine_Learning/final_model/final_model_features.csv": "final_model_features",
  "final_research_results/Machine_Learning/figures/roc_pr_models.png": "roc_figure",
  "webapp/backend/model/model_card.json": "app_model_card",
};

// Shows verification/pipeline_report.json as written by scripts/verify_pipeline.py. Nothing is inferred here.
export default function PipelineStatus() {
  const [data, setData] = useState(null);
  const [error, setError] = useState(null);
  const [starting, setStarting] = useState(false);

  const load = useCallback(async () => {
    try {
      setData(await getPipelineStatus());
      setError(null);
    } catch (e) {
      setError(e.message);
    }
  }, []);

  const running = data?.running || data?.report?.overall === "Running";
  useEffect(() => {
    load();
    const id = setInterval(load, running || starting ? 1000 : 10000);
    return () => clearInterval(id);
  }, [load, running, starting]);

  async function start() {
    setStarting(true);
    const r = await runPipelineVerification().catch((e) => ({ ok: false, body: { detail: { message: e.message } } }));
    if (!r.ok) setError(r.body?.detail?.message || `HTTP ${r.status}`);
    await load();
    setTimeout(() => setStarting(false), 3000);
  }

  const report = data?.report;
  return (
    <div className="space-y-6">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div>
          <h2 className="text-lg font-semibold">ML Pipeline Status</h2>
          <p className="text-sm text-muted">
            Offline research pipeline (cleaning, feature selection, nested CV, final training) checked against the online
            inference pipeline the app runs. Produced by <code>./verify_pipeline.sh</code>; read-only, nothing is retrained.
          </p>
        </div>
        {data?.dev_tools_enabled && (
          <button onClick={start} disabled={running || starting}
            className="rounded-md bg-ink px-3 py-1.5 text-sm font-medium text-white disabled:opacity-50">
            {running ? "Verifying…" : "Run verification"}
          </button>
        )}
      </div>

      {error && <p className="rounded-md border border-red-300 bg-red-50 px-3 py-2 text-sm text-red-800">{error}</p>}
      {data && !report && (
        <p className="rounded-md border border-line bg-white px-3 py-2 text-sm text-muted">
          Status: <Badge tone={TONE[data.status]}>{data.status}</Badge> No verification report yet. Run ./verify_pipeline.sh.
        </p>
      )}

      {report && (
        <>
          <div className="flex flex-wrap items-center gap-2 text-sm">
            <span className="font-semibold">Overall</span>
            <Badge tone={TONE[data.status] || "idle"}>{data.status}</Badge>
            <span className="text-muted">
              {report.kind} check · started {fmtTime(report.started_at)}
              {report.finished_at ? ` · took ${(report.finished_at - report.started_at).toFixed(1)} s` : ""}
            </span>
          </div>
          <ol className="space-y-3">
            {report.stages.map((st, i) => (
              <li key={st.key} className="rounded-lg border border-line bg-white p-4" data-testid={`stage-${st.key}`}>
                <div className="flex flex-wrap items-center justify-between gap-2">
                  <h3 className="text-sm font-semibold">{i + 1}. {st.name}</h3>
                  <div className="flex items-center gap-2 text-xs text-muted">
                    <span>verified {fmtTime(st.checked_at)}</span>
                    <Badge tone={TONE[st.status]}>{st.status}</Badge>
                  </div>
                </div>
                {st.error && <p className="mt-2 text-sm text-red-700">{st.error}</p>}
                {st.details?.length > 0 && (
                  <ul className="mt-2 list-disc space-y-0.5 pl-5 text-sm text-muted">
                    {st.details.map((d, k) => <li key={k}>{d}</li>)}
                  </ul>
                )}
                {st.warnings?.map((w, k) => <p key={k} className="mt-1 text-sm text-amber-800">Warning: {w}</p>)}
                {st.artifacts?.length > 0 && (
                  <p className="mt-2 flex flex-wrap gap-x-3 gap-y-1 text-xs">
                    {st.artifacts.map((a) => {
                      const key = ARTIFACT_KEYS[a];
                      return key && data.dev_tools_enabled ? (
                        <a key={a} href={artifactUrl(key)} target="_blank" rel="noreferrer" className="break-all font-mono text-hc underline">{a}</a>
                      ) : (
                        <code key={a} className="break-all text-muted">{a}</code>
                      );
                    })}
                  </p>
                )}
              </li>
            ))}
          </ol>
        </>
      )}
    </div>
  );
}
