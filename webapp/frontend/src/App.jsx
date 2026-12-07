import { useEffect, useState } from "react";
import { getModel, predictCsv, predictSamples, reportForCsv, reportForSample, saveBlob } from "./api";
import CsvUpload from "./components/CsvUpload";
import Disclaimer from "./components/Disclaimer";
import Header from "./components/Header";
import Issues from "./components/Issues";
import ManualInput from "./components/ManualInput";
import Results from "./components/Results";
import Diagnostics from "./components/monitor/Diagnostics";
import PipelineStatus from "./components/monitor/PipelineStatus";

const PAGES = [
  ["predictor", "Predictor"],
  ["diagnostics", "System Diagnostics & Test Monitor"],
  ["pipeline", "ML Pipeline Status"],
];
const pageFromHash = () => {
  const h = window.location.hash.replace("#/", "");
  return PAGES.some(([k]) => k === h) ? h : "predictor";
};

export default function App() {
  const [page, setPage] = useState(pageFromHash);
  useEffect(() => {
    const onHash = () => setPage(pageFromHash());
    window.addEventListener("hashchange", onHash);
    return () => window.removeEventListener("hashchange", onHash);
  }, []);

  return (
    <div className="min-h-screen">
      <Header />
      <nav aria-label="Pages" className="border-b border-line bg-white">
        <div className="mx-auto flex max-w-5xl gap-1 overflow-x-auto px-4">
          {PAGES.map(([key, label]) => (
            <a key={key} href={`#/${key}`} aria-current={page === key ? "page" : undefined}
              className={`whitespace-nowrap border-b-2 px-3 py-2.5 text-sm font-medium ${
                page === key ? "border-ad text-ink" : "border-transparent text-muted hover:text-ink"}`}>
              {label}
            </a>
          ))}
        </div>
      </nav>
      <main className="mx-auto max-w-5xl space-y-8 px-4 py-8">
        {page === "predictor" && <Predictor />}
        {page === "diagnostics" && <Diagnostics />}
        {page === "pipeline" && <PipelineStatus />}
      </main>
      <footer className="mx-auto max-w-5xl px-4 pb-10 text-xs text-muted">
        Model trained on public GEO data (GSE218203). Not tested on independent data. Nothing is stored on the server.
      </footer>
    </div>
  );
}

function Predictor() {
  const [model, setModel] = useState(null);
  const [loadError, setLoadError] = useState(null);
  const [mode, setMode] = useState("manual");
  const [busy, setBusy] = useState(false);
  const [reporting, setReporting] = useState(false);
  const [error, setError] = useState(null);
  const [response, setResponse] = useState(null);
  const [source, setSource] = useState(null); // what produced the current result, for the PDF request

  useEffect(() => {
    getModel().then(setModel).catch((e) => setLoadError(e.message));
  }, []);

  async function run(fn, src) {
    setBusy(true);
    setError(null);
    try {
      setResponse(await fn());
      setSource(src);
    } catch (e) {
      setError(e.message);
      setResponse(null);
    } finally {
      setBusy(false);
    }
  }

  async function downloadReport(sampleId) {
    setReporting(true);
    setError(null);
    try {
      const blob = source.kind === "csv" ? await reportForCsv(source.csv, sampleId) : await reportForSample(source.sample);
      saveBlob(blob, `circRNA_AD_report_${sampleId}.pdf`);
    } catch (e) {
      setError(e.message);
    } finally {
      setReporting(false);
    }
  }

  const tab = (key, label) => (
    <button role="tab" aria-selected={mode === key} onClick={() => setMode(key)}
      className={`rounded-md px-4 py-2 text-sm font-medium ${mode === key ? "bg-ink text-white" : "text-muted hover:text-ink"}`}>
      {label}
    </button>
  );

  return (
    <>
        <Disclaimer />
        {model && (
          <p className="text-xs text-muted">
            Elastic-Net · {model.features.length} circRNAs · cross-validated ROC-AUC {model.cv_performance.ROC_AUC_mean.toFixed(2)}
          </p>
        )}

        {loadError && <Issues issues={[{ level: "error", message: `Could not load the model: ${loadError}` }]} />}
        {!model && !loadError && <p className="text-sm text-muted">Loading model…</p>}

        {model && (
          <section aria-labelledby="input-title" className="space-y-4">
            <div className="flex flex-wrap items-center justify-between gap-3">
              <h2 id="input-title" className="text-lg font-semibold">Expression input</h2>
              <div role="tablist" className="flex gap-1 rounded-lg border border-line bg-white p-1">
                {tab("manual", "Manual input")}
                {tab("csv", "CSV upload")}
              </div>
            </div>
            <p className="text-sm text-muted">
              Values are converted exactly as in training: {model.transform}. The model was trained on {model.trained_on}, and
              only accepts that cell type.
            </p>
            {mode === "manual" ? (
              <ManualInput features={model.features} busy={busy}
                onSubmit={(sample) => run(() => predictSamples([sample]), { kind: "manual", sample })} />
            ) : (
              <CsvUpload busy={busy} onSubmit={(csv) => run(() => predictCsv(csv), { kind: "csv", csv })} />
            )}
          </section>
        )}

        {error && <Issues issues={[{ level: "error", message: error }]} />}

        {response && model && (
          <section aria-labelledby="results-title" className="space-y-4 border-t border-line pt-8">
            <h2 id="results-title" className="text-lg font-semibold">Results</h2>
            <Results response={response} model={model} onReport={downloadReport} reporting={reporting} />
          </section>
        )}
    </>
  );
}
