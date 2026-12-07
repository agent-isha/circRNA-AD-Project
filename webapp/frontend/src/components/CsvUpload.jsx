import { useState } from "react";
import { templateUrl } from "../api";
import { checkCsvFile } from "../lib/validate";
import Issues from "./Issues";

export default function CsvUpload({ onSubmit, busy }) {
  const [file, setFile] = useState(null);
  const [error, setError] = useState(null);

  async function submit(e) {
    e.preventDefault();
    const problem = checkCsvFile(file);
    setError(problem);
    if (!problem) onSubmit(await file.text());
  }

  return (
    <form onSubmit={submit} className="space-y-4">
      <div className="rounded-lg border border-line bg-white p-4 text-sm leading-relaxed text-muted">
        <p>
          One row per sample. Required columns: <code className="font-mono text-ink">sample_id</code>,{" "}
          <code className="font-mono text-ink">cell_type</code> (must be <code>TCPY</code>: laser-captured
          temporal-cortex pyramidal neurons; anything else is refused),{" "}
          <code className="font-mono text-ink">unit</code> (<code>bsj_read_count</code> or <code>rpm</code>),{" "}
          <code className="font-mono text-ink">total_mapped_reads</code>, then all model circRNAs by hg19 ID. No missing
          values, no duplicate columns; up to 100 samples, 2 MB.
        </p>
        <a href={templateUrl} download className="mt-2 inline-block font-medium text-hc underline">
          Download CSV template
        </a>
      </div>
      <label className="block text-sm">
        <span className="mb-1 block font-medium">CSV file</span>
        <input type="file" accept=".csv,text/csv" aria-label="CSV file"
          onChange={(e) => { setFile(e.target.files?.[0] ?? null); setError(null); }}
          className="block w-full text-sm file:mr-3 file:rounded-md file:border-0 file:bg-ink file:px-3 file:py-2 file:text-white" />
      </label>
      {error && <Issues issues={[{ level: "error", message: error }]} />}
      <button type="submit" disabled={busy}
        className="rounded-md bg-ink px-5 py-2.5 text-sm font-semibold text-white hover:bg-ink/90 disabled:opacity-50">
        {busy ? "Predicting…" : "Predict"}
      </button>
    </form>
  );
}
