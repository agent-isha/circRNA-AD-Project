import { useMemo, useState } from "react";
import Issues from "./Issues";
import Plot from "./Plot";

const AD = "#C2571A";
const HC = "#2E6F9E";
const font = { family: "ui-sans-serif, system-ui, sans-serif", color: "#14213D", size: 12 };

function ProbabilityBar({ p, threshold }) {
  const data = useMemo(() => [
    { type: "bar", orientation: "h", x: [1], y: [""], marker: { color: "#E9EDF2" }, hoverinfo: "skip" },
    { type: "bar", orientation: "h", x: [p], y: [""], marker: { color: p > threshold ? AD : HC },
      hovertemplate: "AD-class probability %{x:.3f}<extra></extra>" },
  ], [p, threshold]);
  const layout = useMemo(() => ({
    barmode: "overlay", height: 110, margin: { l: 10, r: 10, t: 10, b: 36 }, showlegend: false, font,
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    xaxis: { range: [0, 1], tickformat: ".1f", title: { text: "Estimated AD-class probability" }, fixedrange: true },
    yaxis: { visible: false, fixedrange: true },
    shapes: [{ type: "line", x0: threshold, x1: threshold, y0: -0.6, y1: 0.6, line: { color: "#14213D", width: 2, dash: "dot" } }],
    annotations: [{ x: threshold, y: 0.62, text: "0.5 threshold", showarrow: false, yanchor: "bottom", font: { size: 11 } }],
  }), [threshold]);
  return <Plot data={data} layout={layout} label={`AD-class probability ${p.toFixed(3)}`} />;
}

function ContributionChart({ items }) {
  const rows = [...items].reverse();
  const narrow = typeof window !== "undefined" && window.innerWidth < 640; // phones: gene names only
  const data = useMemo(() => [{
    type: "bar", orientation: "h", x: rows.map((c) => c.contribution),
    y: rows.map((c) => (narrow ? `${c.host_gene} ${c.feature_id.split("_")[1]}` : `${c.host_gene} · ${c.feature_id.split("_").slice(1).join("-")}`)),
    marker: { color: rows.map((c) => (c.contribution > 0 ? AD : HC)) },
    hovertemplate: "%{y}<br>contribution %{x:+.3f} log-odds<extra></extra>",
  }], [items, narrow]); // eslint-disable-line react-hooks/exhaustive-deps
  const layout = useMemo(() => ({
    height: 30 * rows.length + 70, margin: { l: 10, r: 16, t: 10, b: 44 }, font,
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    xaxis: { title: { text: narrow ? "← control · AD →" : "Contribution (log-odds) ← control · AD →" }, zeroline: true, zerolinecolor: "#14213D", fixedrange: true },
    yaxis: { automargin: true, fixedrange: true },
  }), [rows.length, narrow]);
  return <Plot data={data} layout={layout} label="Top contributing circRNAs" />;
}

function SampleResult({ r, model, onReport, reporting }) {
  if (!r.valid)
    return (
      <div className="space-y-3">
        <p className="text-sm">No prediction was made for this sample, because the input failed validation:</p>
        <Issues issues={r.issues} />
      </div>
    );
  const p = r.probability;
  const isAD = r.classification === "AD-class";
  return (
    <div className="space-y-6">
      <div className="grid gap-4 sm:grid-cols-3">
        <div className="rounded-lg border border-line bg-white p-4">
          <p className="text-xs uppercase tracking-wide text-muted">Estimated AD-class probability</p>
          <p className="mt-1 text-3xl font-semibold tabular-nums" data-testid="probability">{p.toFixed(3)}</p>
        </div>
        <div className="rounded-lg border border-line bg-white p-4">
          <p className="text-xs uppercase tracking-wide text-muted">Model output (pre-specified 0.5 threshold)</p>
          <p className={`mt-1 text-xl font-semibold ${isAD ? "text-ad" : "text-hc"}`}>{r.classification}</p>
          <p className="mt-1 text-xs text-muted">
            At this threshold the model's cross-validated sensitivity was {model.cv_performance.Sensitivity_mean.toFixed(2)} and
            specificity {model.cv_performance.Specificity_mean.toFixed(2)}.
          </p>
        </div>
        <div className="rounded-lg border border-line bg-white p-4">
          <p className="text-xs uppercase tracking-wide text-muted">Input</p>
          <p className="mt-1 text-sm">{r.n_detected} of {model.features.length} circRNAs detected</p>
          <p className="text-sm">{Number(r.total_mapped_reads).toLocaleString()} mapped reads · {r.unit}</p>
          <p className="text-sm">Cell type: {r.cell_type}</p>
        </div>
      </div>

      <div className="rounded-lg border border-line bg-white p-4">
        <ProbabilityBar p={p} threshold={model.threshold} />
        <p className="text-xs text-muted">
          The probability comes from a model trained on 83 donors and is not calibrated on independent data. Values near 0.5 are
          especially uncertain.
        </p>
      </div>

      <section>
        <h3 className="mb-2 font-semibold">Input validation status</h3>
        <Issues issues={r.issues} okText="All checks passed: names, units, values and training-range checks." />
      </section>

      <section>
        <h3 className="mb-1 font-semibold">Top contributing circRNAs</h3>
        <p className="mb-3 text-sm text-muted">
          Contribution = model weight × standardised log2 RPM value. These {r.top_contributions.length} circRNAs, the other{" "}
          {model.features.length - r.top_contributions.length} (together {r.other_contribution >= 0 ? "+" : ""}
          {r.other_contribution.toFixed(3)}) and the intercept ({r.intercept.toFixed(3)}) add up to the model's log-odds.
        </p>
        <div className="rounded-lg border border-line bg-white p-2"><ContributionChart items={r.top_contributions} /></div>
        <div className="mt-3 overflow-x-auto rounded-lg border border-line bg-white">
          <table className="w-full text-sm">
            <thead className="bg-paper text-left text-xs uppercase tracking-wide text-muted">
              <tr>
                <th className="px-3 py-2">circRNA (hg19)</th><th className="px-3 py-2">Host gene</th>
                <th className="px-3 py-2 text-right">Reads</th><th className="px-3 py-2 text-right">log2 RPM</th>
                <th className="px-3 py-2 text-right">Weight</th><th className="px-3 py-2 text-right">Contribution</th>
              </tr>
            </thead>
            <tbody className="tabular-nums">
              {r.top_contributions.map((c) => (
                <tr key={c.feature_id} className="border-t border-line">
                  <td className="px-3 py-1.5 font-mono text-xs">{c.feature_id}</td>
                  <td className="px-3 py-1.5">{c.host_gene}</td>
                  <td className="px-3 py-1.5 text-right">{c.read_count}</td>
                  <td className="px-3 py-1.5 text-right">{c.log2_value.toFixed(2)}</td>
                  <td className="px-3 py-1.5 text-right">{c.weight >= 0 ? "+" : ""}{c.weight.toFixed(3)}</td>
                  <td className={`px-3 py-1.5 text-right font-medium ${c.contribution > 0 ? "text-ad" : "text-hc"}`}>
                    {c.contribution >= 0 ? "+" : ""}{c.contribution.toFixed(3)}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </section>

      <button onClick={() => onReport(r.sample_id)} disabled={reporting}
        className="rounded-md border border-ink px-4 py-2 text-sm font-semibold hover:bg-ink hover:text-white disabled:opacity-50">
        {reporting ? "Preparing PDF…" : "Download PDF report"}
      </button>
    </div>
  );
}

export default function Results({ response, model, onReport, reporting }) {
  const [selected, setSelected] = useState(0);
  const { results, file_issues: fileIssues } = response;
  if (fileIssues?.some((i) => i.level === "error"))
    return (
      <div className="space-y-3">
        <p className="text-sm">The file could not be used:</p>
        <Issues issues={fileIssues} />
      </div>
    );
  const r = results[Math.min(selected, results.length - 1)];
  return (
    <div className="space-y-5">
      {fileIssues?.length > 0 && <Issues issues={fileIssues} />}
      {results.length > 1 && (
        <label className="block text-sm">
          <span className="mb-1 block font-medium">Sample ({results.length} in file)</span>
          <select className="rounded-md border border-line bg-white px-3 py-2" value={selected} onChange={(e) => setSelected(Number(e.target.value))}>
            {results.map((x, k) => (
              <option key={x.sample_id + k} value={k}>
                {x.sample_id} — {x.valid ? `p = ${x.probability.toFixed(3)}` : "invalid"}
              </option>
            ))}
          </select>
        </label>
      )}
      <SampleResult r={r} model={model} onReport={onReport} reporting={reporting} />
    </div>
  );
}
