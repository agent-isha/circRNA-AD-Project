import { useMemo, useState } from "react";
import { getTemplate } from "../api";
import { CELL_TYPES, parseTemplateRow, UNITS, validateManual } from "../lib/validate";
import Issues from "./Issues";

const blank = (features) => Object.fromEntries(features.map((f) => [f.feature_id, ""]));

export default function ManualInput({ features, onSubmit, busy }) {
  const [sampleId, setSampleId] = useState("sample_1");
  const [cellType, setCellType] = useState("");
  const [unit, setUnit] = useState("bsj_read_count");
  const [totalMappedReads, setTotalMappedReads] = useState("");
  const [values, setValues] = useState(() => blank(features));
  const [query, setQuery] = useState("");
  const [check, setCheck] = useState(null);

  const shown = useMemo(() => {
    const q = query.trim().toLowerCase();
    return q ? features.filter((f) => f.feature_id.toLowerCase().includes(q) || f.host_gene.toLowerCase().includes(q)) : features;
  }, [features, query]);

  const setValue = (id, v) => setValues((old) => ({ ...old, [id]: v }));

  async function loadExample() {
    const row = parseTemplateRow(await getTemplate());
    setSampleId(row.sample_id);
    setCellType(row.cell_type);
    setUnit(row.unit);
    setTotalMappedReads(row.total_mapped_reads);
    setValues(Object.fromEntries(features.map((f) => [f.feature_id, row[f.feature_id] ?? ""])));
    setCheck(null);
  }

  function fillZeros() {
    setValues((old) => Object.fromEntries(features.map((f) => [f.feature_id, old[f.feature_id] === "" ? "0" : old[f.feature_id]])));
  }

  function submit(e) {
    e.preventDefault();
    const result = validateManual({ sampleId, cellType, unit, totalMappedReads, values }, features);
    setCheck(result);
    if (!result.ok) return;
    onSubmit({
      sample_id: sampleId.trim(),
      cell_type: cellType,
      unit,
      total_mapped_reads: Number(totalMappedReads),
      values: Object.fromEntries(features.map((f) => [f.feature_id, Number(values[f.feature_id])])),
    });
  }

  const input = "w-full rounded-md border border-line bg-white px-3 py-2 text-sm focus:border-hc focus:outline-none focus:ring-2 focus:ring-hc/20";

  return (
    <form onSubmit={submit} className="space-y-5" noValidate>
      <div className="grid gap-4 sm:grid-cols-2">
        <label className="block text-sm">
          <span className="mb-1 block font-medium">Sample ID</span>
          <input className={input} value={sampleId} onChange={(e) => setSampleId(e.target.value)} />
        </label>
        <label className="block text-sm">
          <span className="mb-1 block font-medium">Cell type</span>
          <select className={input} value={cellType} onChange={(e) => setCellType(e.target.value)}>
            <option value="" disabled>Choose the sample's cell type</option>
            {Object.entries(CELL_TYPES).map(([k, label]) => (
              <option key={k} value={k}>{label}</option>
            ))}
          </select>
          {cellType === "OTHER" && (
            <span className="mt-1 block text-xs text-red-700">
              Not supported: the model was trained only on temporal-cortex pyramidal neurons.
            </span>
          )}
        </label>
        <label className="block text-sm">
          <span className="mb-1 block font-medium">Expression unit</span>
          <select className={input} value={unit} onChange={(e) => setUnit(e.target.value)}>
            {Object.entries(UNITS).map(([k, label]) => (
              <option key={k} value={k}>{label}</option>
            ))}
          </select>
        </label>
        <label className="block text-sm">
          <span className="mb-1 block font-medium">Total mapped reads</span>
          <input className={input} inputMode="numeric" placeholder="e.g. 58016993" value={totalMappedReads}
            onChange={(e) => setTotalMappedReads(e.target.value)} />
        </label>
      </div>

      <div className="flex flex-wrap items-center gap-2">
        <input className={`${input} max-w-xs`} placeholder="Filter by circRNA ID or host gene" value={query}
          onChange={(e) => setQuery(e.target.value)} aria-label="Filter circRNAs" />
        <button type="button" onClick={fillZeros} className="rounded-md border border-line bg-white px-3 py-2 text-sm hover:bg-paper">
          Fill empty with 0
        </button>
        <button type="button" onClick={loadExample} className="rounded-md border border-line bg-white px-3 py-2 text-sm hover:bg-paper">
          Load example donor
        </button>
        <span className="text-xs text-muted">
          {features.length} model circRNAs (hg19 IDs). The example is a training donor, so its result is in-sample and optimistic.
        </span>
      </div>

      <div className="max-h-[28rem] overflow-auto rounded-lg border border-line bg-white">
        <table className="w-full text-sm">
          <thead className="sticky top-0 bg-paper text-left text-xs uppercase tracking-wide text-muted">
            <tr><th className="px-3 py-2">circRNA</th><th className="hidden px-3 py-2 sm:table-cell">Host gene</th><th className="w-28 px-3 py-2 sm:w-40">Value</th></tr>
          </thead>
          <tbody>
            {shown.map((f) => {
              const err = check?.fieldErrors[f.feature_id];
              return (
                <tr key={f.feature_id} className="border-t border-line">
                  <td className="px-3 py-1.5">
                    <span className="font-mono text-xs break-all">{f.feature_id}</span>
                    <span className="block text-xs text-muted sm:hidden">{f.host_gene}</span>
                  </td>
                  <td className="hidden px-3 py-1.5 sm:table-cell">{f.host_gene}</td>
                  <td className="px-3 py-1.5">
                    <input aria-label={`Value for ${f.feature_id}`} inputMode="decimal" value={values[f.feature_id]}
                      onChange={(e) => setValue(f.feature_id, e.target.value)}
                      className={`w-full rounded border px-2 py-1 text-sm ${err ? "border-red-400 bg-red-50" : "border-line"}`} />
                    {err && <span className="text-xs text-red-700">{err}</span>}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>

      {check && !check.ok && <Issues issues={check.errors.map((m) => ({ level: "error", message: m }))} />}
      <button type="submit" disabled={busy}
        className="rounded-md bg-ink px-5 py-2.5 text-sm font-semibold text-white hover:bg-ink/90 disabled:opacity-50">
        {busy ? "Predicting…" : "Predict"}
      </button>
    </form>
  );
}
