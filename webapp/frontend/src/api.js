// In production set VITE_API_URL to the backend origin (e.g. https://api.example.com); in development
// it is empty and Vite proxies /api to FastAPI.
const BASE = (import.meta.env.VITE_API_URL || "").replace(/\/$/, "");

async function request(path, options = {}) {
  let res;
  try {
    res = await fetch(`${BASE}${path}`, options);
  } catch (e) {
    throw new Error(`Cannot reach the prediction server (${e.message}). Is the backend running?`);
  }
  if (!res.ok) {
    let detail = `Server error (${res.status}).`;
    try {
      const body = await res.json();
      detail = body.detail?.message || (typeof body.detail === "string" ? body.detail : detail);
    } catch {
      /* keep the generic message */
    }
    throw new Error(detail);
  }
  return res;
}

const json = (body) => ({ method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });

export const getModel = () => request("/api/model").then((r) => r.json());
export const getTemplate = () => request("/api/template.csv").then((r) => r.text());
export const predictSamples = (samples) => request("/api/predict", json({ samples })).then((r) => r.json());
export const predictCsv = (csvText) => request("/api/predict-csv", json({ csv_text: csvText })).then((r) => r.json());
export const reportForSample = (sample) => request("/api/report", json(sample)).then((r) => r.blob());
export const reportForCsv = (csvText, sampleId) =>
  request("/api/report-csv", json({ csv_text: csvText, sample_id: sampleId })).then((r) => r.blob());

// Diagnostics: these return the parsed body even for 503 (degraded) so the page can show the reason.
async function readJson(path, options) {
  const res = await fetch(`${BASE}${path}`, options);
  let body = null;
  try {
    body = await res.json();
  } catch {
    /* non-JSON body */
  }
  return { ok: res.ok, status: res.status, body };
}
const devPost = { method: "POST", headers: { "X-Dev-Tools": "1" } };
export const getHealth = () => readJson("/api/health");
export const getDiagnostics = () => request("/api/diagnostics").then((r) => r.json());
export const getTestResults = () => readJson("/api/dev/tests");
export const runTests = () => readJson("/api/dev/tests/run", devPost);
export const getPipelineStatus = () => request("/api/pipeline-status").then((r) => r.json());
export const runPipelineVerification = () => readJson("/api/dev/pipeline/run", devPost);
export const artifactUrl = (key) => `${BASE}/api/dev/artifacts/${key}`;

export const templateUrl = `${BASE}/api/template.csv`;

export function saveBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.click();
  URL.revokeObjectURL(url);
}
