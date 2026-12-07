import { render, screen, within } from "@testing-library/react";
import { afterEach, expect, it, vi } from "vitest";
import Diagnostics from "../components/monitor/Diagnostics";
import PipelineStatus from "../components/monitor/PipelineStatus";
import { getModel } from "../api";

afterEach(() => vi.restoreAllMocks());

const json = (body, status = 200) => new Response(JSON.stringify(body), { status });
const diag = (over = {}) => ({
  backend: "online", version: "1.1.0", build: { app_version: "1.1.0", python: "3.13.9", scikit_learn: "1.7.2", model_sha256_short: "6c8b59f11e58" },
  model: { loaded: true, preprocessing_verified: true, feature_count: 139, classifier: "LogisticRegression",
    model_type: "Pipeline: ColumnPicker -> DetectionFilter -> StandardScaler -> LogisticRegression", n_inputs: 8381,
    n_after_detection_filter: 254, checks: [{ name: "feature count", ok: true, detail: "139" }], loaded_at: 1 },
  stats: { uptime_s: 12, predictions_ok: 3, samples_refused: 1, last_prediction_at: 2, reports_ok: 0, request_errors: 0 },
  dev_tools_enabled: true, ...over,
});
const run = {
  status: "completed", overall: "FAILED", started_at: 1, finished_at: 3, source: "terminal", warnings: [{}],
  totals: { passed: 1, failed: 1, skipped: 1, errors: 0 },
  tests: {
    "tests/a.py::test_ok": { name: "test_ok", file: "tests/a.py", status: "passed", duration_s: 0.01 },
    "tests/a.py::test_bad": { name: "test_bad", file: "tests/a.py", status: "failed", duration_s: 0.2, message: "assert 1 == 2" },
    "tests/a.py::test_skip": { name: "test_skip", file: "tests/a.py", status: "skipped", duration_s: 0, message: "no data" },
  },
};

function mockRoutes(routes) {
  globalThis.fetch = vi.fn(async (url) => {
    const key = Object.keys(routes).find((k) => url.endsWith(k));
    if (!key) return json({ detail: "not found" }, 404);
    const r = routes[key];
    if (r instanceof Error) throw r;
    return typeof r === "function" ? r() : r;
  });
}

it("shows Offline and the reason when the backend cannot be reached", async () => {
  mockRoutes({ "/api/health": () => json({ detail: { message: "Cannot reach the backend at http://127.0.0.1:8002 (ECONNREFUSED)." } }, 502),
    "/api/diagnostics": () => json({ detail: { message: "x" } }, 502) });
  render(<Diagnostics />);
  expect(await screen.findByText("Offline")).toBeInTheDocument();
  expect(screen.getByTestId("offline-reason")).toHaveTextContent("ECONNREFUSED");
  expect(screen.queryByText("Online")).not.toBeInTheDocument();
});

it("shows the model as not loaded when the backend reports it", async () => {
  mockRoutes({ "/api/health": () => json({ status: "degraded", model_loaded: false }, 503),
    "/api/diagnostics": () => json(diag({ model: { loaded: false, error: "RuntimeError: artifact checksum mismatch", checks: [] } })),
    "/api/dev/tests": () => json({ current: null, last_completed: null, command: "pytest -v" }) });
  render(<Diagnostics />);
  expect(await screen.findByText("Not loaded")).toBeInTheDocument();
  expect(screen.getByText(/checksum mismatch/)).toBeInTheDocument();
});

it("renders pytest results exactly as reported, failures first with their message", async () => {
  mockRoutes({ "/api/health": () => json({ status: "ok", model_loaded: true }), "/api/diagnostics": () => json(diag()),
    "/api/dev/tests": () => json({ current: null, last_completed: run, runner_busy: false, command: "pytest -v" }) });
  render(<Diagnostics />);
  const panel = await screen.findByTestId("run-completed");
  expect(within(panel).getAllByText("FAILED")).toHaveLength(2); // overall + the failed test
  expect(within(panel).getByText("1 passed")).toBeInTheDocument();
  expect(within(panel).getByText("1 failed")).toBeInTheDocument();
  expect(within(panel).getByText("1 skipped")).toBeInTheDocument();
  expect(within(panel).getByText("assert 1 == 2")).toBeInTheDocument();
  const rows = within(panel).getAllByRole("row");
  expect(rows[1]).toHaveTextContent("test_bad");
  expect(screen.getByRole("button", { name: "Run backend tests" })).toBeEnabled();
});

it("shows an in-progress run separately from the last completed run", async () => {
  const current = { ...run, status: "running", overall: undefined, finished_at: null,
    tests: { ...run.tests, "tests/a.py::test_ok": { ...run.tests["tests/a.py::test_ok"], status: "running" } } };
  mockRoutes({ "/api/health": () => json({ status: "ok", model_loaded: true }), "/api/diagnostics": () => json(diag()),
    "/api/dev/tests": () => json({ current, last_completed: run, runner_busy: true, command: "pytest -v" }) });
  render(<Diagnostics />);
  expect(await screen.findByTestId("run-running")).toHaveTextContent("Run in progress");
  expect(screen.getByTestId("run-completed")).toHaveTextContent("Last completed run");
  expect(screen.getByRole("button", { name: "Tests running…" })).toBeDisabled();
});

it("hides the run button when dev tools are off", async () => {
  mockRoutes({ "/api/health": () => json({ status: "ok", model_loaded: true }), "/api/diagnostics": () => json(diag({ dev_tools_enabled: false })),
    "/api/dev/tests": () => json({ detail: { message: "Development tools are disabled." } }, 403) });
  render(<Diagnostics />);
  expect(await screen.findByText(/Development tools are disabled/)).toBeInTheDocument();
  expect(screen.queryByRole("button", { name: "Run backend tests" })).not.toBeInTheDocument();
});

it("shows each pipeline stage with its real status and error", async () => {
  mockRoutes({ "/api/pipeline-status": () => json({ status: "Missing Artifact", running: false, dev_tools_enabled: false, report: {
    kind: "full", started_at: 1, finished_at: 2, overall: "Missing Artifact", stages: [
      { key: "model_loading", name: "Model loading", status: "Completed", details: ["139 features"], artifacts: [], warnings: [], checked_at: 2 },
      { key: "evaluation_reports", name: "Evaluation report availability", status: "Missing Artifact",
        error: "missing: final_research_results/Machine_Learning/model_comparison.csv", details: [], artifacts: [], warnings: [], checked_at: 2 },
    ] } }) });
  render(<PipelineStatus />);
  const eval_ = await screen.findByTestId("stage-evaluation_reports");
  expect(eval_).toHaveTextContent("Missing Artifact");
  expect(eval_).toHaveTextContent("model_comparison.csv");
  expect(screen.getByTestId("stage-model_loading")).toHaveTextContent("Completed");
});

it("surfaces the proxy's backend-unreachable message instead of a bare status code", async () => {
  mockRoutes({ "/api/model": () => json({ detail: { message: "Cannot reach the backend at http://127.0.0.1:8002 (ECONNREFUSED)." } }, 502) });
  await expect(getModel()).rejects.toThrow("ECONNREFUSED");
});
