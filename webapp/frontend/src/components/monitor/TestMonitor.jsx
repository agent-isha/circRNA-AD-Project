import { useCallback, useEffect, useRef, useState } from "react";
import { getTestResults, runTests } from "../../api";
import { Badge, Card, fmtTime } from "./ui";

const STATUS_TONE = { passed: "good", failed: "bad", error: "bad", skipped: "warn", running: "busy", queued: "idle" };
const STATUS_LABEL = { passed: "PASSED", failed: "FAILED", error: "ERROR", skipped: "SKIPPED", running: "Running", queued: "Queued" };

// Shows exactly what tests/conftest.py recorded from pytest. Polls fast while a run is in progress.
export default function TestMonitor({ devTools, backendOnline }) {
  const [data, setData] = useState(null);
  const [error, setError] = useState(null);
  const [starting, setStarting] = useState(false);
  const timer = useRef(null);

  const load = useCallback(async () => {
    try {
      const r = await getTestResults();
      if (r.ok) {
        setData(r.body);
        setError(null);
      } else {
        setData(null);
        setError(r.body?.detail?.message || `HTTP ${r.status}`);
      }
    } catch (e) {
      setError(e.message);
    }
  }, []);

  const inProgress = data?.current && ["collecting", "running"].includes(data.current.status);

  useEffect(() => {
    if (!backendOnline) return undefined;
    load();
    timer.current = setInterval(load, inProgress || starting ? 1000 : 5000);
    return () => clearInterval(timer.current);
  }, [load, inProgress, starting, backendOnline]);

  async function start() {
    setStarting(true);
    const r = await runTests().catch((e) => ({ ok: false, body: { detail: { message: e.message } } }));
    if (!r.ok) setError(r.body?.detail?.message || `HTTP ${r.status}`);
    await load();
    setTimeout(() => setStarting(false), 3000);
  }

  return (
    <Card title="Backend test execution (pytest)" right={
      devTools && (
        <button onClick={start} disabled={starting || inProgress || data?.runner_busy}
          className="rounded-md bg-ink px-3 py-1.5 text-sm font-medium text-white disabled:opacity-50">
          {inProgress ? "Tests running…" : "Run backend tests"}
        </button>
      )}>
      {!backendOnline && <p className="text-sm text-muted">Backend is offline; test results cannot be read.</p>}
      {backendOnline && error && <p className="text-sm text-amber-800">{error}</p>}
      {backendOnline && !devTools && !error && (
        <p className="text-sm text-muted">Development tools are off. Start the backend with ./start_backend.sh to enable this panel.</p>
      )}
      {data && (
        <div className="space-y-5">
          {data.current && <RunView run={data.current} title={inProgress ? "Run in progress" : "Current run"} />}
          {data.last_completed ? (
            <RunView run={data.last_completed} title="Last completed run" />
          ) : (
            !data.current && <p className="text-sm text-muted">No test run recorded yet. Run ./run_tests.sh or press the button.</p>
          )}
          <p className="text-xs text-muted">
            Source: pytest itself (tests/conftest.py writes each result as it happens). Command: {data.command}. Runs started in a
            terminal or VS Code appear here too.
          </p>
        </div>
      )}
    </Card>
  );
}

function RunView({ run, title }) {
  const tests = Object.entries(run.tests || {});
  const t = run.totals || {};
  const done = tests.filter(([, x]) => !["queued", "running"].includes(x.status)).length;
  const overallTone = run.overall === "PASSED" ? "good" : run.overall ? "bad" : "busy";
  const [showAll, setShowAll] = useState(false);
  const failedFirst = [...tests].sort(([, a], [, b]) => rank(a.status) - rank(b.status));
  const visible = showAll ? failedFirst : failedFirst.slice(0, 12);

  return (
    <div data-testid={`run-${run.status}`}>
      <div className="mb-2 flex flex-wrap items-center gap-2 text-sm">
        <span className="font-semibold">{title}</span>
        <Badge tone={overallTone}>{run.overall || (run.status === "collecting" ? "Collecting…" : `Running ${done}/${tests.length}`)}</Badge>
        <span className="text-muted">
          started {fmtTime(run.started_at)}{run.finished_at ? ` · ${(run.finished_at - run.started_at).toFixed(1)} s` : ""} · from {run.source}
        </span>
      </div>
      <div className="mb-3 flex flex-wrap gap-2 text-sm">
        <Badge tone="good">{t.passed ?? 0} passed</Badge>
        <Badge tone={t.failed ? "bad" : "idle"}>{t.failed ?? 0} failed</Badge>
        <Badge tone={t.errors ? "bad" : "idle"}>{t.errors ?? 0} errors</Badge>
        <Badge tone={t.skipped ? "warn" : "idle"}>{t.skipped ?? 0} skipped</Badge>
        <Badge tone={run.warnings?.length ? "warn" : "idle"}>{run.warnings?.length ?? 0} warnings</Badge>
      </div>
      <div className="overflow-x-auto">
        <table className="w-full text-left text-xs">
          <thead className="text-muted">
            <tr><th className="py-1 pr-2">Test</th><th className="pr-2">File</th><th className="pr-2">Status</th><th className="pr-2 text-right">Time</th></tr>
          </thead>
          <tbody>
            {visible.map(([id, x]) => (
              <tr key={id} className="border-t border-line/60 align-top">
                <td className="py-1 pr-2 font-mono">
                  {x.name}
                  {x.message && x.status !== "passed" && <div className="mt-1 whitespace-pre-wrap font-sans text-red-700">{x.message}</div>}
                </td>
                <td className="pr-2 font-mono text-muted">{x.file}</td>
                <td className="pr-2"><Badge tone={STATUS_TONE[x.status]}>{STATUS_LABEL[x.status] || x.status}</Badge></td>
                <td className="pr-2 text-right tabular-nums">{x.duration_s != null ? `${x.duration_s.toFixed(3)} s` : ""}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {tests.length > 12 && (
        <button onClick={() => setShowAll(!showAll)} className="mt-2 text-xs font-medium text-hc">
          {showAll ? "Show fewer" : `Show all ${tests.length} tests`}
        </button>
      )}
    </div>
  );
}

const rank = (s) => ({ failed: 0, error: 0, running: 1, skipped: 2, queued: 3, passed: 4 })[s] ?? 5;
