// Small shared pieces for the diagnostics pages. Colours always come from a real status value passed in.
const TONE = {
  good: "border-emerald-300 bg-emerald-50 text-emerald-800",
  bad: "border-red-300 bg-red-50 text-red-800",
  warn: "border-amber-300 bg-amber-50 text-amber-900",
  busy: "border-sky-300 bg-sky-50 text-sky-800",
  idle: "border-line bg-white text-muted",
};

export function Badge({ tone = "idle", children }) {
  return (
    <span className={`inline-flex items-center rounded-full border px-2.5 py-0.5 text-xs font-semibold ${TONE[tone]}`}>
      {children}
    </span>
  );
}

export function Card({ title, children, right }) {
  return (
    <section className="rounded-lg border border-line bg-white p-4">
      <div className="mb-3 flex items-center justify-between gap-3">
        <h3 className="text-sm font-semibold">{title}</h3>
        {right}
      </div>
      {children}
    </section>
  );
}

export function Row({ label, children }) {
  return (
    <div className="flex items-baseline justify-between gap-4 border-b border-line/60 py-1.5 text-sm last:border-0">
      <span className="text-muted">{label}</span>
      <span className="text-right font-medium">{children}</span>
    </div>
  );
}

export const fmtTime = (t) => (t ? new Date(t * 1000).toLocaleString() : "never");
export const fmtAgo = (t, now = Date.now() / 1000) => {
  if (!t) return "never";
  const s = Math.max(0, Math.round(now - t));
  return s < 60 ? `${s}s ago` : s < 3600 ? `${Math.round(s / 60)} min ago` : `${Math.round(s / 3600)} h ago`;
};
