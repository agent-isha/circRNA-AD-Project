const STYLE = {
  error: "border-red-300 bg-red-50 text-red-800",
  warning: "border-amber-300 bg-amber-50 text-amber-900",
  info: "border-line bg-white text-muted",
};

export default function Issues({ issues, okText }) {
  if (!issues?.length)
    return okText ? (
      <p className="rounded-md border border-emerald-300 bg-emerald-50 px-3 py-2 text-sm text-emerald-800">{okText}</p>
    ) : null;
  return (
    <ul className="space-y-2">
      {issues.map((i, k) => (
        <li key={k} className={`rounded-md border px-3 py-2 text-sm ${STYLE[i.level] || STYLE.info}`}>
          <span className="mr-1 font-semibold capitalize">{i.level}:</span>
          {i.message}
        </li>
      ))}
    </ul>
  );
}
