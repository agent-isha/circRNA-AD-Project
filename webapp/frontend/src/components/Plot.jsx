import { useEffect, useRef } from "react";

// Plotly is loaded once, lazily, so the page shell renders before the 1 MB chart library arrives.
let plotly;
const loadPlotly = () => (plotly ??= import("plotly.js-basic-dist-min").then((m) => m.default));

export default function Plot({ data, layout, label }) {
  const ref = useRef(null);
  useEffect(() => {
    const el = ref.current;
    let cancelled = false;
    loadPlotly()
      .then((Plotly) => {
        if (!cancelled) return Plotly.react(el, data, { autosize: true, ...layout }, { displayModeBar: false, responsive: true });
      })
      .catch((e) => console.error("Chart failed to render:", e));
    return () => {
      cancelled = true;
    };
  }, [data, layout]);
  useEffect(() => {
    const el = ref.current;
    return () => loadPlotly().then((Plotly) => Plotly.purge(el));
  }, []);
  return <div ref={ref} role="img" aria-label={label} className="w-full" />;
}
