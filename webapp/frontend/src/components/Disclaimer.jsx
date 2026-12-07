export const DISCLAIMER =
  "This application is an academic research prototype. Its output represents a machine-learning model estimate and is not a clinically validated diagnosis or medical recommendation.";

export default function Disclaimer() {
  return (
    <div role="note" className="rounded-lg border border-ad/40 bg-ad/5 px-4 py-3 text-sm leading-relaxed">
      <strong className="font-semibold text-ad">Research use only. </strong>
      {DISCLAIMER}
    </div>
  );
}
