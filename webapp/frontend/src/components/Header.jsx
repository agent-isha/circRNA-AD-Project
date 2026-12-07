export default function Header() {
  return (
    <header className="border-b border-line bg-white">
      <div className="mx-auto flex max-w-5xl flex-wrap items-end justify-between gap-3 px-4 py-6">
        <div>
          <h1 className="text-2xl font-semibold tracking-tight">
            circRNA<span className="text-ad">-AD</span> Predictor
          </h1>
          <p className="mt-1 text-sm text-muted">circRNA-based Alzheimer's research classification</p>
        </div>
      </div>
    </header>
  );
}
