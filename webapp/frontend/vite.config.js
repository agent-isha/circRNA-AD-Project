import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import tailwindcss from "@tailwindcss/vite";

// Ports live in ../dev.env (shared with start_backend.sh); real environment variables override them.
function devSettings() {
  const file = fileURLToPath(new URL("../dev.env", import.meta.url));
  const fromFile = {};
  try {
    for (const line of readFileSync(file, "utf8").split("\n")) {
      const m = line.match(/^\s*([A-Z_]+)\s*=\s*(.*?)\s*$/);
      if (m) fromFile[m[1]] = m[2];
    }
  } catch {
    /* dev.env is optional; defaults below */
  }
  const get = (key, fallback) => process.env[key] || fromFile[key] || fallback;
  return {
    target: process.env.API_PROXY || `http://${get("BACKEND_HOST", "127.0.0.1")}:${get("BACKEND_PORT", "8002")}`,
    port: Number(get("FRONTEND_PORT", "5173")),
  };
}

const { target, port } = devSettings();

// When FastAPI is down, Vite's proxy would answer with an empty 500. Return a clear 502 instead,
// so the page says the backend is unreachable rather than suggesting a model error.
function explainProxyErrors(proxy) {
  proxy.on("error", (err, req, res) => {
    console.error(`[proxy] ${req.method} ${req.url} -> ${target} failed: ${err.code || err.message}`);
    if (res.headersSent || typeof res.writeHead !== "function") return;
    res.writeHead(502, { "Content-Type": "application/json" });
    res.end(JSON.stringify({ detail: {
      message: `Cannot reach the backend at ${target} (${err.code || "connection error"}). ` +
        "Start it with ./start_backend.sh, or check BACKEND_PORT in webapp/dev.env.",
      code: "backend_unreachable",
    } }));
  });
}

export default defineConfig({
  plugins: [react(), tailwindcss()],
  server: {
    port, // if taken, Vite picks the next free port (e.g. 5174); the proxy works on any of them
    proxy: { "/api": { target, changeOrigin: false, configure: explainProxyErrors } },
  },
  test: {
    environment: "jsdom",
    setupFiles: "./src/test/setup.js",
    css: false,
  },
});
