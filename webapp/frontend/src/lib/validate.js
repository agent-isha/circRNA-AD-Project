// Client-side checks give instant feedback; the backend repeats every check before predicting.
export const UNITS = {
  bsj_read_count: "Back-splice read counts (whole numbers)",
  rpm: "RPM: back-splice reads × 10⁶ / total mapped reads",
};

export const MAX_CSV_BYTES = 2_000_000;

// The model was trained only on this cell type; the backend refuses every other value.
export const CELL_TYPES = {
  TCPY: "Temporal-cortex pyramidal neurons, laser-captured (supported)",
  OTHER: "Other cell type or tissue (not supported)",
};

export function validateManual({ sampleId, cellType, unit, totalMappedReads, values }, features) {
  const errors = [];
  const fieldErrors = {};
  if (!sampleId.trim()) errors.push("Enter a sample ID.");
  if (cellType !== "TCPY")
    errors.push("The model only supports laser-captured temporal-cortex pyramidal neurons (TCPY). It cannot be used for other cell types or tissues.");
  if (!UNITS[unit]) errors.push("Choose a supported unit.");
  const lib = Number(totalMappedReads);
  if (totalMappedReads === "" || !Number.isInteger(lib) || lib <= 0)
    errors.push("Total mapped reads must be a positive whole number.");
  for (const f of features) {
    const raw = values[f.feature_id];
    if (raw === undefined || String(raw).trim() === "") {
      fieldErrors[f.feature_id] = "Required";
      continue;
    }
    const x = Number(raw);
    if (!Number.isFinite(x)) fieldErrors[f.feature_id] = "Not a number";
    else if (x < 0) fieldErrors[f.feature_id] = "Must be ≥ 0";
    else if (unit === "bsj_read_count" && !Number.isInteger(x)) fieldErrors[f.feature_id] = "Whole number";
  }
  const n = Object.keys(fieldErrors).length;
  if (n) errors.push(`${n} circRNA value${n > 1 ? "s need" : " needs"} fixing.`);
  return { ok: errors.length === 0, errors, fieldErrors };
}

export function checkCsvFile(file) {
  if (!file) return "Choose a CSV file.";
  if (!/\.csv$/i.test(file.name)) return "The file must be a .csv file.";
  if (file.size > MAX_CSV_BYTES) return "The file is larger than 2 MB.";
  if (file.size === 0) return "The file is empty.";
  return null;
}

// Template parser for the example button (template has no quoted fields).
export function parseTemplateRow(text) {
  const [head, row] = text.replace(/^﻿/, "").trim().split(/\r?\n/);
  const keys = head.split(",");
  const cells = row.split(",");
  return Object.fromEntries(keys.map((k, i) => [k, cells[i]]));
}
