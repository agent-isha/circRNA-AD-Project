import { describe, expect, it } from "vitest";
import { checkCsvFile, parseTemplateRow, validateManual } from "../lib/validate";

const features = [{ feature_id: "chr1_1_2" }, { feature_id: "chr2_3_4" }];
const base = { sampleId: "s1", cellType: "TCPY", unit: "bsj_read_count", totalMappedReads: "50000000", values: { chr1_1_2: "3", chr2_3_4: "0" } };

describe("validateManual", () => {
  it("accepts complete whole-number counts", () => {
    expect(validateManual(base, features).ok).toBe(true);
  });
  it("flags empty, negative and decimal counts per field", () => {
    const r = validateManual({ ...base, values: { chr1_1_2: "", chr2_3_4: "-1" } }, features);
    expect(r.ok).toBe(false);
    expect(r.fieldErrors).toEqual({ chr1_1_2: "Required", chr2_3_4: "Must be ≥ 0" });
    expect(validateManual({ ...base, values: { chr1_1_2: "1.5", chr2_3_4: "0" } }, features).fieldErrors.chr1_1_2).toBe("Whole number");
  });
  it("allows decimals for RPM but still needs a valid library size", () => {
    expect(validateManual({ ...base, unit: "rpm", values: { chr1_1_2: "0.04", chr2_3_4: "0" } }, features).ok).toBe(true);
    expect(validateManual({ ...base, totalMappedReads: "12.5" }, features).ok).toBe(false);
  });
});

it("refuses any cell type other than TCPY", () => {
  expect(validateManual({ ...base, cellType: "OTHER" }, features).errors[0]).toMatch(/only supports/);
  expect(validateManual({ ...base, cellType: "" }, features).ok).toBe(false);
});

describe("checkCsvFile", () => {
  it("rejects missing, non-csv, empty and oversized files", () => {
    expect(checkCsvFile(null)).toMatch(/Choose/);
    expect(checkCsvFile({ name: "a.xlsx", size: 10 })).toMatch(/\.csv/);
    expect(checkCsvFile({ name: "a.csv", size: 0 })).toMatch(/empty/);
    expect(checkCsvFile({ name: "a.csv", size: 3_000_000 })).toMatch(/2 MB/);
    expect(checkCsvFile({ name: "a.csv", size: 100 })).toBeNull();
  });
});

it("parses the template example row", () => {
  expect(parseTemplateRow("﻿sample_id,unit,x\nEX,rpm,3\n")).toEqual({ sample_id: "EX", unit: "rpm", x: "3" });
});
