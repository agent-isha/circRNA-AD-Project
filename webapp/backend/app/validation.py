"""Input validation: parse samples, check names, units and values, and flag out-of-distribution input.

Each sample gets a list of issues. An "error" blocks the prediction; a "warning" is shown next to it.
Out-of-distribution rules (fixed in advance, relative to the 83 training donors):
  * total mapped reads outside the training range -> warning; below half the minimum or above
    twice the maximum -> error (the log2 transform depends on library size).
  * number of detected model circRNAs (count > 0) outside the training range -> warning;
    fewer than half the training minimum -> error (too sparse to say anything).
  * a detected circRNA whose log2 value is outside its training range -> flagged; more than 10%
    of the model circRNAs flagged -> error.
  * whole-profile similarity (app/profile.py): if the sample's 139-circRNA pattern is less similar to
    the training neurons than every training neuron was (leave-one-out), -> error. This catches
    samples from other cell types whose individual values all look plausible.
Scope rule (declared by the user, cannot be checked from the data): every sample must state its cell type,
and only "TCPY" (laser-captured temporal-cortex pyramidal neurons, as in training) is accepted. Testing on real
GSE218203 samples showed the data checks above cannot reliably tell dopamine neurons or fibroblasts apart.
"""

from __future__ import annotations

import csv
import io
import math
from dataclasses import dataclass, field

import numpy as np

from app.profile import profile_metrics

UNITS = ("bsj_read_count", "rpm")
RESERVED = ("sample_id", "cell_type", "unit", "total_mapped_reads")
SUPPORTED_CELL_TYPE = "TCPY"
CELL_TYPE_LABEL = "laser-captured temporal-cortex pyramidal neurons"
MAX_SAMPLES = 100
MAX_CSV_BYTES = 2_000_000
RPM_INTEGER_TOLERANCE = 0.05  # RPM x reads / 1e6 must be within 0.05 of a whole read count
MAX_OUT_OF_RANGE_FRACTION = 0.10


@dataclass
class Issue:
    level: str  # "error" | "warning" | "info"
    message: str


@dataclass
class SampleInput:
    sample_id: str
    unit: str
    total_mapped_reads: object
    values: dict
    cell_type: str | None = None


@dataclass
class ValidatedSample:
    sample_id: str
    issues: list = field(default_factory=list)
    counts: np.ndarray | None = None
    total_mapped_reads: float | None = None
    out_of_range: list = field(default_factory=list)
    profile: dict | None = None

    @property
    def ok(self) -> bool:
        return not any(i.level == "error" for i in self.issues)

    def add(self, level: str, message: str) -> None:
        self.issues.append(Issue(level, message))


def _number(value) -> float | None:
    if value is None or (isinstance(value, str) and value.strip() == ""):
        return None
    try:
        x = float(value)
    except (TypeError, ValueError):
        return math.nan
    return x


def parse_csv(text: str) -> tuple[list[SampleInput], list[Issue]]:
    """Wide CSV: one row per sample; columns sample_id, unit, total_mapped_reads, then circRNA IDs."""
    if len(text.encode()) > MAX_CSV_BYTES:
        return [], [Issue("error", f"File is larger than {MAX_CSV_BYTES // 1_000_000} MB.")]
    rows = list(csv.reader(io.StringIO(text.lstrip("﻿"))))
    rows = [r for r in rows if any(c.strip() for c in r)]
    if len(rows) < 2:
        return [], [Issue("error", "The CSV needs a header row and at least one sample row.")]
    header = [h.strip() for h in rows[0]]
    issues = []
    dupes = sorted({h for h in header if header.count(h) > 1})
    if dupes:
        issues.append(Issue("error", f"Duplicate column names: {', '.join(dupes[:5])}."))
    missing = [c for c in RESERVED if c not in header]
    if missing:
        issues.append(Issue("error", f"Missing required column(s): {', '.join(missing)}. Use the template."))
    if len(rows) - 1 > MAX_SAMPLES:
        issues.append(Issue("error", f"At most {MAX_SAMPLES} samples per file."))
    if issues:
        return [], issues
    samples = []
    for n, r in enumerate(rows[1:], start=2):
        if len(r) != len(header):
            issues.append(Issue("error", f"Row {n} has {len(r)} cells but the header has {len(header)}."))
            continue
        d = dict(zip(header, (c.strip() for c in r)))
        samples.append(SampleInput(d["sample_id"], d["unit"], d["total_mapped_reads"],
                                   {k: v for k, v in d.items() if k not in RESERVED}, d["cell_type"]))
    ids = [s.sample_id for s in samples]
    dup_ids = sorted({i for i in ids if ids.count(i) > 1 and i})
    if dup_ids:
        issues.append(Issue("error", f"Duplicate sample_id values: {', '.join(dup_ids[:5])}."))
    return samples, issues


def validate(sample: SampleInput, card: dict, all_model_inputs: set) -> ValidatedSample:
    out = ValidatedSample(sample_id=(sample.sample_id or "").strip())
    feats = [f["feature_id"] for f in card["features"]]
    if not out.sample_id:
        out.add("error", "sample_id is empty.")

    cell_type = (sample.cell_type or "").strip()
    if not cell_type:
        out.add("error", f"cell_type is required. The model only supports {SUPPORTED_CELL_TYPE} ({CELL_TYPE_LABEL}).")
    elif cell_type.upper() != SUPPORTED_CELL_TYPE:
        out.add("error", f"Cell type '{cell_type}' is not supported. The model was trained only on "
                         f"{SUPPORTED_CELL_TYPE} ({CELL_TYPE_LABEL}); its output for other cells or tissues is "
                         "not meaningful (in testing, control dopamine neurons and fibroblasts were scored as AD).")

    unit = (sample.unit or "").strip()
    if unit not in UNITS:
        out.add("error", f"Unit '{unit}' is not supported. Use one of: {', '.join(UNITS)}. "
                         "log2 values, FPB, TPM or other normalisations are not accepted.")

    lib = _number(sample.total_mapped_reads)
    lib_range = card["train_total_mapped_reads"]
    if lib is None or not math.isfinite(lib) or lib <= 0 or lib != int(lib):
        out.add("error", "total_mapped_reads must be a positive whole number (reads mapped to the genome).")
        lib = None
    elif not 0.5 * lib_range["min"] <= lib <= 2 * lib_range["max"]:
        out.add("error", f"total_mapped_reads {int(lib):,} is far outside the training range "
                         f"({lib_range['min']:,}-{lib_range['max']:,}); the model cannot be applied.")
    elif not lib_range["min"] <= lib <= lib_range["max"]:
        out.add("warning", f"total_mapped_reads {int(lib):,} is outside the training range "
                           f"({lib_range['min']:,}-{lib_range['max']:,}).")
    out.total_mapped_reads = lib

    names = set(sample.values)
    missing = [f for f in feats if f not in names]
    if missing:
        out.add("error", f"{len(missing)} model circRNA(s) missing, e.g. {', '.join(missing[:3])}.")
    unknown = sorted(names - all_model_inputs)
    if unknown:
        hg38 = {f["hg38_id"]: f["feature_id"] for f in card["features"]}
        hint = " They look like hg38 coordinates; use the hg19 feature_id from the template." \
            if any(u in hg38 or u.replace("-", "_").replace(":", "_") in hg38 for u in unknown) else ""
        out.add("error", f"{len(unknown)} column(s) are not circRNAs known to the model, e.g. "
                         f"{', '.join(unknown[:3])}.{hint}")
    extra_known = len(names & all_model_inputs) - len(set(feats) & names)
    if extra_known:
        out.add("info", f"{extra_known} other GSE218203 circRNA column(s) ignored: the final model gives them zero weight.")
    if missing or unknown or unit not in UNITS:
        return out

    raw = {f: _number(sample.values[f]) for f in feats}
    empty = [f for f, v in raw.items() if v is None]
    bad = [f for f, v in raw.items() if v is not None and not math.isfinite(v)]
    neg = [f for f, v in raw.items() if v is not None and math.isfinite(v) and v < 0]
    if empty:
        out.add("error", f"{len(empty)} missing value(s), e.g. {empty[0]}. Missing values are not imputed; enter 0 for "
                         "circRNAs with no back-splice reads.")
    if bad:
        out.add("error", f"{len(bad)} non-numeric value(s), e.g. {bad[0]}.")
    if neg:
        out.add("error", f"{len(neg)} negative value(s), e.g. {neg[0]}. Values look log-transformed; enter raw "
                         "read counts or RPM.")
    if empty or bad or neg or lib is None:
        return out

    x = np.array([raw[f] for f in feats])
    if unit == "bsj_read_count":
        if not np.allclose(x, np.round(x)):
            out.add("error", "bsj_read_count values must be whole numbers. Decimal values suggest RPM or another "
                             "normalised unit; choose the matching unit.")
            return out
        counts = np.round(x)
    else:
        implied = x * lib / 1e6
        off = np.abs(implied - np.round(implied))
        if (off > RPM_INTEGER_TOLERANCE).any():
            out.add("error", "These RPM values do not correspond to whole read counts for the given total_mapped_reads "
                             "(RPM = reads x 1e6 / total mapped reads). Check the unit and library size.")
            return out
        counts = np.round(implied)
    out.counts = counts

    detected = int((counts > 0).sum())
    d_range = card["train_detected_features"]
    if detected < d_range["min"] / 2:
        out.add("error", f"Only {detected} of {len(feats)} model circRNAs are detected (training minimum "
                         f"{d_range['min']}). The sample is too sparse for a meaningful estimate.")
    elif not d_range["min"] <= detected <= d_range["max"]:
        out.add("warning", f"{detected} model circRNAs detected; training samples had {d_range['min']}-{d_range['max']}.")

    log2 = np.log2((counts + 0.5) / (lib + 1) * 1e6)
    info = card["features"]
    flagged = [info[i]["feature_id"] for i in range(len(feats))
               if counts[i] > 0 and not info[i]["train_log2_min"] <= log2[i] <= info[i]["train_log2_max"]]
    out.out_of_range = flagged
    if len(flagged) > MAX_OUT_OF_RANGE_FRACTION * len(feats):
        out.add("error", f"{len(flagged)} circRNAs are outside the range seen in training (limit "
                         f"{int(MAX_OUT_OF_RANGE_FRACTION * len(feats))}). The sample is outside the model's supported data.")
    elif flagged:
        out.add("warning", f"{len(flagged)} circRNA value(s) outside the training range: {', '.join(flagged[:3])}"
                           f"{'...' if len(flagged) > 3 else ''}.")

    pc = card["profile_check"]
    m = profile_metrics(log2, np.asarray(pc["train_mean"]), np.asarray(pc["train_sd"]))
    out.profile = m
    if m["correlation"] < pc["min_correlation"] or m["distance"] > pc["max_distance"]:
        out.add("error", f"The overall circRNA profile does not resemble the training samples (correlation "
                         f"{m['correlation']:.2f}, lowest in training {pc['min_correlation']:.2f}; distance "
                         f"{m['distance']:.2f}, highest in training {pc['max_distance']:.2f}). The model was built "
                         "only on temporal-cortex pyramidal neurons; other cell types, tissues or pipelines are "
                         "outside its supported data.")
    return out
