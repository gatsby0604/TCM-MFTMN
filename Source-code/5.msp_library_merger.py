#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Merge multiple small MSP spectral libraries into one integrated MSP library.

Merge logic:
1. Multiple small MSP files can be processed in a single run:
   - Recommended: place all .msp files in one directory and set INPUT_MSP_DIR;
   - Alternatively, list the MSP files explicitly in INPUT_MSP_FILES.
2. Records are considered to represent the same compound based on Name + Formula + RT cluster;
   - Precursor_type is not used for merging because adduct annotations exported by MS-DIAL may be inaccurate.
3. MS/MS fragment peaks are neither combined nor intersected within the same RT cluster;
   - The measured MS/MS spectrum with the largest number of effective fragments is selected as the representative spectrum.
4. An effective fragment is defined as:
   - fragment m/z >= BEST_SPECTRUM_MIN_MZ
   - relative intensity >= BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT
5. When the final MSP library is written:
   - all original MS/MS peaks from the selected best record are retained;
   - candidate_herb_source_code and candidate_herb_source_latin are combined across all records in the duplicate group.
6. A merge_report.csv file is generated to trace each final MSP record to its source records.

Environment: Python 3.8 or later. The script does not require pandas and can be run offline.
"""

from __future__ import annotations

import csv
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median
from typing import Dict, List, Tuple, Optional, Any


# =============================================================================
# CONFIGURATION: modify user-defined settings in this section
# =============================================================================

CONFIG = {
    # -------------------------------------------------------------------------
    # Input mode 1: manually specify multiple MSP files.
    # If this list is not empty, the files listed here take priority.
    # Paths may be absolute or relative to the directory containing this script.
    # -------------------------------------------------------------------------
    "INPUT_MSP_FILES": [
        # Example:
         "YPFS_C_annotated_spectral_library.msp",
         "YPFS_F_annotated_spectral_library.msp",
    ],

    # -------------------------------------------------------------------------
    # Input mode 2: automatically read all .msp files in a directory.
    # This mode is used only when INPUT_MSP_FILES is empty.
    # Recommended: place all small MSP libraries in one directory and set its path here.
    # Use "." when the MSP files are located in the same directory as this script.
    # -------------------------------------------------------------------------
    "INPUT_MSP_DIR": ".",
    "INPUT_FILE_PATTERN": "*.msp",

    # Output directory and filenames
    "OUTPUT_DIR": "merged_msp_output",
    "OUTPUT_MSP_FILENAME": "integrated_merged_spectral_library.msp",
    "OUTPUT_REPORT_FILENAME": "merge_report.csv",
    "OUTPUT_CONFLICT_FILENAME": "name_formula_conflicts.csv",
    "OUTPUT_SUMMARY_FILENAME": "merge_summary.txt",

    # -------------------------------------------------------------------------
    # Sorting order for the final output.
    # Recommended for manuscript and supplementary-data review:
    # Structural type -> retention time -> compound name -> molecular formula.
    # This setting affects only output order and does not alter merge decisions.
    # -------------------------------------------------------------------------
    "SORT_OUTPUT_BY": ["Structural_Type", "RetentionTime", "Name", "Formula"],

    # Custom order of structural classes; adjust this list to match the manuscript.
    # Structural types not listed here are placed after the configured classes.
    "STRUCTURAL_TYPE_ORDER": [
        "OA", "Organic_acids", "Organic acids",
        "C", "Coumarins",
        "P", "PG", "Phenylpropanoid_glycosides", "Phenylpropanoid glycosides",
        "F", "Flavonoids",
        "N", "Alkaloids",
        "L", "Lignans",
        "S", "Steroidal_saponins", "Steroidal saponins",
        "T", "Triterpenoids",
        "O", "Others",
    ],

    # -------------------------------------------------------------------------
    # Retention-time tolerance used to identify duplicate records.
    # Records within the same Name + Formula group are merged only when assigned to the same RT cluster.
    # A tolerance of 0.30 min is recommended for the same LC method; 0.50 min may be considered for larger batch shifts.
    # -------------------------------------------------------------------------
    "RT_MERGE_TOL_MIN": 0.30,

    # Whether records with missing RetentionTime values are merged within the same Name + Formula group.
    # The default is False to avoid unintended merging; each missing-RT record is retained separately.
    "MERGE_MISSING_RT_RECORDS": False,

    # -------------------------------------------------------------------------
    # Rule for selecting the representative MS/MS spectrum:
    # effective fragment = m/z >= 50 and relative intensity >= 1%.
    # The record with the largest number of effective fragments is selected first.
    # -------------------------------------------------------------------------
    "BEST_SPECTRUM_MIN_MZ": 50.0,
    "BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT": 1.0,

    # Whether to retain all MS/MS peaks from the selected best record in the final MSP.
    # True retains all peaks without additional removal.
    "WRITE_ALL_PEAKS_FROM_BEST_SPECTRUM": True,

    # To limit the final number of peaks, set this to False and configure MAX_OUTPUT_PEAKS.
    # This option is disabled by default.
    "MAX_OUTPUT_PEAKS": 0,

    # Whether to write merge metadata into the MSP file. False is recommended for publication; use the report for traceability.
    "ADD_MERGE_INFO_TO_MSP": False,

    # Number of decimal places used for numerical output
    "RT_DECIMALS": 4,
    "MZ_DECIMALS": 6,
    "INTENSITY_DECIMALS": 6,

    # -------------------------------------------------------------------------
    # Mapping from herb-source codes to Latin pharmacopoeial names.
    # This mapping can standardize candidate_herb_source_latin values.
    # For codes not listed here, the original Latin source information is retained when available.
    # Additional herb-source mappings may be added as needed.
    # -------------------------------------------------------------------------
    "HERB_CODE_LATIN_MAP": {
        "AR": "Astragali Radix",
        "SR": "Saposhnikoviae Radix",
        "AMR": "Atractylodis Macrocephalae Rhizoma",
        "TP": "Trichosanthes kirilowii Maxim",
        "MO": "Magnolia obovata Thunberg",
        "CR": "Cinnamomi Ramulus",
        "AMB": "Allii Macrostemonis Bulbus",
        "PRPCA": "Pinelliae Rhizoma Praeparatum Cum Alumine",
        "AFI": "Aurantii Fructus Immaturus",
    },
}


# =============================================================================
# Data structures
# =============================================================================

@dataclass
class MSPRecord:
    """One parsed MSP record."""
    headers: Dict[str, str]
    peaks: List[Tuple[float, float]]
    source_file: str
    source_path: str
    record_index: int

    name_key: str = ""
    formula_key: str = ""
    rt_value: float = math.nan

    effective_peak_count: int = 0
    effective_intensity_sum: float = 0.0
    raw_peak_count: int = 0
    raw_intensity_sum: float = 0.0

    def get(self, key: str, default: str = "") -> str:
        return self.headers.get(key, default)


# =============================================================================
# Basic utilities
# =============================================================================

def clean_text(x: Any) -> str:
    if x is None:
        return ""
    s = str(x).replace("\r", " ").replace("\n", " ").replace("\t", " ")
    s = re.sub(r"\s+", " ", s).strip()
    if s.lower() in {"nan", "none", "null", "na"}:
        return ""
    return s


def to_float(x: Any, default: float = math.nan) -> float:
    try:
        s = clean_text(x)
        if not s:
            return default
        return float(s)
    except Exception:
        return default


def fmt_float(x: Any, decimals: int) -> str:
    v = to_float(x, math.nan)
    if math.isnan(v):
        return ""
    return f"{v:.{decimals}f}"


SUBSCRIPT_MAP = str.maketrans({
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
    "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
})


def normalize_name(name: str) -> str:
    """
    Normalize compound name for grouping.
    This normalized value is used only for duplicate grouping and does not modify the displayed Name.
    """
    s = clean_text(name).lower()
    # Normalize common quotation marks and dash characters.
    s = s.replace("′", "'").replace("’", "'").replace("`", "'")
    s = s.replace("–", "-").replace("—", "-").replace("−", "-")
    # Remove most non-alphanumeric characters to prevent punctuation-related grouping failures.
    s = re.sub(r"[^a-z0-9\u4e00-\u9fa5]+", "", s)
    return s


def parse_formula_to_counts(formula: str) -> Optional[Dict[str, int]]:
    """Parse simple molecular formula and return element counts."""
    s = clean_text(formula).translate(SUBSCRIPT_MAP)
    s = s.replace(" ", "").replace("·", ".")
    if "." in s:
        # Use the main formula component to avoid hydrate or salt-form interference.
        s = s.split(".")[0]
    if not s:
        return None
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not parts:
        return None
    joined = "".join(e + n for e, n in parts)
    if joined != s:
        # Return None when unsupported characters, such as parentheses, are present.
        return None
    counts: Dict[str, int] = {}
    for elem, num in parts:
        counts[elem] = counts.get(elem, 0) + (int(num) if num else 1)
    return counts


def canonical_formula(formula: str) -> str:
    """
    Return canonical formula key. Prefer Hill order: C, H, then alphabetical.
    If parsing fails, return cleaned formula.
    """
    counts = parse_formula_to_counts(formula)
    if not counts:
        return clean_text(formula).translate(SUBSCRIPT_MAP).replace(" ", "")

    elems: List[str] = []
    if "C" in counts:
        elems.append("C")
    if "H" in counts:
        elems.append("H")
    elems.extend(sorted(e for e in counts if e not in {"C", "H"}))

    out = []
    for e in elems:
        n = counts[e]
        out.append(e if n == 1 else f"{e}{n}")
    return "".join(out)


def normalize_adduct(adduct: str) -> str:
    """Precursor_type only for output/report, not for merge grouping."""
    s = clean_text(adduct)
    s = s.replace(" ", "")
    s = s.replace("[M+FA-H]-", "[M+HCOO]-")
    return s


def split_semicolon_values(text: str) -> List[str]:
    s = clean_text(text)
    if not s:
        return []
    parts = re.split(r"\s*;\s*|\s*,\s*", s)
    return [clean_text(p) for p in parts if clean_text(p)]


def unique_preserve_order(values: List[str]) -> List[str]:
    seen = set()
    out = []
    for v in values:
        vv = clean_text(v)
        if not vv:
            continue
        key = vv.lower()
        if key not in seen:
            seen.add(key)
            out.append(vv)
    return out


def get_header_case_insensitive(headers: Dict[str, str], candidates: List[str], default: str = "") -> str:
    if not headers:
        return default
    lower_map = {k.lower(): k for k in headers}
    for c in candidates:
        if c in headers:
            return headers[c]
        ck = c.lower()
        if ck in lower_map:
            return headers[lower_map[ck]]
    return default


def set_header_preferred(headers: Dict[str, str], preferred_key: str, value: Any) -> None:
    """Set header using preferred key, removing case-insensitive duplicates."""
    to_delete = [k for k in headers if k.lower() == preferred_key.lower() and k != preferred_key]
    for k in to_delete:
        headers.pop(k, None)
    headers[preferred_key] = clean_text(value)


# =============================================================================
# MSP parsing and writing
# =============================================================================

def is_peak_line(line: str) -> bool:
    return re.match(r"^\s*[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", line) is not None


def parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
    if not is_peak_line(line):
        return None
    parts = line.strip().split()
    if len(parts) < 2:
        return None
    try:
        return float(parts[0]), float(parts[1])
    except Exception:
        return None


def parse_msp_file(path: Path) -> List[MSPRecord]:
    """Parse MSP file into MSPRecord list."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()

    records: List[MSPRecord] = []
    current_headers: Dict[str, str] = {}
    current_peaks: List[Tuple[float, float]] = []
    in_record = False
    record_index = 0

    def finish_record():
        nonlocal current_headers, current_peaks, in_record, record_index
        if not current_headers and not current_peaks:
            return
        record_index += 1
        rec = MSPRecord(
            headers=dict(current_headers),
            peaks=list(current_peaks),
            source_file=path.name,
            source_path=str(path),
            record_index=record_index,
        )
        enrich_record_keys_and_scores(rec, CONFIG)
        records.append(rec)
        current_headers = {}
        current_peaks = []
        in_record = False

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        stripped = line.strip()

        # Blank line separates records.
        if not stripped:
            if in_record:
                finish_record()
            continue

        # Some MSP files may not have blank lines; a new Name starts a new record.
        if stripped.lower().startswith("name:") and (current_headers or current_peaks):
            finish_record()

        in_record = True

        if is_peak_line(stripped):
            p = parse_peak_line(stripped)
            if p is not None:
                current_peaks.append(p)
            continue

        if ":" in stripped:
            key, value = stripped.split(":", 1)
            key = clean_text(key)
            value = clean_text(value)
            if key:
                current_headers[key] = value

    if current_headers or current_peaks:
        finish_record()

    return records


def write_msp(records: List[MSPRecord], out_file: Path, cfg: Dict[str, Any]) -> None:
    out_file.parent.mkdir(parents=True, exist_ok=True)

    # Preferred order for common headers. Extra headers are written after these.
    preferred_order = [
        "Name",
        "Formula",
        "PrecursorMZ",
        "Precursor_type",
        "RetentionTime",
        "Evidence_level",
        "LogP",
        "Structural_Type",
        "candidate_herb_source_code",
        "candidate_herb_source_latin",
    ]

    with out_file.open("w", encoding="utf-8", newline="") as f:
        for rec in records:
            headers = dict(rec.headers)
            peaks = list(rec.peaks)

            if not cfg.get("WRITE_ALL_PEAKS_FROM_BEST_SPECTRUM", True):
                max_n = int(cfg.get("MAX_OUTPUT_PEAKS", 0) or 0)
                if max_n > 0:
                    peaks = sorted(peaks, key=lambda x: x[1], reverse=True)[:max_n]
                    peaks = sorted(peaks, key=lambda x: x[0])

            # Always update Num Peaks according to actual output peaks.
            set_header_preferred(headers, "Num Peaks", str(len(peaks)))

            written = set()
            for key in preferred_order:
                val = get_header_case_insensitive(headers, [key], default="")
                if val != "":
                    f.write(f"{key}: {val}\n")
                    written.add(key.lower())

            # Write extra headers, but avoid duplicate Num Peaks here.
            for key, val in headers.items():
                kl = key.lower()
                if kl in written or kl == "num peaks":
                    continue
                if clean_text(val) != "":
                    f.write(f"{key}: {val}\n")

            f.write(f"Num Peaks: {len(peaks)}\n")
            for mz, inten in peaks:
                f.write(
                    f"{mz:.{int(cfg.get('MZ_DECIMALS', 6))}f}\t"
                    f"{inten:.{int(cfg.get('INTENSITY_DECIMALS', 6))}f}\n"
                )
            f.write("\n")


# =============================================================================
# Record scoring and merge helpers
# =============================================================================

def enrich_record_keys_and_scores(rec: MSPRecord, cfg: Dict[str, Any]) -> None:
    name = get_header_case_insensitive(rec.headers, ["Name", "Compound", "Identification"])
    formula = get_header_case_insensitive(rec.headers, ["Formula", "Molecular formula", "Molecular Formula"])
    rt = get_header_case_insensitive(rec.headers, ["RetentionTime", "RETENTIONTIME", "RT", "rt", "tR(min)"])

    rec.name_key = normalize_name(name)
    rec.formula_key = canonical_formula(formula)
    rec.rt_value = to_float(rt, math.nan)

    rec.raw_peak_count = len(rec.peaks)
    rec.raw_intensity_sum = sum(max(0.0, inten) for _, inten in rec.peaks)

    rec.effective_peak_count, rec.effective_intensity_sum = calculate_effective_peak_metrics(
        rec.peaks,
        min_mz=float(cfg.get("BEST_SPECTRUM_MIN_MZ", 50.0)),
        min_rel_percent=float(cfg.get("BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT", 1.0)),
    )


def calculate_effective_peak_metrics(
    peaks: List[Tuple[float, float]],
    min_mz: float,
    min_rel_percent: float,
) -> Tuple[int, float]:
    """
    Effective fragments are used only to select the best spectrum.
    Final MSP still writes all peaks from the selected best record.
    """
    if not peaks:
        return 0, 0.0
    max_intensity = max((inten for _, inten in peaks), default=0.0)
    if max_intensity <= 0:
        return 0, 0.0

    count = 0
    total = 0.0
    for mz, inten in peaks:
        if mz < min_mz:
            continue
        rel = inten / max_intensity * 100.0
        if rel >= min_rel_percent:
            count += 1
            total += max(0.0, inten)
    return count, total


def collect_input_files(cfg: Dict[str, Any], script_dir: Path) -> List[Path]:
    files_config = cfg.get("INPUT_MSP_FILES", []) or []
    files: List[Path] = []

    if files_config:
        for item in files_config:
            p = Path(item)
            if not p.is_absolute():
                p = script_dir / p
            files.append(p)
    else:
        input_dir = Path(cfg.get("INPUT_MSP_DIR", "."))
        if not input_dir.is_absolute():
            input_dir = script_dir / input_dir
        pattern = cfg.get("INPUT_FILE_PATTERN", "*.msp")
        files = sorted(input_dir.glob(pattern))

    # Remove duplicates, keep order.
    out = []
    seen = set()
    for p in files:
        pp = p.resolve()
        if pp not in seen:
            seen.add(pp)
            out.append(pp)

    if not out:
        raise FileNotFoundError(
            "No MSP input files were found. Check CONFIG['INPUT_MSP_FILES'] or CONFIG['INPUT_MSP_DIR']."
        )

    missing = [str(p) for p in out if not p.exists()]
    if missing:
        raise FileNotFoundError("The following MSP input files do not exist:\n" + "\n".join(missing))

    return out


def cluster_records_by_rt(records: List[MSPRecord], rt_tol: float, merge_missing_rt: bool) -> List[List[MSPRecord]]:
    """
    Cluster records with same Name_key + Formula_key by RT.
    Precursor_type is not used.
    """
    numeric = [r for r in records if not math.isnan(r.rt_value)]
    missing = [r for r in records if math.isnan(r.rt_value)]

    clusters: List[List[MSPRecord]] = []
    numeric.sort(key=lambda r: r.rt_value)

    for rec in numeric:
        if not clusters:
            clusters.append([rec])
            continue
        current = clusters[-1]
        current_median = median([r.rt_value for r in current if not math.isnan(r.rt_value)])
        if abs(rec.rt_value - current_median) <= rt_tol:
            current.append(rec)
        else:
            clusters.append([rec])

    if missing:
        if merge_missing_rt:
            clusters.append(missing)
        else:
            for r in missing:
                clusters.append([r])

    return clusters


def select_best_record(cluster: List[MSPRecord]) -> MSPRecord:
    """
    Select one best MS/MS record in a RT cluster.

    Primary criterion: largest effective fragment count.
    First tie-breaker: highest summed intensity of effective fragments.
    Second tie-breaker: largest raw fragment count.
    Third tie-breaker: highest summed raw intensity.
    Final tie-breaker: retention time closest to the cluster median.
    """
    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_med = median(rt_values) if rt_values else math.nan

    def sort_key(r: MSPRecord):
        rt_distance = abs(r.rt_value - rt_med) if not math.isnan(r.rt_value) and not math.isnan(rt_med) else float("inf")
        return (
            -r.effective_peak_count,
            -r.effective_intensity_sum,
            -r.raw_peak_count,
            -r.raw_intensity_sum,
            rt_distance,
            r.source_file,
            r.record_index,
        )

    return sorted(cluster, key=sort_key)[0]


def merge_source_fields(cluster: List[MSPRecord], cfg: Dict[str, Any]) -> Tuple[str, str]:
    codes: List[str] = []
    latins_raw: List[str] = []

    for r in cluster:
        code_text = get_header_case_insensitive(r.headers, ["candidate_herb_source_code", "HERBSOURCECODE", "HerbCode", "Source"])
        latin_text = get_header_case_insensitive(r.headers, ["candidate_herb_source_latin", "HERBSOURCELATIN", "SourceLatin"])
        codes.extend(split_semicolon_values(code_text))
        latins_raw.extend(split_semicolon_values(latin_text))

    codes_unique = unique_preserve_order(codes)

    # Build Latin names. Prefer explicit code mapping when available.
    map_dict = cfg.get("HERB_CODE_LATIN_MAP", {}) or {}
    latins: List[str] = []
    for code in codes_unique:
        mapped = map_dict.get(code, "")
        if mapped:
            latins.append(mapped)

    # Keep raw latin values not already represented, and avoid repeating code-like placeholders.
    for latin in latins_raw:
        if latin in codes_unique:
            continue
        latins.append(latin)

    latins_unique = unique_preserve_order(latins)
    return "; ".join(codes_unique), "; ".join(latins_unique)


def merge_structural_type(cluster: List[MSPRecord]) -> str:
    vals: List[str] = []
    for r in cluster:
        vals.extend(split_semicolon_values(get_header_case_insensitive(r.headers, ["Structural_Type", "Structural type", "Class", "Type"])))
    return "; ".join(unique_preserve_order(vals))


def normalize_structural_type_token(value: str) -> str:
    """Normalize structural type text only for sorting."""
    s = clean_text(value)
    if not s:
        return ""
    s = s.replace(" ", "_")
    return s


def structural_type_sort_index(structural_type: str, cfg: Dict[str, Any]) -> int:
    """
    Return order index for Structural_Type.
    If multiple structural types are joined by ';', use the earliest type in configured order.
    Unknown/empty types are placed after configured types.
    """
    order = cfg.get("STRUCTURAL_TYPE_ORDER", []) or []
    order_map: Dict[str, int] = {}
    for i, item in enumerate(order):
        raw = clean_text(item)
        norm = normalize_structural_type_token(raw).lower()
        compact = re.sub(r"[^a-z0-9]+", "", raw.lower())
        order_map[raw.lower()] = i
        order_map[norm.lower()] = i
        order_map[compact] = i

    tokens = split_semicolon_values(structural_type)
    if not tokens:
        return len(order_map) + 9999

    best = len(order_map) + 9999
    for token in tokens:
        raw = clean_text(token)
        norm = normalize_structural_type_token(raw).lower()
        compact = re.sub(r"[^a-z0-9]+", "", raw.lower())
        idx = order_map.get(raw.lower(), order_map.get(norm, order_map.get(compact, len(order_map) + 9999)))
        best = min(best, idx)
    return best


def record_output_sort_key(rec: MSPRecord, cfg: Dict[str, Any]) -> Tuple[Any, ...]:
    """Sort final compounds by Structural_Type -> RetentionTime -> Name -> Formula."""
    st = get_header_case_insensitive(rec.headers, ["Structural_Type", "Structural type", "Class", "Type"])
    rt = to_float(get_header_case_insensitive(rec.headers, ["RetentionTime", "RETENTIONTIME", "RT", "rt", "tR(min)"]), math.nan)
    rt_key = rt if not math.isnan(rt) else float("inf")
    name = get_header_case_insensitive(rec.headers, ["Name", "Compound", "Identification"])
    formula = get_header_case_insensitive(rec.headers, ["Formula", "Molecular formula", "Molecular Formula"])
    return (
        structural_type_sort_index(st, cfg),
        normalize_structural_type_token(st).lower(),
        rt_key,
        normalize_name(name),
        canonical_formula(formula),
    )


def report_output_sort_key(row: Dict[str, Any], cfg: Dict[str, Any]) -> Tuple[Any, ...]:
    """Sort report rows the same way as final MSP records."""
    st = clean_text(row.get("Structural_Type", ""))
    rt = to_float(row.get("RT_Median", ""), math.nan)
    rt_key = rt if not math.isnan(rt) else float("inf")
    name = clean_text(row.get("Name", ""))
    formula = clean_text(row.get("Formula", ""))
    return (
        structural_type_sort_index(st, cfg),
        normalize_structural_type_token(st).lower(),
        rt_key,
        normalize_name(name),
        canonical_formula(formula),
    )


def best_evidence_level(cluster: List[MSPRecord]) -> str:
    nums = []
    raw_vals = []
    for r in cluster:
        val = get_header_case_insensitive(r.headers, ["Evidence_level", "EvidenceLevel", "Level"])
        if val:
            raw_vals.append(val)
        f = to_float(val, math.nan)
        if not math.isnan(f):
            nums.append(f)
    if nums:
        # Evidence level: 1 is better than 2, 2 better than 3.
        best = min(nums)
        if abs(best - int(best)) < 1e-9:
            return str(int(best))
        return str(best)
    return raw_vals[0] if raw_vals else ""


def choose_logp(cluster: List[MSPRecord], best: MSPRecord) -> str:
    best_val = get_header_case_insensitive(best.headers, ["LogP", "logP", "XLogP"])
    if clean_text(best_val):
        return clean_text(best_val)
    for r in cluster:
        val = get_header_case_insensitive(r.headers, ["LogP", "logP", "XLogP"])
        if clean_text(val):
            return clean_text(val)
    return ""


def make_merged_record(
    cluster: List[MSPRecord],
    best: MSPRecord,
    merged_id: str,
    cfg: Dict[str, Any],
) -> MSPRecord:
    headers = dict(best.headers)

    # Representative name/formula: use best record's display value, but normalized formula if needed.
    name = get_header_case_insensitive(best.headers, ["Name", "Compound", "Identification"])
    formula = get_header_case_insensitive(best.headers, ["Formula", "Molecular formula", "Molecular Formula"])
    precursor_mz = get_header_case_insensitive(best.headers, ["PrecursorMZ", "PEPMASS", "Precursor MZ"])
    precursor_type = get_header_case_insensitive(best.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"])

    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_med = median(rt_values) if rt_values else math.nan

    source_code, source_latin = merge_source_fields(cluster, cfg)
    structural_type = merge_structural_type(cluster)
    evidence = best_evidence_level(cluster)
    logp = choose_logp(cluster, best)

    set_header_preferred(headers, "Name", name)
    set_header_preferred(headers, "Formula", formula)
    set_header_preferred(headers, "PrecursorMZ", precursor_mz)
    set_header_preferred(headers, "Precursor_type", normalize_adduct(precursor_type))
    set_header_preferred(headers, "RetentionTime", fmt_float(rt_med, int(cfg.get("RT_DECIMALS", 4))))
    if evidence:
        set_header_preferred(headers, "Evidence_level", evidence)
    if logp:
        set_header_preferred(headers, "LogP", logp)
    if structural_type:
        set_header_preferred(headers, "Structural_Type", structural_type)
    if source_code:
        set_header_preferred(headers, "candidate_herb_source_code", source_code)
    if source_latin:
        set_header_preferred(headers, "candidate_herb_source_latin", source_latin)

    if cfg.get("ADD_MERGE_INFO_TO_MSP", False):
        set_header_preferred(headers, "Merged_ID", merged_id)
        set_header_preferred(headers, "Merged_Record_Count", str(len(cluster)))
        set_header_preferred(headers, "Best_Spectrum_Source_File", best.source_file)
        set_header_preferred(headers, "Best_Spectrum_Record_Index", str(best.record_index))

    merged = MSPRecord(
        headers=headers,
        peaks=list(best.peaks),
        source_file=best.source_file,
        source_path=best.source_path,
        record_index=best.record_index,
        name_key=best.name_key,
        formula_key=best.formula_key,
        rt_value=rt_med,
        effective_peak_count=best.effective_peak_count,
        effective_intensity_sum=best.effective_intensity_sum,
        raw_peak_count=best.raw_peak_count,
        raw_intensity_sum=best.raw_intensity_sum,
    )
    return merged


def make_report_row(cluster: List[MSPRecord], best: MSPRecord, merged_id: str, status: str, cfg: Dict[str, Any]) -> Dict[str, Any]:
    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_min = min(rt_values) if rt_values else math.nan
    rt_max = max(rt_values) if rt_values else math.nan
    rt_med = median(rt_values) if rt_values else math.nan

    source_code, source_latin = merge_source_fields(cluster, cfg)
    precursor_types = unique_preserve_order([
        normalize_adduct(get_header_case_insensitive(r.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"]))
        for r in cluster
    ])
    source_files = unique_preserve_order([r.source_file for r in cluster])
    record_ids = [f"{r.source_file}#record_{r.record_index}" for r in cluster]

    name = get_header_case_insensitive(best.headers, ["Name", "Compound", "Identification"])
    formula = get_header_case_insensitive(best.headers, ["Formula", "Molecular formula", "Molecular Formula"])

    return {
        "Merged_ID": merged_id,
        "Merge_Status": status,
        "Name": name,
        "Name_key": best.name_key,
        "Formula": formula,
        "Formula_key": best.formula_key,
        "Structural_Type": merge_structural_type(cluster),
        "RT_Median": fmt_float(rt_med, int(cfg.get("RT_DECIMALS", 4))),
        "RT_Min": fmt_float(rt_min, int(cfg.get("RT_DECIMALS", 4))),
        "RT_Max": fmt_float(rt_max, int(cfg.get("RT_DECIMALS", 4))),
        "Merged_Record_Count": len(cluster),
        "Merged_Source_Files": "; ".join(source_files),
        "Merged_Source_Record_IDs": "; ".join(record_ids),
        "Merged_Herb_Source_Code": source_code,
        "Merged_Herb_Source_Latin": source_latin,
        "Merged_Precursor_types_for_trace_only": "; ".join(precursor_types),
        "Best_Spectrum_Source_File": best.source_file,
        "Best_Spectrum_Record_Index": best.record_index,
        "Best_Record_RetentionTime": fmt_float(best.rt_value, int(cfg.get("RT_DECIMALS", 4))),
        "Best_Record_PrecursorMZ": get_header_case_insensitive(best.headers, ["PrecursorMZ", "PEPMASS", "Precursor MZ"]),
        "Best_Record_Precursor_type": normalize_adduct(get_header_case_insensitive(best.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"])),
        "Best_Effective_Peak_Count": best.effective_peak_count,
        "Best_Effective_Intensity_Sum": f"{best.effective_intensity_sum:.6f}",
        "Best_Raw_Peak_Count": best.raw_peak_count,
        "Best_Raw_Intensity_Sum": f"{best.raw_intensity_sum:.6f}",
        "Effective_Peak_Rule": f"mz>={cfg.get('BEST_SPECTRUM_MIN_MZ')} and rel_intensity>={cfg.get('BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT')}%",
    }


def write_csv(rows: List[Dict[str, Any]], out_file: Path) -> None:
    out_file.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        out_file.write_text("", encoding="utf-8-sig")
        return
    fieldnames: List[str] = []
    for row in rows:
        for k in row.keys():
            if k not in fieldnames:
                fieldnames.append(k)
    with out_file.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_formula_conflict_report(records: List[MSPRecord]) -> List[Dict[str, Any]]:
    by_name: Dict[str, List[MSPRecord]] = {}
    for r in records:
        if not r.name_key:
            continue
        by_name.setdefault(r.name_key, []).append(r)

    rows = []
    for name_key, group in by_name.items():
        formulas = unique_preserve_order([r.formula_key for r in group if r.formula_key])
        if len(formulas) <= 1:
            continue
        names = unique_preserve_order([get_header_case_insensitive(r.headers, ["Name", "Compound", "Identification"]) for r in group])
        rows.append({
            "Name_key": name_key,
            "Names": "; ".join(names),
            "Formula_Count": len(formulas),
            "Formulas": "; ".join(formulas),
            "Source_Records": "; ".join([f"{r.source_file}#record_{r.record_index}" for r in group]),
            "Note": "Same normalized Name has multiple Formula values; records are not merged across different Formula_key.",
        })
    return rows


# =============================================================================
# Main merge workflow
# =============================================================================

def merge_msp_libraries(cfg: Dict[str, Any]) -> Tuple[List[MSPRecord], List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    script_dir = Path(__file__).resolve().parent
    input_files = collect_input_files(cfg, script_dir)

    all_records: List[MSPRecord] = []
    per_file_counts = {}
    for p in input_files:
        recs = parse_msp_file(p)
        per_file_counts[p.name] = len(recs)
        all_records.extend(recs)

    # Filter out records without Name or Formula.
    usable_records = [r for r in all_records if r.name_key and r.formula_key]
    skipped_records = len(all_records) - len(usable_records)

    # Group by Name + Formula. Precursor_type is NOT used.
    grouped: Dict[Tuple[str, str], List[MSPRecord]] = {}
    for r in usable_records:
        grouped.setdefault((r.name_key, r.formula_key), []).append(r)

    merged_records: List[MSPRecord] = []
    report_rows: List[Dict[str, Any]] = []

    rt_tol = float(cfg.get("RT_MERGE_TOL_MIN", 0.30))
    merge_missing_rt = bool(cfg.get("MERGE_MISSING_RT_RECORDS", False))

    merged_counter = 0
    for (name_key, formula_key), records in sorted(grouped.items(), key=lambda x: (x[0][0], x[0][1])):
        clusters = cluster_records_by_rt(records, rt_tol=rt_tol, merge_missing_rt=merge_missing_rt)
        for cluster_idx, cluster in enumerate(clusters, start=1):
            merged_counter += 1
            merged_id = f"M{merged_counter:06d}"
            best = select_best_record(cluster)
            status = "MERGED" if len(cluster) > 1 else "SINGLE"
            merged = make_merged_record(cluster, best, merged_id, cfg)
            merged_records.append(merged)
            report_rows.append(make_report_row(cluster, best, merged_id, status, cfg))

    # Sort final output for article-friendly browsing:
    # Structural_Type -> RetentionTime -> Name -> Formula.
    paired = list(zip(merged_records, report_rows))
    paired.sort(key=lambda x: record_output_sort_key(x[0], cfg))

    # Renumber Merged_ID after sorting, so MSP/report IDs follow the final output order.
    merged_records = []
    report_rows = []
    for i, (rec, row) in enumerate(paired, start=1):
        new_id = f"M{i:06d}"
        row = dict(row)
        row["Merged_ID"] = new_id
        if cfg.get("ADD_MERGE_INFO_TO_MSP", False):
            set_header_preferred(rec.headers, "Merged_ID", new_id)
        merged_records.append(rec)
        report_rows.append(row)

    conflict_rows = build_formula_conflict_report(usable_records)

    summary = {
        "input_file_count": len(input_files),
        "input_files": [str(p) for p in input_files],
        "per_file_counts": per_file_counts,
        "raw_record_count": len(all_records),
        "usable_record_count": len(usable_records),
        "skipped_records_missing_name_or_formula": skipped_records,
        "name_formula_group_count": len(grouped),
        "merged_output_record_count": len(merged_records),
        "merged_cluster_count": sum(1 for row in report_rows if row.get("Merge_Status") == "MERGED"),
        "single_cluster_count": sum(1 for row in report_rows if row.get("Merge_Status") == "SINGLE"),
        "formula_conflict_name_count": len(conflict_rows),
        "rt_merge_tol_min": rt_tol,
        "best_spectrum_min_mz": cfg.get("BEST_SPECTRUM_MIN_MZ"),
        "best_spectrum_min_relative_intensity_percent": cfg.get("BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT"),
        "precursor_type_used_for_merge": False,
        "output_sort_rule": "Structural_Type -> RetentionTime -> Name -> Formula",
    }
    return merged_records, report_rows, conflict_rows, summary


def write_summary(summary: Dict[str, Any], out_file: Path) -> None:
    lines = []
    lines.append("MSP library merge summary")
    lines.append("=" * 60)
    lines.append("")
    lines.append(f"Input MSP file count: {summary['input_file_count']}")
    for p in summary["input_files"]:
        lines.append(f"  - {p}")
    lines.append("")
    lines.append("Records per file:")
    for fname, count in summary["per_file_counts"].items():
        lines.append(f"  - {fname}: {count}")
    lines.append("")
    lines.append(f"Raw MSP records: {summary['raw_record_count']}")
    lines.append(f"Usable records with Name + Formula: {summary['usable_record_count']}")
    lines.append(f"Skipped records missing Name or Formula: {summary['skipped_records_missing_name_or_formula']}")
    lines.append(f"Name + Formula groups: {summary['name_formula_group_count']}")
    lines.append(f"Final merged MSP records: {summary['merged_output_record_count']}")
    lines.append(f"Merged clusters (>1 record): {summary['merged_cluster_count']}")
    lines.append(f"Single-record clusters: {summary['single_cluster_count']}")
    lines.append(f"Name groups with Formula conflicts: {summary['formula_conflict_name_count']}")
    lines.append("")
    lines.append("Key rules:")
    lines.append(f"  - Merge key: Name_key + Formula_key + RT cluster")
    lines.append(f"  - RT cluster tolerance: ±{summary['rt_merge_tol_min']} min")
    lines.append("  - Precursor_type is NOT used for merge grouping; it is retained only from the selected best spectrum.")
    lines.append(
        "  - Best spectrum: maximum effective fragment count, "
        f"where effective fragment means m/z >= {summary['best_spectrum_min_mz']} "
        f"and relative intensity >= {summary['best_spectrum_min_relative_intensity_percent']}%."
    )
    lines.append("  - Final MSP keeps all MS/MS peaks from the selected best spectrum.")
    lines.append(f"  - Output sorting: {summary.get('output_sort_rule', '')}")
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    output_dir = Path(CONFIG.get("OUTPUT_DIR", "merged_msp_output"))
    if not output_dir.is_absolute():
        output_dir = script_dir / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 80)
    print("MSP library merger")
    print("=" * 80)
    print("Merge rule: Name + Formula + RT cluster")
    print("Precursor_type is NOT used for merge grouping.")
    print("Best spectrum rule: effective fragment count first.")
    print("Output sorting: Structural_Type -> RetentionTime -> Name -> Formula")
    print("")

    merged_records, report_rows, conflict_rows, summary = merge_msp_libraries(CONFIG)

    out_msp = output_dir / str(CONFIG.get("OUTPUT_MSP_FILENAME", "integrated_merged_spectral_library.msp"))
    out_report = output_dir / str(CONFIG.get("OUTPUT_REPORT_FILENAME", "merge_report.csv"))
    out_conflict = output_dir / str(CONFIG.get("OUTPUT_CONFLICT_FILENAME", "name_formula_conflicts.csv"))
    out_summary = output_dir / str(CONFIG.get("OUTPUT_SUMMARY_FILENAME", "merge_summary.txt"))

    write_msp(merged_records, out_msp, CONFIG)
    write_csv(report_rows, out_report)
    write_csv(conflict_rows, out_conflict)
    write_summary(summary, out_summary)

    print("Input files:")
    for p in summary["input_files"]:
        print(f"  - {p}")
    print("")
    print("Records per file:")
    for fname, count in summary["per_file_counts"].items():
        print(f"  - {fname}: {count}")
    print("")
    print(f"Raw MSP records: {summary['raw_record_count']}")
    print(f"Usable records: {summary['usable_record_count']}")
    print(f"Final merged MSP records: {summary['merged_output_record_count']}")
    print(f"Merged clusters (>1 record): {summary['merged_cluster_count']}")
    print(f"Single-record clusters: {summary['single_cluster_count']}")
    print(f"Formula-conflict name groups: {summary['formula_conflict_name_count']}")
    print("")
    print("Output files:")
    print(f"  MSP: {out_msp}")
    print(f"  report: {out_report}")
    print(f"  formula conflicts: {out_conflict}")
    print(f"  summary: {out_summary}")
    print("\nDone.")


if __name__ == "__main__":
    main()
