#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prescription_mgf_msp_direct_annotation_v8.py

RT-prioritized prescription annotation with formula-derived theoretical ions, prescription-composition constraints, and MS/MS modified cosine scoring.

Applicable input files:
1) MS-DIAL Height table: prescription_height_table.csv
   - The first four rows commonly contain Class / File type / Injection order / Batch ID.
   - The actual header row is the row containing Alignment ID, Average Rt(min), Average Mz, and MS/MS spectrum.
   - Columns following MS/MS spectrum are treated as peak-height columns.
   - Prescription sample columns and blank columns are specified manually in CONFIG to avoid incorrect automatic classification.

2) Experimental prescription MGF: prescription_experimental_msms.mgf
   - Optional. If this file is unavailable, the script attempts to use the MS/MS spectrum column in the Height table.
   - Supports PEAKID in the TITLE field of MS-DIAL MGF files, for example:
     TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0

3) Integrated single-herb MSP library: integrated_single_herb_msp_library.msp
   - Each record should preferably contain: Name / Formula / PrecursorMZ / Precursor_type / RetentionTime /
     Evidence_level / LogP / Structural_Type / candidate_herb_source_code /
     candidate_herb_source_latin / Num Peaks / peaks

Output files:
annotation_output/prescription_annotation_results.csv
annotation_output/prescription_annotation_results.xlsx  if openpyxl is available
annotation_output/all_candidate_matches.csv             optional debugging output
annotation_output/annotation_run_report.txt

Core workflow:
MSP herb-source prefiltering -> RT matching -> formula-based theoretical m/z calculation -> ppm filtering -> export of all MS1-matched candidates
MS/MS modified cosine is calculated whenever possible and reported as supporting evidence for manual evaluation. By default, MS/MS similarity is not used as a hard filter for final output, and the final result table is formatted for publication.

Dependencies:
pandas, numpy
No dependency on RDKit, matchms, PubChem, or internet access.
"""

from __future__ import annotations

from pathlib import Path
from bisect import bisect_left, bisect_right
import csv
import math
import re
import sys
import time
from typing import Dict, List, Tuple, Optional, Any

import numpy as np
import pandas as pd


# =============================================================================
# 0. CONFIGURATION: EDIT THIS SECTION ONLY
# =============================================================================

CONFIG: Dict[str, Any] = {
    # -------------------------
    # Input file names
    # -------------------------
    "HEIGHT_TABLE_FILE": "prescription_height_table.csv",
    "EXPERIMENTAL_MGF_FILE": "prescription_experimental_msms.mgf",  # If unavailable, use the MS/MS spectrum column in the Height table
    "MSP_LIBRARY_FILE": "integrated_single_herb_msp_library.msp",

    # -------------------------
    # Output directory and file names
    # -------------------------
    "OUT_DIR": "annotation_output",
    "FINAL_RESULT_CSV": "prescription_annotation_results.csv",
    "FINAL_RESULT_XLSX": "prescription_annotation_results.xlsx",
    "DEBUG_ALL_MATCHES_CSV": "all_candidate_matches.csv",
    "RUN_REPORT_TXT": "annotation_run_report.txt",
    "WRITE_DEBUG_ALL_MATCHES": True,
    "WRITE_XLSX": True,

    # -------------------------
    # Herb-composition rules for each prescription
    # Prescription names should match the corresponding sample-column names after MS/MS spectrum in the Height table, such as GX/GXB/ZXG.
    # -------------------------
    "FORMULA_HERB_SOURCE_RULES": {
        "GX":  ["TP", "AMB"],
        "GXB": ["TP", "AMB", "PRPCA"],
        "ZXG": ["AFI", "AMB", "CR", "MO", "TP"],
    },

    # -------------------------
    # Manually specified prescription sample columns and blank columns in the Height table
    # These names must exactly match the peak-height column names located after MS/MS spectrum in the Height table.
    # Keep these settings together with FORMULA_HERB_SOURCE_RULES so that users can verify:
    #   1) MANUAL_SAMPLE_COLUMNS: columns representing prescriptions or samples
    #   2) MANUAL_BLANK_COLUMNS: columns representing blanks, solvent blanks, or KB samples
    # For multiple blanks, use ["Blank1", "Blank2", "Blank3"]; the mean blank response will be calculated automatically.
    # -------------------------
    "MANUAL_SAMPLE_COLUMNS": ["GX", "GXB", "ZXG"],
    "MANUAL_BLANK_COLUMNS": ["Blank"],

    # Mapping from Latin or full herb names to abbreviated codes, used when MSP source fields contain full names instead of codes.
    "HERB_NAME_TO_CODE": {
        "Trichosanthes kirilowii Maxim": "TP",
        "Trichosanthes kirilowii": "TP",
        "TP": "TP",

        "Allii Macrostemonis Bulbus": "AMB",
        "Allium macrostemon": "AMB",
        "AMB": "AMB",

        "Pinelliae Rhizoma Praeparatum Cum Alumine": "PRPCA",
        "Pinellia ternata": "PRPCA",
        "PRPCA": "PRPCA",

        "Aurantii Fructus Immaturus": "AFI",
        "Citrus aurantium": "AFI",
        "AFI": "AFI",

        "Cinnamomi Ramulus": "CR",
        "Cinnamomum cassia": "CR",
        "CR": "CR",

        "Magnolia obovata Thunberg": "MO",
        "Magnolia obovata": "MO",
        "MO": "MO",
    },

    # -------------------------
    # Matching thresholds
    # -------------------------
    "RT_TOL_MIN": 0.50,          # RT tolerance in min; 0.2 or 0.5 may be selected according to LC stability
    "MZ_TOL_PPM": 20.0,         # theoretical_mz versus prescription PrecursorMZ
    "FRAGMENT_TOL_DA": 0.05,    # MS/MS fragment tolerance; 0.02-0.05 Da is suitable for Orbitrap data and may be widened for lower-resolution data
    "MODIFIED_COSINE_THRESHOLD": 0.70,  # MS/MS modified cosine threshold; no hard minimum matched-fragment requirement is applied

    # -------------------------
    # MS/MS preprocessing
    # -------------------------
    "MIN_RELATIVE_INTENSITY_PERCENT": 0.0,   # 0 disables relative-intensity filtering; values such as 0.5 or 1 may be used
    "MAX_FRAGMENT_PEAKS": 100,               # Retain at most the top N fragment peaks per spectrum; None disables this limit
    "INTENSITY_TRANSFORM": "sqrt",          # sqrt / log / none
    "REMOVE_PRECURSOR_PEAK": False,
    "REMOVE_PRECURSOR_WINDOW_DA": 1.5,
    "DROP_FRAGMENTS_ABOVE_PRECURSOR": False,
    "FRAGMENT_ABOVE_PRECURSOR_MARGIN_DA": 1.0,

    # -------------------------
    # Theoretical ion settings
    # Ion mode is specified manually rather than inferred from the MS-DIAL Adduct type field.
    # ION_MODE:
    #   "positive": calculate only positive-mode theoretical precursor ions
    #   "negative": calculate only negative-mode theoretical precursor ions
    #   "both": calculate both positive- and negative-mode ions; this increases recall but may also increase false-positive candidates
    #
    # The MS-DIAL Adduct type field is still read but is not used to determine ion polarity or as a hard matching criterion.
    # -------------------------
    "ION_MODE": "positive",

    # Positive-mode theoretical precursor ions. Add or remove adducts as needed; more adducts increase recall, false positives, and computation time.
    "POSITIVE_THEORETICAL_ADDUCTS": [
        "[M]+",       # Radical cation / molecular ion, observed for some alkaloids and other positive-mode compounds
        "[M+H]+",
        "[M+Na]+",
        "[M+K]+",
        "[M+NH4]+",
        "[M+H-H2O]+",
        "[M+H-2H2O]+",
        "[M+H-3H2O]+",
        "[M+Na-H2O]+",
        "[M+Na-2H2O]+",
        "[M+K-H2O]+",
        "[M+NH4-H2O]+",
        "[M+2Na-H]+",
        "[M+Na+K-H]+",
        "[M+2K-H]+",
        "[M+ACN+H]+",
        "[M+ACN+Na]+",
        "[M+2H]2+",
        "[M+H+Na]2+",
        "[M+2Na]2+",
        "[2M+H]+",
        "[2M+Na]+",
        "[2M+K]+",
    ],

    # Negative-mode theoretical precursor ions. Add or remove adducts as needed.
    "NEGATIVE_THEORETICAL_ADDUCTS": [
        "[M-H]-",
        "[M+HCOO]-",
        "[M+CH3COO]-",
        "[M+Cl]-",
        "[M-H-H2O]-",
        "[M-H-2H2O]-",
        "[M-2H]2-",
        "[2M-H]-",
        "[2M+HCOO]-",
        "[2M+CH3COO]-",
        "[2M+Cl]-",
    ],

    # -------------------------
    # Abundance evaluation
    # final_prescription = prescriptions with responses above blank and herb-source overlap
    # -------------------------
    "ABUNDANCE_POSITIVE_RULE": "greater_than_blank_mean",  # Currently fixed as sample > blank_mean
    "ABUNDANCE_FOLD_OVER_BLANK": 1.0,                       # 1.0 retains any sample response above the mean blank response
    "TREAT_MISSING_BLANK_AS_ZERO": True,

    # -------------------------
    # Output controls
    # -------------------------
    # FINAL_OUTPUT_LEVEL:
    #   "ms1_all": export all candidates passing RT and MS1/theoretical-mz ppm criteria; recommended for high recall
    #   "msms_pass": export only candidates whose modified cosine reaches the threshold; more stringent
    #
    # FILTER_FINAL_BY_PRESCRIPTION_POSITIVE:
    #   False: do not require sample response > blank or a nonempty final_prescription; export all MS1-matched candidates
    #   True: in addition to FINAL_OUTPUT_LEVEL, require final_prescription to be nonempty
    "FINAL_OUTPUT_LEVEL": "ms1_all",
    "FILTER_FINAL_BY_PRESCRIPTION_POSITIVE": False,

    # Legacy compatibility parameter: version 8 no longer uses this switch to control final output.
    "OUTPUT_ONLY_FINAL_PRESCRIPTION_POSITIVE": False,

    # Publication-style final table: remove internal diagnostic columns and retain core evidence fields; the debug table retains full diagnostic information.
    "PUBLICATION_STYLE_FINAL_TABLE": True,
    "ROUND_DIGITS": 6,
}


# =============================================================================
# 1. BASIC UTILITY FUNCTIONS
# =============================================================================

def normalize_path(path_like: str | Path) -> Path:
    """Support Windows paths such as D:\\xxx and WSL paths such as /mnt/d/xxx."""
    raw = str(path_like).strip().strip('"').strip("'")
    if re.match(r"^[A-Za-z]:[\\/]", raw):
        drive = raw[0].lower()
        rest = raw[2:].replace("\\", "/").lstrip("/")
        return Path(f"/mnt/{drive}/{rest}")
    return Path(raw)


def is_empty(x: Any) -> bool:
    if x is None:
        return True
    try:
        if isinstance(x, float) and math.isnan(x):
            return True
    except Exception:
        pass
    s = str(x).strip()
    return s == "" or s.lower() in {"nan", "none", "null", "na"}


def clean_text(x: Any, max_len: int = 3000) -> str:
    if is_empty(x):
        return ""
    s = str(x).replace("\r", " ").replace("\n", " ").replace("\t", " ")
    s = re.sub(r"\s+", " ", s).strip()
    if len(s) > max_len:
        s = s[:max_len] + "..."
    return s


def to_float(x: Any, default: float = np.nan) -> float:
    try:
        if is_empty(x):
            return default
        # PEPMASS may contain a value such as "123.456 789".
        s = str(x).strip().split()[0]
        return float(s)
    except Exception:
        return default


def normalize_id(x: Any) -> str:
    """Normalize Alignment ID / PEAKID as a string and remove decimal suffixes such as .0."""
    if is_empty(x):
        return ""
    s = str(x).strip()
    try:
        f = float(s)
        if f.is_integer():
            return str(int(f))
    except Exception:
        pass
    return s


def ppm_error(obs_mz: float, ref_mz: float) -> float:
    if math.isnan(obs_mz) or math.isnan(ref_mz) or ref_mz == 0:
        return np.nan
    return (obs_mz - ref_mz) / ref_mz * 1e6


def round_or_blank(x: Any, ndigits: int = 6) -> Any:
    try:
        f = float(x)
        if math.isnan(f):
            return ""
        return round(f, ndigits)
    except Exception:
        return x


def find_col(columns: List[str], candidates: List[str], required: bool = True) -> Optional[str]:
    """Identify a column name using permissive matching rules."""
    col_list = list(columns)

    for cand in candidates:
        if cand in col_list:
            return cand

    lower_map = {str(c).strip().lower(): c for c in col_list}
    for cand in candidates:
        k = cand.strip().lower()
        if k in lower_map:
            return lower_map[k]

    def compact(s: str) -> str:
        return re.sub(r"[\s_\-()/]+", "", str(s).lower())

    compact_map = {compact(c): c for c in col_list}
    for cand in candidates:
        k = compact(cand)
        if k in compact_map:
            return compact_map[k]

    if required:
        raise KeyError(f"Required column was not found: {candidates}\nAvailable columns: {col_list}")
    return None


# =============================================================================
# 2. READ THE MS-DIAL HEIGHT TABLE
# =============================================================================

def read_csv_rows(path: Path) -> List[List[str]]:
    encodings = ["utf-8-sig", "utf-8", "gbk"]
    last_err = None
    for enc in encodings:
        try:
            with path.open("r", encoding=enc, errors="strict", newline="") as f:
                return list(csv.reader(f))
        except Exception as e:
            last_err = e
    raise RuntimeError(f"Failed to read CSV file: {path}; last_error={last_err}")


def detect_header_row(rows: List[List[str]]) -> int:
    """Locate the actual header row containing Alignment ID, Average Rt(min), Average Mz, and MS/MS spectrum."""
    required = ["Alignment ID", "Average Rt(min)", "Average Mz", "MS/MS spectrum"]
    for i, row in enumerate(rows):
        row_set = {str(x).strip() for x in row}
        if all(r in row_set for r in required):
            return i
    # Relax the requirement to support files without an exact Average Rt(min) header.
    for i, row in enumerate(rows):
        text = "\t".join(row).lower()
        if "alignment id" in text and "average mz" in text and "ms/ms spectrum" in text:
            return i
    raise ValueError("The actual MS-DIAL Height-table header row was not found. Confirm that the file contains Alignment ID / Average Rt(min) / Average Mz / MS/MS spectrum.")


def make_unique_headers(headers: List[str]) -> List[str]:
    """Make headers unique to prevent pandas errors caused by empty or duplicated column names."""
    out = []
    seen: Dict[str, int] = {}
    for i, h in enumerate(headers):
        name = str(h).strip()
        if not name:
            name = f"Unnamed_{i}"
        if name in seen:
            seen[name] += 1
            name = f"{name}.{seen[name]}"
        else:
            seen[name] = 0
        out.append(name)
    return out


def read_msdial_height_table(path_like: str | Path) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    path = normalize_path(path_like)
    if not path.exists():
        raise FileNotFoundError(f"Height table was not found: {path}")

    rows = read_csv_rows(path)
    header_idx = detect_header_row(rows)
    raw_header = rows[header_idx]
    header = make_unique_headers(raw_header)

    data_rows = []
    for r in rows[header_idx + 1:]:
        if not any(str(x).strip() for x in r):
            continue
        # Align each data row to the header length.
        if len(r) < len(header):
            r = r + [""] * (len(header) - len(r))
        elif len(r) > len(header):
            r = r[:len(header)]
        data_rows.append(r)

    df = pd.DataFrame(data_rows, columns=header)

    msms_col = find_col(header, ["MS/MS spectrum", "MSMS spectrum", "MS2 spectrum"], required=True)
    msms_idx = header.index(msms_col)
    height_start_idx = msms_idx + 1
    height_cols = [h for h in header[height_start_idx:] if h and not h.startswith("Unnamed_")]

    # Parse the Class / File type / Injection order / Batch ID metadata rows preceding the actual header.
    metadata_rows: Dict[str, Dict[str, str]] = {}
    for r in rows[:header_idx]:
        if len(r) <= msms_idx:
            continue
        label = str(r[msms_idx]).strip()
        if not label:
            continue
        values = r[height_start_idx:height_start_idx + len(height_cols)]
        values = values + [""] * (len(height_cols) - len(values))
        metadata_rows[label] = dict(zip(height_cols, [str(v).strip() for v in values]))

    # -------------------------------------------------------------------------
    # Manually specify prescription sample columns and blank columns.
    # Automatic classification based on File type / Blank / KB is intentionally disabled to avoid misclassification in formal analyses.
    # Users only need to define MANUAL_SAMPLE_COLUMNS and MANUAL_BLANK_COLUMNS in CONFIG.
    # -------------------------------------------------------------------------
    manual_sample_cols = list(CONFIG.get("MANUAL_SAMPLE_COLUMNS", []))
    manual_blank_cols = list(CONFIG.get("MANUAL_BLANK_COLUMNS", []))

    missing_sample_cols = [c for c in manual_sample_cols if c not in height_cols]
    missing_blank_cols = [c for c in manual_blank_cols if c not in height_cols]

    if missing_sample_cols:
        raise ValueError(
            f"Manually specified prescription/sample columns were not found in the Height table: {missing_sample_cols}\n"
            f"Available peak-height columns: {height_cols}\n"
            "Confirm that CONFIG['MANUAL_SAMPLE_COLUMNS'] exactly matches the table headers."
        )

    if missing_blank_cols:
        raise ValueError(
            f"Manually specified blank columns were not found in the Height table: {missing_blank_cols}\n"
            f"Available peak-height columns: {height_cols}\n"
            "Confirm that CONFIG['MANUAL_BLANK_COLUMNS'] exactly matches the table headers."
        )

    sample_cols = manual_sample_cols
    blank_cols = manual_blank_cols

    if not sample_cols:
        raise ValueError(
            "MANUAL_SAMPLE_COLUMNS is empty. Specify prescription/sample columns in CONFIG, for example:\n"
            "    \"MANUAL_SAMPLE_COLUMNS\": [\"GX\", \"GXB\", \"ZXG\"],"
        )

    if not blank_cols:
        raise ValueError(
            "MANUAL_BLANK_COLUMNS is empty. Specify blank columns in CONFIG, for example:\n"
            "    \"MANUAL_BLANK_COLUMNS\": [\"Blank\"],"
        )

    # Convert peak-height columns to numeric values.
    for col in height_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # Convert the core feature columns.
    id_col = find_col(list(df.columns), ["Alignment ID", "Peak ID", "ID"], required=True)
    rt_col = find_col(list(df.columns), ["Average Rt(min)", "Average RT(min)", "Average Rt", "RT", "RetentionTime"], required=True)
    mz_col = find_col(list(df.columns), ["Average Mz", "Average m/z", "PrecursorMZ", "Precursor MZ"], required=True)
    adduct_col = find_col(list(df.columns), ["Adduct type", "Adduct", "Precursor_type"], required=False)

    df["_feature_id"] = df[id_col].apply(normalize_id)
    df["_feature_rt"] = pd.to_numeric(df[rt_col], errors="coerce")
    df["_feature_mz"] = pd.to_numeric(df[mz_col], errors="coerce")
    df["_feature_adduct"] = df[adduct_col].astype(str) if adduct_col else ""

    info = {
        "height_table_file": str(path),
        "header_row_index_0based": header_idx,
        "id_col": id_col,
        "rt_col": rt_col,
        "mz_col": mz_col,
        "adduct_col": adduct_col or "",
        "msms_spectrum_col": msms_col,
        "height_columns": height_cols,
        "sample_columns": sample_cols,
        "blank_columns": blank_cols,
        "metadata_rows": metadata_rows,
        "feature_count": len(df),
    }
    return df, info


# =============================================================================
# 3. PARSE THE INTEGRATED MSP LIBRARY
# =============================================================================

def split_msp_records(text: str) -> List[str]:
    records = []
    cur = []
    for line in text.splitlines():
        if line.startswith("Name:") and cur:
            records.append("\n".join(cur).strip() + "\n")
            cur = [line]
        else:
            cur.append(line)
    if cur:
        block = "\n".join(cur).strip()
        if block:
            records.append(block + "\n")
    return [r for r in records if re.search(r"^Name:", r, flags=re.M)]


def parse_msp_block(block: str) -> Dict[str, Any]:
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    in_peaks = False

    for line in block.splitlines():
        s = line.strip()
        if not s:
            continue

        if in_peaks:
            p = parse_peak_line(s)
            if p is not None:
                peaks.append(p)
            continue

        lower = s.lower()
        if lower.startswith("num peaks") or lower.startswith("numpeaks"):
            if ":" in s:
                k, v = s.split(":", 1)
                meta[k.strip()] = v.strip()
            in_peaks = True
            continue

        if ":" in s:
            k, v = s.split(":", 1)
            meta[k.strip()] = v.strip()
        else:
            p = parse_peak_line(s)
            if p is not None:
                peaks.append(p)
                in_peaks = True

    def first(keys: List[str]) -> str:
        for k in keys:
            for kk, vv in meta.items():
                if kk.strip().lower() == k.strip().lower() and not is_empty(vv):
                    return str(vv).strip()
        return ""

    rec = {
        "Name": first(["Name"]),
        "Formula": first(["Formula", "FORMULA"]),
        "MSP_PrecursorMZ": to_float(first(["PrecursorMZ", "Precursor_mz", "PEPMASS"]), np.nan),
        "MSP_Precursor_type": first(["Precursor_type", "Precursor Type", "PrecursorType", "Adduct"]),
        "RetentionTime": to_float(first(["RetentionTime", "RETENTIONTIME", "RT", "RTINMINUTES"]), np.nan),
        "Evidence_level": first(["Evidence_level", "Evidence Level"]),
        "LogP": first(["LogP", "logP", "XLogP", "XLOGP", "MolLogP"]),
        "Structural_Type": first(["Structural_Type", "Structural Type", "Type"]),
        "candidate_herb_source_code": first(["candidate_herb_source_code", "Candidate_Herb_Source_Code", "Herb_Source_Code", "Source"]),
        "candidate_herb_source_latin": first(["candidate_herb_source_latin", "Candidate_Herb_Source_Latin", "Herb_Source_Latin", "Latin"]),
        "peaks": peaks,
        "raw_meta": meta,
    }
    return rec


def load_msp_library(path_like: str | Path) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    path = normalize_path(path_like)
    if not path.exists():
        raise FileNotFoundError(f"MSP file was not found: {path}")
    text = path.read_text(encoding="utf-8", errors="ignore")
    blocks = split_msp_records(text)
    records = []
    for i, block in enumerate(blocks, start=1):
        rec = parse_msp_block(block)
        rec["msp_record_index"] = i
        records.append(rec)
    df = pd.DataFrame(records)

    # Retain only records containing Formula, RT, and MS/MS peaks.
    before = len(df)
    df["RetentionTime"] = pd.to_numeric(df["RetentionTime"], errors="coerce")
    df = df[df["Formula"].astype(str).str.strip().ne("")].copy()
    df = df.dropna(subset=["RetentionTime"]).copy()
    df = df[df["peaks"].apply(lambda x: isinstance(x, list) and len(x) > 0)].copy()

    info = {
        "msp_library_file": str(path),
        "msp_records_raw": len(blocks),
        "msp_records_valid_formula_rt_msms": len(df),
        "msp_records_dropped": before - len(df),
    }
    return df.reset_index(drop=True), info


# =============================================================================
# 4. PARSE THE MGF FILE AND THE HEIGHT-TABLE MS/MS SPECTRUM COLUMN
# =============================================================================

def parse_title_fields(title: str) -> Dict[str, str]:
    out = {}
    if not title:
        return out
    for part in str(title).split("|"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        k, v = part.split("=", 1)
        out[k.strip().upper()] = v.strip()
    return out


def extract_mgf_feature_id(meta: Dict[str, str], fallback: Optional[int] = None) -> str:
    # Prefer PEAKID because the ID field in an MS-DIAL 5.0 TITLE may not correspond to Alignment ID.
    title = ""
    for k, v in meta.items():
        if k.upper() == "TITLE":
            title = v
            break
    title_fields = parse_title_fields(title)
    if "PEAKID" in title_fields:
        return normalize_id(title_fields["PEAKID"])

    for key in ["PEAKID", "SCANS", "SCAN", "FEATURE_ID", "FEATUREID", "ALIGNMENTID", "ALIGNMENT ID"]:
        for k, v in meta.items():
            if k.upper().replace(" ", "") == key.upper().replace(" ", ""):
                sid = normalize_id(v)
                if sid:
                    return sid

    # Use the ID field in TITLE only as a final fallback.
    if "ID" in title_fields:
        sid = normalize_id(title_fields["ID"])
        if sid:
            return sid

    if fallback is not None:
        return str(fallback)
    return ""


def parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
    s = str(line).strip()
    if not s:
        return None
    parts = s.split()
    if len(parts) < 2:
        return None
    try:
        return float(parts[0]), float(parts[1])
    except Exception:
        return None


def parse_mgf_file(path_like: str | Path) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, Any]]:
    path = normalize_path(path_like)
    if not path.exists():
        return {}, {"mgf_file": str(path), "mgf_loaded": False, "mgf_spectrum_count": 0}

    spectra_by_id: Dict[str, Dict[str, Any]] = {}
    spectra_all = []

    in_block = False
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    block_i = 0

    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        upper = s.upper()
        if upper == "BEGIN IONS":
            in_block = True
            meta = {}
            peaks = []
            continue
        if upper == "END IONS":
            if in_block:
                block_i += 1
                feature_id = extract_mgf_feature_id(meta, fallback=block_i)
                pepmass = to_float(meta.get("PEPMASS", meta.get("PRECURSORMZ", np.nan)), np.nan)
                rt = np.nan
                if "RTINMINUTES" in meta:
                    rt = to_float(meta.get("RTINMINUTES"), np.nan)
                elif "RTINSECONDS" in meta:
                    rt = to_float(meta.get("RTINSECONDS"), np.nan) / 60.0
                elif "RT" in meta:
                    rt = to_float(meta.get("RT"), np.nan)
                spec = {
                    "feature_id": feature_id,
                    "pepmass": pepmass,
                    "rt": rt,
                    "title": meta.get("TITLE", ""),
                    "meta": dict(meta),
                    "peaks": peaks,
                }
                spectra_all.append(spec)
                if feature_id and feature_id not in spectra_by_id:
                    spectra_by_id[feature_id] = spec
            in_block = False
            meta = {}
            peaks = []
            continue
        if not in_block:
            continue
        if "=" in s and not re.match(r"^[0-9.+\-Ee]+\s+[0-9.+\-Ee]+", s):
            k, v = s.split("=", 1)
            meta[k.strip().upper()] = v.strip()
        else:
            p = parse_peak_line(s)
            if p is not None:
                peaks.append(p)

    info = {
        "mgf_file": str(path),
        "mgf_loaded": True,
        "mgf_spectrum_count": len(spectra_all),
        "mgf_spectrum_with_feature_id_count": len(spectra_by_id),
    }
    return spectra_by_id, info


def parse_height_msms_spectrum_cell(cell: Any) -> List[Tuple[float, float]]:
    """Parse an MS-DIAL Height-table MS/MS spectrum cell, for example: 100.06688:150184 101.07023:0."""
    if is_empty(cell):
        return []
    s = str(cell).strip()
    if not s:
        return []
    peaks: List[Tuple[float, float]] = []

    # Support the mz:intensity format.
    for m in re.finditer(r"([0-9]+(?:\.[0-9]+)?)\s*[:;,]\s*([0-9]+(?:\.[0-9]+)?)", s):
        mz = to_float(m.group(1), np.nan)
        inten = to_float(m.group(2), np.nan)
        if not math.isnan(mz) and not math.isnan(inten) and inten > 0:
            peaks.append((mz, inten))

    if peaks:
        return peaks

    # Support paired m/z and intensity values separated by spaces.
    nums = re.findall(r"[0-9]+(?:\.[0-9]+)?", s)
    if len(nums) >= 2 and len(nums) % 2 == 0:
        for i in range(0, len(nums), 2):
            mz = to_float(nums[i], np.nan)
            inten = to_float(nums[i + 1], np.nan)
            if not math.isnan(mz) and not math.isnan(inten) and inten > 0:
                peaks.append((mz, inten))
    return peaks


def get_experimental_peaks_for_feature(row: pd.Series,
                                       spectra_by_id: Dict[str, Dict[str, Any]],
                                       msms_col: str) -> Tuple[List[Tuple[float, float]], str]:
    fid = normalize_id(row.get("_feature_id", ""))
    if fid and fid in spectra_by_id:
        peaks = spectra_by_id[fid].get("peaks", [])
        if peaks:
            return peaks, "MGF_by_PeakID"

    # Fallback: use the MS/MS spectrum field in the Height table.
    peaks2 = parse_height_msms_spectrum_cell(row.get(msms_col, ""))
    if peaks2:
        return peaks2, "Height_MS/MS_spectrum_column"

    return [], "no_experimental_msms"


# =============================================================================
# 5. MOLECULAR FORMULA AND THEORETICAL ION m/z
# =============================================================================

# Monoisotopic atomic masses
ATOMIC_MASS = {
    "H": 1.00782503223,
    "C": 12.00000000000,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "F": 18.99840316273,
    "Cl": 34.968852682,
    "Br": 78.9183376,
    "I": 126.9044719,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Si": 27.97692653465,
    "B": 11.00930536,
}

ELECTRON = 0.000548579909
PROTON = 1.007276466621
H2O = 2 * ATOMIC_MASS["H"] + ATOMIC_MASS["O"]
NH4_PLUS = ATOMIC_MASS["N"] + 4 * ATOMIC_MASS["H"] - 0.000548579909  # Approximate NH4+ mass
NA_PLUS = ATOMIC_MASS["Na"] - 0.000548579909
K_PLUS = ATOMIC_MASS["K"] - 0.000548579909
FORMATE_ADDUCT = 44.998201       # Common mass increment for [M+HCOO]- / [M+FA-H]-
ACETATE_ADDUCT = 59.013851       # Common mass increment for [M+CH3COO]- / [M+Ac-H]-
ACN = 2 * ATOMIC_MASS["C"] + 3 * ATOMIC_MASS["H"] + ATOMIC_MASS["N"]  # CH3CN
CL_MINUS = ATOMIC_MASS["Cl"] + 0.000548579909


def normalize_formula(formula: str) -> str:
    s = clean_text(formula, 500)
    s = s.translate(str.maketrans({
        "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
        "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
    }))
    s = re.sub(r"\s+", "", s)
    # Remove a possible charge suffix.
    s = re.sub(r"[+\-]+$", "", s)
    return s


def parse_formula(formula: str) -> Dict[str, int]:
    s = normalize_formula(formula)
    if not s:
        return {}
    counts: Dict[str, int] = {}
    pos = 0
    pattern = re.compile(r"([A-Z][a-z]?)([0-9]*)")
    for m in pattern.finditer(s):
        if m.start() != pos:
            # Continue parsing when unrecognized characters occur; raise an exception here if stricter validation is required.
            pass
        elem = m.group(1)
        num = int(m.group(2)) if m.group(2) else 1
        counts[elem] = counts.get(elem, 0) + num
        pos = m.end()
    return counts


def neutral_mass_from_formula(formula: str) -> float:
    counts = parse_formula(formula)
    if not counts:
        return np.nan
    mass = 0.0
    for elem, n in counts.items():
        if elem not in ATOMIC_MASS:
            return np.nan
        mass += ATOMIC_MASS[elem] * n
    return mass


def theoretical_mz_from_formula_adduct(formula: str, adduct: str) -> float:
    m = neutral_mass_from_formula(formula)
    if math.isnan(m):
        return np.nan
    a = str(adduct).strip()

    # Positive mode: monomeric ions
    if a == "[M]+":
        # The theoretical radical molecular cation is the neutral monoisotopic mass minus one electron mass.
        return m - ELECTRON
    if a == "[M+H]+":
        return m + PROTON
    if a == "[M+Na]+":
        return m + NA_PLUS
    if a == "[M+K]+":
        return m + K_PLUS
    if a == "[M+NH4]+":
        return m + NH4_PLUS
    if a == "[M+H-H2O]+":
        return m + PROTON - H2O
    if a == "[M+H-2H2O]+":
        return m + PROTON - 2 * H2O
    if a == "[M+H-3H2O]+":
        return m + PROTON - 3 * H2O
    if a == "[M+Na-H2O]+":
        return m + NA_PLUS - H2O
    if a == "[M+Na-2H2O]+":
        return m + NA_PLUS - 2 * H2O
    if a == "[M+K-H2O]+":
        return m + K_PLUS - H2O
    if a == "[M+NH4-H2O]+":
        return m + NH4_PLUS - H2O
    if a == "[M+2Na-H]+":
        return m + 2 * NA_PLUS - PROTON
    if a == "[M+Na+K-H]+":
        return m + NA_PLUS + K_PLUS - PROTON
    if a == "[M+2K-H]+":
        return m + 2 * K_PLUS - PROTON
    if a == "[M+ACN+H]+":
        return m + ACN + PROTON
    if a == "[M+ACN+Na]+":
        return m + ACN + NA_PLUS

    # Positive mode: doubly charged ions
    if a == "[M+2H]2+":
        return (m + 2 * PROTON) / 2.0
    if a == "[M+H+Na]2+":
        return (m + PROTON + NA_PLUS) / 2.0
    if a == "[M+2Na]2+":
        return (m + 2 * NA_PLUS) / 2.0

    # Positive mode: dimeric ions
    if a == "[2M+H]+":
        return 2 * m + PROTON
    if a == "[2M+Na]+":
        return 2 * m + NA_PLUS
    if a == "[2M+K]+":
        return 2 * m + K_PLUS

    # Negative mode: monomeric ions
    if a == "[M-H]-":
        return m - PROTON
    if a == "[M+HCOO]-":
        return m + FORMATE_ADDUCT
    if a == "[M+CH3COO]-":
        return m + ACETATE_ADDUCT
    if a == "[M+Cl]-":
        return m + CL_MINUS
    if a == "[M-H-H2O]-":
        return m - PROTON - H2O
    if a == "[M-H-2H2O]-":
        return m - PROTON - 2 * H2O

    # Negative mode: doubly charged ions
    if a == "[M-2H]2-":
        return (m - 2 * PROTON) / 2.0

    # Negative mode: dimeric ions
    if a == "[2M-H]-":
        return 2 * m - PROTON
    if a == "[2M+HCOO]-":
        return 2 * m + FORMATE_ADDUCT
    if a == "[2M+CH3COO]-":
        return 2 * m + ACETATE_ADDUCT
    if a == "[2M+Cl]-":
        return 2 * m + CL_MINUS

    return np.nan


def infer_feature_ion_mode(row: pd.Series, config: Dict[str, Any]) -> str:
    """
    Use a manually specified positive or negative ion mode.

    Ion polarity is not inferred from the MS-DIAL Adduct type field because this field is software-predicted and may be unreliable.
    To change ion mode, modify only CONFIG["ION_MODE"]: positive / negative / both.
    The row parameter is retained only for interface compatibility.
    """
    mode = str(config.get("ION_MODE", "negative")).strip().lower()
    if mode in {"positive", "pos", "p", "+"}:
        return "positive"
    if mode in {"negative", "neg", "n", "-"}:
        return "negative"
    if mode in {"both", "all", "posneg", "+-"}:
        return "both"
    raise ValueError(
        f"Invalid CONFIG['ION_MODE'] setting: {config.get('ION_MODE')!r}. "
        "Allowed values are 'positive', 'negative', or 'both'."
    )


def get_theoretical_adducts_for_feature(row: pd.Series, config: Dict[str, Any]) -> List[str]:
    mode = infer_feature_ion_mode(row, config)
    if mode == "positive":
        return list(config.get("POSITIVE_THEORETICAL_ADDUCTS", []))
    if mode == "negative":
        return list(config.get("NEGATIVE_THEORETICAL_ADDUCTS", []))
    return list(config.get("POSITIVE_THEORETICAL_ADDUCTS", [])) + list(config.get("NEGATIVE_THEORETICAL_ADDUCTS", []))


# =============================================================================
# 6. MS/MS modified cosine / modified cosine
# =============================================================================

def preprocess_peaks(peaks: List[Tuple[float, float]], precursor_mz: float, config: Dict[str, Any]) -> List[Tuple[float, float]]:
    if not peaks:
        return []
    cleaned: List[Tuple[float, float]] = []
    for mz, inten in peaks:
        mz = to_float(mz, np.nan)
        inten = to_float(inten, np.nan)
        if math.isnan(mz) or math.isnan(inten) or inten <= 0:
            continue

        if config.get("REMOVE_PRECURSOR_PEAK", False) and not math.isnan(precursor_mz):
            win = float(config.get("REMOVE_PRECURSOR_WINDOW_DA", 1.5))
            if abs(mz - precursor_mz) <= win:
                continue

        if config.get("DROP_FRAGMENTS_ABOVE_PRECURSOR", False) and not math.isnan(precursor_mz):
            margin = float(config.get("FRAGMENT_ABOVE_PRECURSOR_MARGIN_DA", 1.0))
            if mz > precursor_mz + margin:
                continue

        cleaned.append((mz, inten))

    if not cleaned:
        return []

    max_i = max(i for _, i in cleaned)
    min_rel = float(config.get("MIN_RELATIVE_INTENSITY_PERCENT", 0.0)) / 100.0
    if min_rel > 0:
        cleaned = [(mz, inten) for mz, inten in cleaned if inten / max_i >= min_rel]

    top_n = config.get("MAX_FRAGMENT_PEAKS", None)
    if top_n is not None and len(cleaned) > int(top_n):
        cleaned = sorted(cleaned, key=lambda x: x[1], reverse=True)[:int(top_n)]

    transform = str(config.get("INTENSITY_TRANSFORM", "sqrt")).lower()
    if transform == "sqrt":
        cleaned = [(mz, math.sqrt(inten)) for mz, inten in cleaned]
    elif transform == "log":
        cleaned = [(mz, math.log1p(inten)) for mz, inten in cleaned]
    elif transform == "none":
        pass
    else:
        raise ValueError(f"Unknown INTENSITY_TRANSFORM: {transform}")

    norm = math.sqrt(sum(i * i for _, i in cleaned))
    if norm <= 0:
        return []
    cleaned = [(mz, inten / norm) for mz, inten in cleaned]
    cleaned.sort(key=lambda x: x[0])
    return cleaned


def greedy_direct_cosine(query_peaks: List[Tuple[float, float]],
                         ref_peaks: List[Tuple[float, float]],
                         tolerance_da: float) -> Tuple[float, int, str]:
    """Direct cosine: match only query_mz approximately equal to ref_mz, without precursor-shift correction."""
    if not query_peaks or not ref_peaks:
        return 0.0, 0, ""

    candidate_pairs = []
    for qi, (qmz, qint) in enumerate(query_peaks):
        for ri, (rmz, rint) in enumerate(ref_peaks):
            diff = abs(qmz - rmz)
            if diff <= tolerance_da:
                candidate_pairs.append((qint * rint, diff, qi, ri, qmz, rmz))

    if not candidate_pairs:
        return 0.0, 0, ""

    candidate_pairs.sort(key=lambda x: (-x[0], x[1]))
    used_q = set()
    used_r = set()
    score = 0.0
    matched = []

    for prod, diff, qi, ri, qmz, rmz in candidate_pairs:
        if qi in used_q or ri in used_r:
            continue
        used_q.add(qi)
        used_r.add(ri)
        score += prod
        matched.append(f"{qmz:.4f}")

    return float(score), len(matched), "; ".join(matched[:80])


def greedy_modified_cosine(query_peaks: List[Tuple[float, float]],
                           ref_peaks: List[Tuple[float, float]],
                           tolerance_da: float,
                           precursor_shift: float) -> Tuple[float, int, str]:
    """
    Modified cosine scoring.

    Two fragment-matching modes are allowed:
    1) direct:  query_mz ≈ ref_mz
    2) shifted: query_mz ≈ ref_mz + precursor_shift

    Here, precursor_shift = query precursor m/z - reference/library precursor m/z.
    This supports different precursor-ion forms of the same compound in the single-herb library and prescription sample,
    allowing shifted fragment matches caused by the precursor-mass difference.
    """
    if not query_peaks or not ref_peaks:
        return 0.0, 0, ""

    if precursor_shift is None or math.isnan(precursor_shift):
        precursor_shift = 0.0

    candidate_pairs = []
    for qi, (qmz, qint) in enumerate(query_peaks):
        for ri, (rmz, rint) in enumerate(ref_peaks):
            diff_direct = abs(qmz - rmz)
            diff_shifted = abs(qmz - (rmz + precursor_shift))

            if diff_direct <= tolerance_da or diff_shifted <= tolerance_da:
                if diff_direct <= diff_shifted:
                    candidate_pairs.append((qint * rint, diff_direct, qi, ri, qmz, rmz, "direct"))
                else:
                    candidate_pairs.append((qint * rint, diff_shifted, qi, ri, qmz, rmz, "shifted"))

    if not candidate_pairs:
        return 0.0, 0, ""

    candidate_pairs.sort(key=lambda x: (-x[0], x[1]))
    used_q = set()
    used_r = set()
    score = 0.0
    matched = []

    for prod, diff, qi, ri, qmz, rmz, match_type in candidate_pairs:
        if qi in used_q or ri in used_r:
            continue
        used_q.add(qi)
        used_r.add(ri)
        score += prod
        # Publication-style concise output: record only matched experimental MS/MS m/z values, without direct/shifted labels or error details.
        matched.append(f"{qmz:.4f}")

    return float(score), len(matched), "; ".join(matched[:80])


# =============================================================================
# 7. HERB-SOURCE PROCESSING AND PRESCRIPTION ASSIGNMENT
# =============================================================================

def normalize_herb_code_token(x: Any, config: Dict[str, Any]) -> str:
    s = clean_text(x, 300)
    if not s:
        return ""
    mapping = config.get("HERB_NAME_TO_CODE", {}) or {}

    # Exact matching
    for k, v in mapping.items():
        if s == k:
            return str(v).strip().upper()

    s_upper = s.upper().strip()
    s_compact = re.sub(r"[\s_\-;/,|（）()\[\]{}\.]+", "", s_upper)

    # Permissive matching against the mapping table
    for k, v in mapping.items():
        k_upper = str(k).upper().strip()
        k_compact = re.sub(r"[\s_\-;/,|（）()\[\]{}\.]+", "", k_upper)
        if s_upper == k_upper or s_compact == k_compact:
            return str(v).strip().upper()
        if k_upper and k_upper in s_upper:
            return str(v).strip().upper()
        if k_compact and k_compact in s_compact:
            return str(v).strip().upper()

    # Return common abbreviated codes directly.
    if re.fullmatch(r"[A-Z0-9]+", s_upper):
        return s_upper
    return s_upper


def split_herb_source_codes(x: Any, config: Dict[str, Any]) -> List[str]:
    s = clean_text(x, 3000)
    if not s:
        return []
    parts = re.split(r"[;|/,]+", s)
    out = []
    seen = set()
    for p in parts:
        code = normalize_herb_code_token(p, config)
        if code and code not in seen:
            out.append(code)
            seen.add(code)
    return out


def prefilter_msp_by_formula_herbs(msp_df: pd.DataFrame, config: Dict[str, Any]) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    rules = config.get("FORMULA_HERB_SOURCE_RULES", {}) or {}
    all_herbs = set()
    for herbs in rules.values():
        for h in herbs:
            all_herbs.add(normalize_herb_code_token(h, config))

    keep_mask = []
    source_code_list = []
    for _, row in msp_df.iterrows():
        codes = split_herb_source_codes(row.get("candidate_herb_source_code", ""), config)
        source_code_list.append(codes)
        keep_mask.append(bool(set(codes) & all_herbs))

    out = msp_df.copy()
    out["_source_codes"] = source_code_list
    before = len(out)
    out = out[keep_mask].copy().reset_index(drop=True)
    info = {
        "msp_records_before_herb_prefilter": before,
        "msp_records_after_herb_prefilter": len(out),
        "formula_herb_union": ";".join(sorted(all_herbs)),
    }
    return out, info


def get_active_prescriptions(height_info: Dict[str, Any], config: Dict[str, Any]) -> List[str]:
    sample_cols = set(height_info.get("sample_columns", []))
    rules = config.get("FORMULA_HERB_SOURCE_RULES", {}) or {}
    active = [p for p in rules.keys() if p in sample_cols]
    if not active:
        # If sample-column names do not exactly match the rule names, retain all rule names; subsequent abundance checks will evaluate missing columns as false.
        active = list(rules.keys())
    return active


def compute_blank_mean(row: pd.Series, blank_cols: List[str], config: Dict[str, Any]) -> float:
    vals = []
    for c in blank_cols:
        if c in row.index:
            v = to_float(row.get(c), np.nan)
            if not math.isnan(v):
                vals.append(v)
    if vals:
        return float(np.mean(vals))
    return 0.0 if config.get("TREAT_MISSING_BLANK_AS_ZERO", True) else np.nan


def compute_abundance_positive(row: pd.Series,
                               active_prescriptions: List[str],
                               blank_cols: List[str],
                               config: Dict[str, Any]) -> List[str]:
    blank_mean = compute_blank_mean(row, blank_cols, config)
    if math.isnan(blank_mean):
        return []
    fold = float(config.get("ABUNDANCE_FOLD_OVER_BLANK", 1.0))
    positive = []
    for p in active_prescriptions:
        if p not in row.index:
            continue
        v = to_float(row.get(p), np.nan)
        if math.isnan(v):
            continue
        if v > blank_mean * fold:
            positive.append(p)
    return positive


def trace_source_by_prescription(source_codes: List[str],
                                 active_prescriptions: List[str],
                                 config: Dict[str, Any]) -> Dict[str, str]:
    rules = config.get("FORMULA_HERB_SOURCE_RULES", {}) or {}
    source_set = set(source_codes)
    out = {}
    for p in active_prescriptions:
        allowed = [normalize_herb_code_token(h, config) for h in rules.get(p, [])]
        matched = [h for h in allowed if h in source_set]
        out[f"{p}_matched_herbs"] = "; ".join(matched)
    return out


# =============================================================================
# 8. MAIN MATCHING WORKFLOW
# =============================================================================

def build_rt_index(msp_df: pd.DataFrame) -> Tuple[pd.DataFrame, List[float]]:
    df = msp_df.sort_values("RetentionTime").reset_index(drop=True).copy()
    rt_values = df["RetentionTime"].astype(float).tolist()
    return df, rt_values


def candidate_rt_slice(sorted_msp: pd.DataFrame, rt_values: List[float], feature_rt: float, rt_tol: float) -> pd.DataFrame:
    if math.isnan(feature_rt):
        return sorted_msp.iloc[0:0]
    left = bisect_left(rt_values, feature_rt - rt_tol)
    right = bisect_right(rt_values, feature_rt + rt_tol)
    if right <= left:
        return sorted_msp.iloc[0:0]
    return sorted_msp.iloc[left:right]


def match_features(height_df: pd.DataFrame,
                   height_info: Dict[str, Any],
                   msp_df: pd.DataFrame,
                   spectra_by_id: Dict[str, Dict[str, Any]],
                   config: Dict[str, Any]) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    active_prescriptions = get_active_prescriptions(height_info, config)
    blank_cols = height_info.get("blank_columns", [])
    msms_col = height_info["msms_spectrum_col"]

    sorted_msp, rt_values = build_rt_index(msp_df)
    rt_tol = float(config["RT_TOL_MIN"])
    mz_tol_ppm = float(config["MZ_TOL_PPM"])
    frag_tol = float(config["FRAGMENT_TOL_DA"])
    cos_th = float(config["MODIFIED_COSINE_THRESHOLD"])
    ndigits = int(config.get("ROUND_DIGITS", 6))

    final_rows = []
    debug_rows = []

    counters = {
        "features_total": len(height_df),
        "features_with_exp_msms": 0,

        # Pair counts: numbers of feature-candidate combinations
        "rt_candidate_pairs": 0,
        "ms1_candidate_pairs": 0,
        "ppm_candidate_pairs": 0,  # Legacy report field equivalent to ms1_candidate_pairs
        "msms_pass_pairs": 0,

        # Feature counts: numbers of features with at least one candidate passing each step
        "rt_pass_features": 0,
        "ms1_pass_features": 0,
        "msms_pass_features": 0,
        "final_output_features": 0,
        "final_output_rows": 0,
    }
    rt_pass_feature_ids = set()
    ms1_pass_feature_ids = set()
    msms_pass_feature_ids = set()
    final_output_feature_ids = set()

    mz_cache: Dict[Tuple[str, str], float] = {}

    for _, frow in height_df.iterrows():
        fid = normalize_id(frow.get("_feature_id", ""))
        feature_rt = to_float(frow.get("_feature_rt"), np.nan)
        feature_mz = to_float(frow.get("_feature_mz"), np.nan)
        if not fid or math.isnan(feature_rt) or math.isnan(feature_mz):
            continue

        exp_peaks_raw, exp_source = get_experimental_peaks_for_feature(frow, spectra_by_id, msms_col)
        if exp_peaks_raw:
            counters["features_with_exp_msms"] += 1

        abundance_positive = compute_abundance_positive(frow, active_prescriptions, blank_cols, config)

        rt_cands = candidate_rt_slice(sorted_msp, rt_values, feature_rt, rt_tol)
        if rt_cands.empty:
            continue
        counters["rt_candidate_pairs"] += len(rt_cands)
        rt_pass_feature_ids.add(fid)

        adducts = get_theoretical_adducts_for_feature(frow, config)

        # Preprocess query peaks once for the current feature.
        q_peaks = preprocess_peaks(exp_peaks_raw, feature_mz, config) if exp_peaks_raw else []

        for _, cand in rt_cands.iterrows():
            formula = clean_text(cand.get("Formula", ""), 500)
            if not formula:
                continue

            # RT error
            cand_rt = to_float(cand.get("RetentionTime"), np.nan)
            rt_err = feature_rt - cand_rt if not math.isnan(cand_rt) else np.nan

            # Calculate all theoretical ions for this candidate and retain the passing ion with the smallest absolute ppm error.
            best = None
            for adduct in adducts:
                key = (formula, adduct)
                if key in mz_cache:
                    theo_mz = mz_cache[key]
                else:
                    theo_mz = theoretical_mz_from_formula_adduct(formula, adduct)
                    mz_cache[key] = theo_mz
                if math.isnan(theo_mz):
                    continue
                ppm = ppm_error(feature_mz, theo_mz)
                if math.isnan(ppm):
                    continue
                if abs(ppm) <= mz_tol_ppm:
                    item = (abs(ppm), ppm, adduct, theo_mz)
                    if best is None or item[0] < best[0]:
                        best = item

            if best is None:
                continue

            abs_ppm, signed_ppm, matched_adduct, theoretical_mz = best
            counters["ms1_candidate_pairs"] += 1
            counters["ppm_candidate_pairs"] += 1  # Legacy field name
            ms1_pass_feature_ids.add(fid)

            # MS/MS modified cosine
            lib_peaks_raw = cand.get("peaks", [])
            # Prefer the original MSP precursor m/z; use theoretical_mz only when the MSP value is missing.
            # precursor_shift = measured prescription precursor m/z - precursor m/z in the single-herb MSP library.
            # This shift is required for modified cosine scoring with shifted-fragment matching.
            lib_precursor = to_float(cand.get("MSP_PrecursorMZ"), np.nan)
            if math.isnan(lib_precursor):
                lib_precursor = theoretical_mz
            precursor_shift = feature_mz - lib_precursor if not math.isnan(lib_precursor) else 0.0

            r_peaks = preprocess_peaks(lib_peaks_raw, lib_precursor, config)
            direct_cos, direct_matched_count, direct_matched_fragments = greedy_direct_cosine(q_peaks, r_peaks, frag_tol)
            modified_cos, modified_matched_count, matched_fragments = greedy_modified_cosine(
                q_peaks, r_peaks, frag_tol, precursor_shift
            )

            # Since version 7, MS/MS similarity is reported as a score rather than used as a hard filter for final output.
            # PASS/FAIL labels are retained to support manual assessment based on modified_cosine.
            msms_pass = bool(modified_cos >= cos_th)
            if msms_pass:
                counters["msms_pass_pairs"] += 1
                msms_pass_feature_ids.add(fid)

            if not exp_peaks_raw:
                msms_score_status = "NO_EXPERIMENTAL_MSMS"
            elif not q_peaks or not r_peaks:
                msms_score_status = "NO_USABLE_MSMS_PEAKS"
            elif msms_pass:
                msms_score_status = "PASS"
            else:
                msms_score_status = "LOW_SCORE"

            source_codes = cand.get("_source_codes", [])
            if not isinstance(source_codes, list):
                source_codes = split_herb_source_codes(cand.get("candidate_herb_source_code", ""), config)
            trace_cols = trace_source_by_prescription(source_codes, active_prescriptions, config)

            source_compatible = [p for p in active_prescriptions if clean_text(trace_cols.get(f"{p}_matched_herbs", ""))]
            final_prescription = [p for p in active_prescriptions if (p in abundance_positive and p in source_compatible)]

            base_out = {
                "Alignment ID": fid,
                "RetentionTime": round_or_blank(feature_rt, ndigits),
                "matched_theoretical_adduct": matched_adduct,
                "theoretical_mz": round_or_blank(theoretical_mz, ndigits),
                "PrecursorMZ": round_or_blank(feature_mz, ndigits),
                "Formula": formula,
                "mz_error_ppm": round_or_blank(signed_ppm, ndigits),
                "Name": clean_text(cand.get("Name", ""), 1000),
                "Evidence_level": clean_text(cand.get("Evidence_level", ""), 100),
                "LogP": clean_text(cand.get("LogP", ""), 100),
                "Structural_Type": clean_text(cand.get("Structural_Type", ""), 300),
                "candidate_herb_source_code": clean_text(cand.get("candidate_herb_source_code", ""), 1000),
                "candidate_herb_source_latin": clean_text(cand.get("candidate_herb_source_latin", ""), 2000),
                "modified_cosine": round_or_blank(modified_cos, ndigits),
                "direct_cosine": round_or_blank(direct_cos, ndigits),
                "experimental_msms_source": exp_source,
                "matched_fragments": matched_fragments,
            }
            base_out.update(trace_cols)
            base_out["final_prescription"] = "; ".join(final_prescription)

            # Diagnostic information
            debug_out = dict(base_out)
            debug_out.update({
                "rt_error_min": round_or_blank(rt_err, ndigits),
                "modified_matched_peaks": modified_matched_count,
                "direct_matched_peaks": direct_matched_count,
                "precursor_shift_for_modified_cosine": round_or_blank(precursor_shift, ndigits),
                "direct_matched_fragments": direct_matched_fragments,
                "MSMS_score_status": msms_score_status,
                "MSMS_match_status": msms_score_status,
                "experimental_msms_source": exp_source,
                "abundance_positive_prescriptions": "; ".join(abundance_positive),
                "source_compatible_prescriptions": "; ".join(source_compatible),
                "MSP_Precursor_type": clean_text(cand.get("MSP_Precursor_type", ""), 100),
                "MSP_PrecursorMZ": round_or_blank(cand.get("MSP_PrecursorMZ", np.nan), ndigits),
                "MSP_RetentionTime": round_or_blank(cand.get("RetentionTime", np.nan), ndigits),
                "msp_record_index": cand.get("msp_record_index", ""),
            })
            debug_rows.append(debug_out)

            # Since version 7, all candidates passing RT and MS1 criteria are included in the final table by default.
            # MS/MS modified cosine is reported as a score and is not used as the default filtering criterion.
            final_output_level = str(config.get("FINAL_OUTPUT_LEVEL", "ms1_all")).lower().strip()
            if final_output_level in {"msms", "msms_pass", "ms2", "ms2_pass"}:
                include_in_final = msms_pass
            elif final_output_level in {"ms1", "ms1_all", "all_ms1", "ppm", "ppm_pass"}:
                include_in_final = True
            else:
                raise ValueError(
                    f"Unknown FINAL_OUTPUT_LEVEL: {final_output_level}. "
                    'Allowed values are "ms1_all" or "msms_pass".'
                )

            if config.get("FILTER_FINAL_BY_PRESCRIPTION_POSITIVE", False) and not final_prescription:
                include_in_final = False

            if include_in_final:
                final_rows.append(base_out)
                final_output_feature_ids.add(fid)

    counters["rt_pass_features"] = len(rt_pass_feature_ids)
    counters["ms1_pass_features"] = len(ms1_pass_feature_ids)
    counters["msms_pass_features"] = len(msms_pass_feature_ids)
    counters["final_output_features"] = len(final_output_feature_ids)

    final_df = pd.DataFrame(final_rows)
    debug_df = pd.DataFrame(debug_rows)

    # Final column order, including dynamically generated prescription columns
    dynamic_cols = [f"{p}_matched_herbs" for p in active_prescriptions]
    final_cols = [
        "Alignment ID",
        "RetentionTime",
        "matched_theoretical_adduct",
        "theoretical_mz",
        "PrecursorMZ",
        "Formula",
        "mz_error_ppm",
        "Name",
        "Evidence_level",
        "LogP",
        "Structural_Type",
        "candidate_herb_source_code",
        "candidate_herb_source_latin",
        "modified_cosine",
        "direct_cosine",
        "experimental_msms_source",
        "matched_fragments",
    ] + dynamic_cols + ["final_prescription"]

    for c in final_cols:
        if c not in final_df.columns:
            final_df[c] = ""
    final_df = final_df[final_cols]

    # Sort by Alignment ID, descending modified cosine, and absolute ppm error.
    if not final_df.empty:
        tmp = final_df.copy()
        tmp["_cos"] = pd.to_numeric(tmp["modified_cosine"], errors="coerce")
        tmp["_abs_ppm"] = pd.to_numeric(tmp["mz_error_ppm"], errors="coerce").abs()
        tmp["_idnum"] = pd.to_numeric(tmp["Alignment ID"], errors="coerce")
        tmp = tmp.sort_values(["_idnum", "_cos", "_abs_ppm"], ascending=[True, False, True])
        final_df = tmp.drop(columns=["_cos", "_abs_ppm", "_idnum"])

    counters["final_output_rows"] = len(final_df)
    counters["active_prescriptions"] = ";".join(active_prescriptions)
    counters["blank_columns"] = ";".join(blank_cols)
    counters["sample_columns"] = ";".join(height_info.get("sample_columns", []))

    return final_df, debug_df, counters


# =============================================================================
# 9. WRITE OUTPUT FILES AND RUN REPORT
# =============================================================================

def write_outputs(final_df: pd.DataFrame,
                  debug_df: pd.DataFrame,
                  report_info: Dict[str, Any],
                  config: Dict[str, Any]) -> Dict[str, Path]:
    out_dir = normalize_path(config["OUT_DIR"])
    out_dir.mkdir(parents=True, exist_ok=True)

    final_csv = out_dir / config["FINAL_RESULT_CSV"]
    final_df.to_csv(final_csv, index=False, encoding="utf-8-sig")

    paths = {"final_csv": final_csv}

    if config.get("WRITE_XLSX", True):
        final_xlsx = out_dir / config["FINAL_RESULT_XLSX"]
        try:
            final_df.to_excel(final_xlsx, index=False)
            paths["final_xlsx"] = final_xlsx
        except Exception as e:
            report_info["xlsx_write_warning"] = f"Failed to write XLSX output, possibly because openpyxl is unavailable: {e}"

    if config.get("WRITE_DEBUG_ALL_MATCHES", True):
        debug_csv = out_dir / config["DEBUG_ALL_MATCHES_CSV"]
        debug_df.to_csv(debug_csv, index=False, encoding="utf-8-sig")
        paths["debug_csv"] = debug_csv

    report_txt = out_dir / config["RUN_REPORT_TXT"]
    with report_txt.open("w", encoding="utf-8") as f:
        f.write("Prescription MGF-MSP direct annotation run report\n")
        f.write("=" * 70 + "\n")
        for k, v in report_info.items():
            f.write(f"{k}: {v}\n")
    paths["report_txt"] = report_txt
    return paths


# =============================================================================
# 10. main
# =============================================================================

def main() -> None:
    t0 = time.time()
    cfg = dict(CONFIG)

    height_file = normalize_path(cfg["HEIGHT_TABLE_FILE"])
    mgf_file = normalize_path(cfg["EXPERIMENTAL_MGF_FILE"])
    msp_file = normalize_path(cfg["MSP_LIBRARY_FILE"])

    print("=" * 80)
    print("Direct annotation of prescription MGF against the integrated single-herb MSP library")
    print("=" * 80)
    print(f"Height table: {height_file}")
    print(f"Experimental MGF: {mgf_file}  {'(exists)' if mgf_file.exists() else '(not found; will use Height MS/MS spectrum column if available)'}")
    print(f"MSP library: {msp_file}")
    print(f"Ion mode manual setting: {cfg['ION_MODE']}")

    height_df, height_info = read_msdial_height_table(height_file)
    print(f"Height table loaded: {height_info['feature_count']} features")
    print(f"Manually specified prescription/sample columns: {height_info['sample_columns']}")
    print(f"Manually specified blank columns: {height_info['blank_columns']}")

    spectra_by_id, mgf_info = parse_mgf_file(mgf_file)
    if mgf_info.get("mgf_loaded"):
        print(f"MGF loaded: {mgf_info['mgf_spectrum_count']} spectra; ID indexed={mgf_info['mgf_spectrum_with_feature_id_count']}")
    else:
        print("MGF file was not loaded; the script will attempt to use the MS/MS spectrum column in the Height table.")

    msp_df, msp_info = load_msp_library(msp_file)
    print(f"MSP library loaded: raw={msp_info['msp_records_raw']}; valid={msp_info['msp_records_valid_formula_rt_msms']}")

    msp_filtered, herb_filter_info = prefilter_msp_by_formula_herbs(msp_df, cfg)
    print(f"MSP records after prescription-herb prefiltering: {herb_filter_info['msp_records_before_herb_prefilter']} -> {herb_filter_info['msp_records_after_herb_prefilter']}")

    final_df, debug_df, match_info = match_features(height_df, height_info, msp_filtered, spectra_by_id, cfg)

    report_info: Dict[str, Any] = {}
    report_info.update(height_info)
    report_info.update(mgf_info)
    report_info.update(msp_info)
    report_info.update(herb_filter_info)
    report_info.update(match_info)
    report_info["RT_TOL_MIN"] = cfg["RT_TOL_MIN"]
    report_info["MZ_TOL_PPM"] = cfg["MZ_TOL_PPM"]
    report_info["FRAGMENT_TOL_DA"] = cfg["FRAGMENT_TOL_DA"]
    report_info["MODIFIED_COSINE_THRESHOLD"] = cfg["MODIFIED_COSINE_THRESHOLD"]
    report_info["MIN_MATCHED_FRAGMENT_PEAKS"] = "disabled"
    report_info["FINAL_OUTPUT_LEVEL"] = cfg["FINAL_OUTPUT_LEVEL"]
    report_info["FILTER_FINAL_BY_PRESCRIPTION_POSITIVE"] = cfg["FILTER_FINAL_BY_PRESCRIPTION_POSITIVE"]
    report_info["ION_MODE"] = cfg["ION_MODE"]
    report_info["POSITIVE_THEORETICAL_ADDUCTS"] = ";".join(cfg.get("POSITIVE_THEORETICAL_ADDUCTS", []))
    report_info["NEGATIVE_THEORETICAL_ADDUCTS"] = ";".join(cfg.get("NEGATIVE_THEORETICAL_ADDUCTS", []))
    report_info["elapsed_seconds"] = round(time.time() - t0, 3)

    paths = write_outputs(final_df, debug_df, report_info, cfg)

    print("\nMatching parameters:")
    print(f"Manual ION_MODE setting: {cfg['ION_MODE']}")
    print(f"RT tolerance: ±{cfg['RT_TOL_MIN']} min")
    print(f"MS1 mass tolerance: ±{cfg['MZ_TOL_PPM']} ppm")
    print(f"MS/MS fragment tolerance: ±{cfg['FRAGMENT_TOL_DA']} Da")
    print(f"MS/MS modified cosine threshold: ≥{cfg['MODIFIED_COSINE_THRESHOLD']} (reported as a score/flag and not used as the default final-output filter)")
    print("Hard minimum matched-fragment requirement: disabled; the matched-fragment count is reported for manual inspection")
    print(f"FINAL_OUTPUT_LEVEL: {cfg['FINAL_OUTPUT_LEVEL']}")
    print(f"Require a nonempty final_prescription: {cfg['FILTER_FINAL_BY_PRESCRIPTION_POSITIVE']}")

    print("\nMatching statistics:")
    print(f"features_total: {match_info['features_total']}")
    print(f"features_with_exp_msms: {match_info['features_with_exp_msms']}")
    print(f"RT-matched: {match_info['rt_pass_features']} features; {match_info['rt_candidate_pairs']} candidate pairs")
    print(f"MS1-matched: {match_info['ms1_pass_features']} features; {match_info['ms1_candidate_pairs']} candidate pairs")
    print(f"MS/MS scores reaching the threshold: {match_info['msms_pass_features']} features; {match_info['msms_pass_pairs']} candidate pairs")
    print(f"Final output: {match_info['final_output_features']} features; {match_info['final_output_rows']} rows")

    print("\nOutput files:")
    print(f"Current working directory: {Path.cwd().resolve()}")
    print(f"Absolute output directory: {normalize_path(cfg['OUT_DIR']).resolve()}")
    for k, p in paths.items():
        try:
            print(f"{k}: {Path(p).resolve()}")
        except Exception:
            print(f"{k}: {p}")
    print("\nDone.")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("\nExecution error:", str(e), file=sys.stderr)
        raise
