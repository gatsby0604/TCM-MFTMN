#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
DIF/NLF Filtering and Preparation of Targeted Molecular-Networking Inputs

This script links the mass defect filtering (MDF) results to diagnostic ion
filtering (DIF), neutral loss filtering (NLF), and downstream targeted
molecular networking.

Workflow
--------
Step 1. Read MDF_filtered_features.csv and extract Alignment ID values.

Step 2. Use the Alignment ID values to filter the complete MS/MS spectra
        exported from MS-DIAL:
        Input:  MDF_filtered_features.csv and MSDIAL_raw_MS2_spectra.mgf
        Output: MDF_filtered_MS2_spectra.mgf

Step 3. Apply DIF/NLF filtering to MDF_filtered_MS2_spectra.mgf.
        A spectrum is retained when it matches at least one diagnostic ion
        OR at least one neutral loss.
        Outputs:
        - DIF_NLF_filtered_scans.csv
        - DIF_NLF_filter_report.csv

Step 4. Filter MDF_filtered_features.csv according to the DIF/NLF results.
        DIF_NLF_filtered_features.csv retains only the original columns
        located before the internally generated m/z column. The m/z column
        and all subsequent MDF, blank-filtering, and DIF/NLF processing
        columns are excluded.

Step 5. Use the retained Alignment ID values to filter
        MDF_filtered_MS2_spectra.mgf and generate:
        - targeted_network_input.mgf

Input files
-----------
1. MDF_filtered_features.csv
   MDF-filtered feature table containing an Alignment ID column.

2. MSDIAL_raw_MS2_spectra.mgf
   Complete MS/MS spectra exported from MS-DIAL.

Intermediate outputs
--------------------
1. MDF_filtered_MS2_spectra.mgf
   MS/MS spectra retained after MDF filtering.

2. DIF_NLF_filtered_scans.csv
   Spectrum identifiers retained by DIF or NLF. This file is provided for
   traceability and is not used as the feature table for molecular networking.

3. DIF_NLF_filter_report.csv
   Detailed diagnostic-ion and neutral-loss matches for each spectrum.

Key output
----------
DIF_NLF_filtered_features.csv
    Feature table retained after DIF/NLF filtering. Its structure remains
    close to the original MS-DIAL feature table.

Final output
------------
targeted_network_input.mgf
    MGF file used for targeted molecular-network construction.

Recommended inputs for the subsequent networking module
--------------------------------------------------------
1. targeted_network_input.mgf
2. DIF_NLF_filtered_features.csv
"""

import os
import csv
from dataclasses import dataclass
from typing import List, Tuple, Dict, Any, Optional, Set

import pandas as pd


__version__ = "1.0.0"


# ============================================================
# 0. File-path settings
# ============================================================

# Use the script directory as the default working directory so that the
# repository can be cloned and executed without editing local absolute paths.
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Complete feature table retained after MDF
MDF_FILTERED_FEATURES_FILE = os.path.join(
    BASE_DIR,
    "MDF_filtered_features.csv"
)

# Complete MS/MS spectra exported from MS-DIAL
MSDIAL_RAW_MS2_SPECTRA_FILE = os.path.join(
    BASE_DIR,
    "MSDIAL_raw_MS2_spectra.mgf"
)

# MGF file initially filtered using MDF_filtered_features.csv
MDF_FILTERED_MS2_SPECTRA_FILE = os.path.join(
    BASE_DIR,
    "MDF_filtered_MS2_spectra.mgf"
)

# Spectrum identifiers retained after DIF/NLF filtering
DIF_NLF_FILTERED_SCANS_FILE = os.path.join(
    BASE_DIR,
    "DIF_NLF_filtered_scans.csv"
)

# Detailed DIF/NLF filtering report
DIF_NLF_FILTER_REPORT_FILE = os.path.join(
    BASE_DIR,
    "DIF_NLF_filter_report.csv"
)

# Feature table retained after DIF/NLF filtering for molecular networking
# Retain only the original columns located before the internally generated m/z column
DIF_NLF_FILTERED_FEATURES_FILE = os.path.join(
    BASE_DIR,
    "DIF_NLF_filtered_features.csv"
)

# Final MGF file for targeted molecular networking
TARGETED_NETWORK_INPUT_MGF_FILE = os.path.join(
    BASE_DIR,
    "targeted_network_input.mgf"
)


# ============================================================
# 1. DIF/NLF parameter settings
# ============================================================

# Mass tolerance for diagnostic-ion matching, in Da
DIAGNOSTIC_TOLERANCE = 0.02

# Mass tolerance for neutral-loss matching, in Da
NEUTRAL_LOSS_TOLERANCE = 0.04

# Retain fragment peaks at or above 10% of the base-peak intensity
ABUNDANCE_THRESHOLD_PCT = 10.0


# Diagnostic-ion list
DIAGNOSTIC_IONS = {
    'C27H45O4': 433.3318,
    'C27H43O4': 431.3161,
    'C27H43O3': 415.3212,
    'C27H45O3': 417.3369,
    'C27H41O3': 413.3056,
    'C19H27O2': 287.2011,
    'C19H29O2': 289.2168,
    'C19H27O': 271.2062,
    'C19H25': 253.1956,
    'C19H25O': 269.1905
}


# Neutral-loss list
NEUTRAL_LOSSES = {
    "Glc": 162.0528,
    "Rha": 146.0579,
    "GluA": 176.0321,
    "Xyl": 132.0423
}


# ============================================================
# 2. Data structure
# ============================================================

@dataclass
class Spectrum:
    scans: int
    pepmass: float
    mslevel: int
    charge: str
    rtinminutes: float
    ion: str
    peaks: List[Tuple[float, float]]


# ============================================================
# 3. Utility functions
# ============================================================

def ensure_output_dir(file_path: str) -> None:
    """Create the output directory when it does not already exist."""
    folder = os.path.dirname(file_path)
    if folder:
        os.makedirs(folder, exist_ok=True)


def read_csv_safely(file_path: str) -> pd.DataFrame:
    """Read a CSV file using UTF-8-SIG, with GBK as a fallback encoding."""
    try:
        df = pd.read_csv(file_path, encoding="utf-8-sig", low_memory=False)
    except UnicodeDecodeError:
        df = pd.read_csv(file_path, encoding="gbk", low_memory=False)

    df.columns = [str(col).strip() for col in df.columns]
    return df


def parse_title_fields(title: str) -> Dict[str, str]:
    """
    Parse metadata fields from the TITLE line of an MS-DIAL 5.0 MGF file.

    Example
    -------
    TITLE=Unknown|ID=1|MZ=70.0654|RT=0.8||PEAKID=1|ISOTOPE=M+0
    """
    result = {}

    if not title:
        return result

    parts = title.split("|")

    for part in parts:
        part = part.strip()

        if not part or "=" not in part:
            continue

        key, value = part.split("=", 1)
        result[key.strip().upper()] = value.strip()

    return result


def safe_float(value: Any, default: float = 0.0) -> float:
    """Convert a value to float and return the default value on failure."""
    try:
        return float(str(value).split()[0])
    except Exception:
        return default


def safe_int(value: Any, default: int = 0) -> int:
    """Convert a value to int and return the default value on failure."""
    try:
        return int(float(str(value).strip()))
    except Exception:
        return default


def get_alignment_id_column(df: pd.DataFrame) -> str:
    """
    Identify the Alignment ID column in a feature table.

    The column named ``Alignment ID`` is preferred. When it is absent,
    the first column is used as a fallback.
    """
    if "Alignment ID" in df.columns:
        return "Alignment ID"

    return df.columns[0]


def trim_columns_before_mz(df: pd.DataFrame) -> pd.DataFrame:
    """
    Retain only the columns located before the internally generated m/z column.

    Example
    -------
    Input columns:
    Alignment ID ... MS/MS spectrum houpo KB m/z blank_mean ...

    Retained columns:
    Alignment ID ... MS/MS spectrum houpo KB

    The m/z column itself is not retained.
    """

    if "m/z" not in df.columns:
        print("Warning: the internally generated 'm/z' column was not found; all existing columns will be retained.")
        return df.copy()

    mz_col_index = df.columns.get_loc("m/z")

    if mz_col_index == 0:
        print("Warning: 'm/z' is the first column; all existing columns will be retained to avoid an empty table.")
        return df.copy()

    trimmed_df = df.iloc[:, :mz_col_index].copy()

    return trimmed_df


# ============================================================
# 4. Read Alignment ID values from MDF_filtered_features.csv
# ============================================================

def read_alignment_ids(mdf_filtered_features_file: str) -> Set[int]:
    """
    Read the MDF-filtered feature table and extract Alignment ID values.

    The column named ``Alignment ID`` is preferred. When it is absent,
    the first column is used as a fallback.
    """

    df = read_csv_safely(mdf_filtered_features_file)
    id_col = get_alignment_id_column(df)

    ids = (
        pd.to_numeric(df[id_col], errors="coerce")
        .dropna()
        .astype(int)
        .tolist()
    )

    id_set = set(ids)

    print("=" * 70)
    print("Step 1: Read the MDF-filtered feature table")
    print("=" * 70)
    print(f"Input file: {mdf_filtered_features_file}")
    print(f"ID column: {id_col}")
    print(f"Number of Alignment ID values: {len(id_set)}")
    print()

    return id_set


# ============================================================
# 5. Extract spectrum identifiers from MGF metadata
# ============================================================

def get_mgf_id_from_params(params: Dict[str, str], fallback_id: int = 0) -> Optional[int]:
    """
    Extract a spectrum identifier from MGF metadata.

    Supported formats
    -----------------
    1. MS-DIAL 4.0:
       SCANS=590

    2. MS-DIAL 5.0:
       TITLE=Unknown|ID=1|MZ=70.0654|RT=0.8||PEAKID=1|ISOTOPE=M+0

    Priority
    --------
    SCANS > TITLE ID > TITLE PEAKID > fallback_id
    """

    # MS-DIAL 4.0
    if "SCANS" in params:
        return safe_int(params["SCANS"], default=fallback_id)

    # MS-DIAL 5.0
    title = params.get("TITLE", "")
    title_fields = parse_title_fields(title)

    if "ID" in title_fields:
        return safe_int(title_fields["ID"], default=fallback_id)

    if "PEAKID" in title_fields:
        return safe_int(title_fields["PEAKID"], default=fallback_id)

    if fallback_id > 0:
        return fallback_id

    return None


def get_pepmass_from_params(params: Dict[str, str]) -> float:
    """
    Extract the precursor-ion m/z value from MGF metadata.

    PEPMASS is preferred. When PEPMASS is absent, the MZ field in TITLE
    is used as a fallback.
    """

    if "PEPMASS" in params:
        return safe_float(params["PEPMASS"], default=0.0)

    title_fields = parse_title_fields(params.get("TITLE", ""))
    if "MZ" in title_fields:
        return safe_float(title_fields["MZ"], default=0.0)

    return 0.0


def get_rt_from_params(params: Dict[str, str]) -> float:
    """
    Extract retention time in minutes from MGF metadata.

    RTINMINUTES is preferred. When it is absent, the RT field in TITLE
    is used as a fallback.
    """

    if "RTINMINUTES" in params:
        return safe_float(params["RTINMINUTES"], default=0.0)

    title_fields = parse_title_fields(params.get("TITLE", ""))
    if "RT" in title_fields:
        return safe_float(title_fields["RT"], default=0.0)

    return 0.0


def extract_mgf_id_from_block(block_lines: List[str]) -> Optional[int]:
    """
    Extract the spectrum identifier from one MGF ion block.

    The identifier is used to retain selected spectra during MGF filtering.
    """

    params: Dict[str, str] = {}

    for line in block_lines:
        line = line.strip()

        if "=" in line:
            key, value = line.split("=", 1)
            params[key.strip().upper()] = value.strip()

    return get_mgf_id_from_params(params, fallback_id=0)


# ============================================================
# 6. Filter an MGF file using spectrum identifiers
# ============================================================

def filter_mgf_by_ids(
    input_mgf_file: str,
    output_mgf_file: str,
    keep_ids: Set[int],
    step_name: str
) -> None:
    """
    Filter an MGF file according to a set of spectrum identifiers.

    Parameters
    ----------
    input_mgf_file : str
        Path to the input MGF file.
    output_mgf_file : str
        Path to the filtered output MGF file.
    keep_ids : set of int
        Spectrum identifiers to retain.
    step_name : str
        Description printed for the current processing step.
    """

    ensure_output_dir(output_mgf_file)

    total_spectra = 0
    kept_spectra = 0
    missing_id_spectra = 0

    current_block: List[str] = []
    inside_block = False

    with open(input_mgf_file, "r", encoding="utf-8", errors="ignore") as infile, \
            open(output_mgf_file, "w", encoding="utf-8", newline="") as outfile:

        for line in infile:
            line_strip = line.strip()

            if line_strip == "BEGIN IONS":
                inside_block = True
                current_block = [line]

            elif line_strip == "END IONS" and inside_block:
                current_block.append(line)
                total_spectra += 1

                mgf_id = extract_mgf_id_from_block(current_block)

                if mgf_id is None:
                    missing_id_spectra += 1

                elif mgf_id in keep_ids:
                    outfile.writelines(current_block)
                    outfile.write("\n")
                    kept_spectra += 1

                current_block = []
                inside_block = False

            else:
                if inside_block:
                    current_block.append(line)

    print("=" * 70)
    print(step_name)
    print("=" * 70)
    print(f"Input MGF: {input_mgf_file}")
    print(f"Output MGF: {output_mgf_file}")
    print(f"Number of input spectra: {total_spectra}")
    print(f"Number of retained spectra: {kept_spectra}")
    print(f"Number of spectra without a recognized identifier: {missing_id_spectra}")

    if kept_spectra == 0:
        print("Warning: no spectra were retained. Verify that Alignment ID values in the CSV table correspond to SCANS or TITLE ID values in the MGF file.")

    print()


# ============================================================
# 7. Parse the MGF file
# ============================================================

def parse_mgf(file_path: str) -> List[Spectrum]:
    """
    Parse MS/MS spectra from an MGF file.

    Supported formats
    -----------------
    1. MS-DIAL 4.0:
       SCANS=590
       PEPMASS=759.4117
       MSLEVEL=2
       CHARGE=1+
       RTINMINUTES=13.2154
       ION=[M-H2O-H]-

    2. MS-DIAL 5.0:
       TITLE=Unknown|ID=1|MZ=70.0654|RT=0.8||PEAKID=1|ISOTOPE=M+0
       PEPMASS=70.0653991699219
       ION=[M+H]+
       CHARGE=1+
       RTINMINUTES=0.799683333333333
       Num Peaks: 47
    """

    spectra: List[Spectrum] = []

    with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    current_params: Dict[str, str] = {}
    current_peaks: List[Tuple[float, float]] = []

    for line in lines:
        line = line.strip()

        if not line:
            continue

        if line == "BEGIN IONS":
            current_params = {}
            current_peaks = []

        elif line == "END IONS":
            scan_id = get_mgf_id_from_params(
                current_params,
                fallback_id=len(spectra) + 1
            )

            spectrum = Spectrum(
                scans=scan_id if scan_id is not None else len(spectra) + 1,
                pepmass=get_pepmass_from_params(current_params),
                mslevel=safe_int(current_params.get("MSLEVEL", "2"), default=2),
                charge=current_params.get("CHARGE", ""),
                rtinminutes=get_rt_from_params(current_params),
                ion=current_params.get("ION", ""),
                peaks=current_peaks,
            )

            spectra.append(spectrum)

        else:
            if "=" in line:
                key, value = line.split("=", 1)
                current_params[key.strip().upper()] = value.strip()
            else:
                # Support the MS-DIAL 5.0 metadata line: Num Peaks: 47
                # This metadata line is not a fragment peak and is skipped
                parts = line.split()

                if len(parts) == 2:
                    try:
                        mz, intensity = map(float, parts)
                        current_peaks.append((mz, intensity))
                    except ValueError:
                        continue

    return spectra


# ============================================================
# 8. Diagnostic-ion and neutral-loss analysis
# ============================================================

def analyze_spectrum(
    spectrum: Spectrum,
    diagnostic_tolerance: float = DIAGNOSTIC_TOLERANCE,
    neutral_loss_tolerance: float = NEUTRAL_LOSS_TOLERANCE,
    abundance_threshold_pct: float = ABUNDANCE_THRESHOLD_PCT,
) -> Dict[str, Any]:
    """
    Evaluate one MS/MS spectrum using diagnostic ions and neutral losses.

    Filtering criteria
    ------------------
    1. Retain fragment peaks with relative abundance greater than or equal
       to the specified percentage of the base-peak intensity.
    2. Determine whether at least one diagnostic ion is matched.
    3. Determine whether at least one neutral loss is matched.
    4. Retain the spectrum when criterion 2 OR criterion 3 is satisfied.
    """

    # 1. Remove fragment peaks below 10% of the base-peak intensity
    base_intensity = max((i for _, i in spectrum.peaks), default=1.0)
    threshold = base_intensity * (abundance_threshold_pct / 100.0)

    peaks_filtered = [
        (mz, intensity)
        for mz, intensity in spectrum.peaks
        if intensity >= threshold
    ]

    # 2. Match diagnostic ions
    found_diag: Dict[str, Tuple[float, float]] = {}

    for label, theoretical_mz in DIAGNOSTIC_IONS.items():
        for mz, intensity in peaks_filtered:
            if abs(mz - theoretical_mz) <= diagnostic_tolerance:
                found_diag[label] = (mz, intensity)
                break

    # 3. Match neutral losses
    found_nl: Dict[str, List[Tuple[Tuple[float, float], Tuple[float, float]]]] = {
        key: [] for key in NEUTRAL_LOSSES
    }

    # Include the precursor ion when calculating precursor-to-fragment neutral losses
    ext_peaks = [(spectrum.pepmass, 0.0)] + peaks_filtered

    for i in range(len(ext_peaks)):
        for j in range(i + 1, len(ext_peaks)):
            hi, lo = sorted(
                [ext_peaks[i], ext_peaks[j]],
                key=lambda x: x[0],
                reverse=True
            )

            diff = hi[0] - lo[0]

            for loss_name, target_loss in NEUTRAL_LOSSES.items():
                if abs(diff - target_loss) <= neutral_loss_tolerance:
                    found_nl[loss_name].append((hi, lo))

    has_diag = bool(found_diag)
    has_nl = any(len(v) > 0 for v in found_nl.values())

    # Apply OR logic:
    # Retain the spectrum when at least one diagnostic ion or one neutral loss is matched
    filter_passed = has_diag or has_nl

    return {
        "diagnostic_ions": found_diag,
        "neutral_losses": found_nl,
        "has_diagnostic_ion": has_diag,
        "has_neutral_loss": has_nl,
        "filter_passed": filter_passed,
        "base_intensity": base_intensity,
        "abundance_threshold": threshold,
        "peaks_total": len(spectrum.peaks),
        "peaks_after_abundance_filter": len(peaks_filtered),
    }


# ============================================================
# 9. Result formatting
# ============================================================

def format_diagnostic_hits(found_diag: Dict[str, Tuple[float, float]]) -> str:
    """Format diagnostic-ion matches as a semicolon-delimited string."""
    if not found_diag:
        return ""

    items = []

    for label, (mz, intensity) in found_diag.items():
        items.append(f"{label}@{mz:.4f}({intensity:.0f})")

    return "; ".join(items)


def format_neutral_loss_hits(
    found_nl: Dict[str, List[Tuple[Tuple[float, float], Tuple[float, float]]]]
) -> str:
    """Format neutral-loss matches as a semicolon-delimited string."""
    items = []

    for loss_name, pairs in found_nl.items():
        for hi, lo in pairs:
            items.append(f"{loss_name}:{hi[0]:.4f}->{lo[0]:.4f}")

    return "; ".join(items)


# ============================================================
# 10. DIF/NLF filtering
# ============================================================

def run_dif_nlf_filter(
    input_mgf_file: str,
    output_scans_file: str,
    output_report_file: str
) -> Tuple[Set[int], pd.DataFrame]:
    """
    Apply DIF/NLF filtering to the MDF-filtered MGF file.

    Input
    -----
    MDF_filtered_MS2_spectra.mgf

    Outputs
    -------
    1. DIF_NLF_filtered_scans.csv
       Spectrum identifiers retained by the DIF/NLF criteria.

    2. DIF_NLF_filter_report.csv
       Detailed diagnostic-ion and neutral-loss matches for each spectrum.

    Returns
    -------
    tuple
        A set of retained spectrum identifiers and the complete report table.
    """

    spectra = parse_mgf(input_mgf_file)

    print("=" * 70)
    print("Step 3: Apply diagnostic-ion and neutral-loss filtering")
    print("=" * 70)
    print(f"Input MGF: {input_mgf_file}")
    print(f"Number of parsed spectra: {len(spectra)}")
    print("Filtering logic: OR; retain spectra matching at least one diagnostic ion or at least one neutral loss.")
    print()

    if not spectra:
        print("No spectra were parsed from the input MGF file.")
        empty_report_df = pd.DataFrame()
        return set(), empty_report_df

    passed_scan_ids: List[int] = []
    report_rows = []

    for sp in spectra:
        res = analyze_spectrum(sp)

        print(f"Spectrum SCANS/ID: {sp.scans}")

        if res["filter_passed"]:
            print("  PASS: at least one diagnostic ion or one neutral loss was matched.")
            passed_scan_ids.append(sp.scans)
        else:
            print("  FAIL: no diagnostic ion or neutral loss was matched.")

        # Print diagnostic-ion matches
        print("  Diagnostic ions:")
        if res["diagnostic_ions"]:
            for label, (mz, intensity) in res["diagnostic_ions"].items():
                print(f"    {label}: m/z={mz:.4f}, intensity={intensity}")
        else:
            print("    Not detected")

        # Print neutral-loss matches
        print("  Neutral losses:")
        any_nl = False

        for loss_name, pairs in res["neutral_losses"].items():
            if pairs:
                any_nl = True
                for hi, lo in pairs:
                    print(f"    {loss_name}: {hi[0]:.4f} → {lo[0]:.4f}")

        if not any_nl:
            print("    Not detected")

        print("-" * 40)

        report_rows.append({
            "Spectrum SCANS": sp.scans,
            "PEPMASS": sp.pepmass,
            "RTINMINUTES": sp.rtinminutes,
            "ION": sp.ion,
            "MSLEVEL": sp.mslevel,
            "peaks_total": res["peaks_total"],
            "peaks_after_10pct_filter": res["peaks_after_abundance_filter"],
            "base_intensity": res["base_intensity"],
            "abundance_threshold": res["abundance_threshold"],
            "has_diagnostic_ion": res["has_diagnostic_ion"],
            "has_neutral_loss": res["has_neutral_loss"],
            "filter_logic": "DIF OR NLF",
            "filter_passed": res["filter_passed"],
            "diagnostic_hits": format_diagnostic_hits(res["diagnostic_ions"]),
            "neutral_loss_hits": format_neutral_loss_hits(res["neutral_losses"]),
        })

    passed_scan_set = set(passed_scan_ids)

    # Export DIF_NLF_filtered_scans.csv
    # This file contains only retained spectrum identifiers for traceability
    ensure_output_dir(output_scans_file)

    with open(output_scans_file, "w", newline="", encoding="utf-8-sig") as fw:
        writer = csv.writer(fw)
        writer.writerow(["Spectrum SCANS"])

        for scan_id in passed_scan_ids:
            writer.writerow([scan_id])

    # Export DIF_NLF_filter_report.csv
    # Store detailed DIF/NLF match information in the report
    ensure_output_dir(output_report_file)
    report_df = pd.DataFrame(report_rows)

    report_df.to_csv(
        output_report_file,
        index=False,
        encoding="utf-8-sig"
    )

    print("=" * 70)
    print("DIF/NLF filtering completed")
    print("=" * 70)
    print(f"Number of retained spectra: {len(passed_scan_set)}")
    print(f"Retained spectrum-ID file: {output_scans_file}")
    print(f"Detailed filtering report: {output_report_file}")
    print()

    return passed_scan_set, report_df


# ============================================================
# 11. Filter the complete feature table using DIF/NLF results
# ============================================================

def export_dif_nlf_filtered_features(
    mdf_filtered_features_file: str,
    report_df: pd.DataFrame,
    output_features_file: str
) -> Set[int]:
    """
    Filter MDF_filtered_features.csv according to the DIF/NLF results.

    Output requirements
    -------------------
    1. Retain only features that pass the DIF OR NLF criterion.
    2. Retain only the original columns located before the internally
       generated m/z column.
    3. Exclude m/z and subsequent processing columns, including:
       blank_mean, sample_mean, sample_blank_ratio, blank_filter_passed,
       Da, mDa, MDF_distance, MDF_filter_passed, and DIF/NLF intermediates.

    This produces a feature table that remains close to the original
    MS-DIAL export and is suitable for downstream molecular networking.

    Returns
    -------
    set of int
        Alignment ID values retained after DIF/NLF filtering.
    """

    print("=" * 70)
    print("Step 4: Filter the feature table using the DIF/NLF results")
    print("=" * 70)

    feature_df = read_csv_safely(mdf_filtered_features_file)
    id_col = get_alignment_id_column(feature_df)

    original_feature_count = len(feature_df)
    original_column_count = len(feature_df.columns)

    if report_df.empty:
        print("The DIF/NLF report is empty; the feature table cannot be filtered.")

        empty_df = feature_df.iloc[0:0].copy()
        empty_df = trim_columns_before_mz(empty_df)

        ensure_output_dir(output_features_file)
        empty_df.to_csv(output_features_file, index=False, encoding="utf-8-sig")

        return set()

    if "filter_passed" not in report_df.columns:
        raise ValueError("The report table does not contain the required 'filter_passed' column.")

    if "Spectrum SCANS" not in report_df.columns:
        raise ValueError("The report table does not contain the required 'Spectrum SCANS' column.")

    # Retain only spectra that pass the DIF OR NLF criterion
    passed_report_df = report_df[report_df["filter_passed"] == True].copy()

    if passed_report_df.empty:
        print("No spectra passed the DIF/NLF criteria.")

        empty_df = feature_df.iloc[0:0].copy()
        empty_df = trim_columns_before_mz(empty_df)

        ensure_output_dir(output_features_file)
        empty_df.to_csv(output_features_file, index=False, encoding="utf-8-sig")

        return set()

    # Create a temporary identifier for matching
    # Use Alignment ID in the feature table
    # Use Spectrum SCANS in the report table
    feature_df["_DIF_NLF_SCAN_ID"] = (
        pd.to_numeric(feature_df[id_col], errors="coerce")
        .astype("Int64")
    )

    passed_report_df["_DIF_NLF_SCAN_ID"] = (
        pd.to_numeric(passed_report_df["Spectrum SCANS"], errors="coerce")
        .astype("Int64")
    )

    # Remove duplicate spectrum identifiers before merging
    passed_report_ids_df = passed_report_df[["_DIF_NLF_SCAN_ID"]].drop_duplicates(
        subset=["_DIF_NLF_SCAN_ID"],
        keep="first"
    )

    # Match Alignment ID to Spectrum SCANS and filter the feature table
    filtered_feature_df = feature_df.merge(
        passed_report_ids_df,
        on="_DIF_NLF_SCAN_ID",
        how="inner"
    )

    # Remove the temporary matching column
    filtered_feature_df = filtered_feature_df.drop(
        columns=["_DIF_NLF_SCAN_ID"]
    )

    # Record the number of columns before trimming
    filtered_column_count_before_trim = len(filtered_feature_df.columns)

    # Retain only columns located before the internally generated m/z column
    filtered_feature_df = trim_columns_before_mz(filtered_feature_df)

    # Export the molecular-networking feature table
    ensure_output_dir(output_features_file)

    filtered_feature_df.to_csv(
        output_features_file,
        index=False,
        encoding="utf-8-sig"
    )

    # Extract the final Alignment ID values for subsequent MGF filtering
    if id_col not in filtered_feature_df.columns:
        raise ValueError(
            f"The trimmed output table does not contain the required column: {id_col}. "
            f"Verify that the internally generated m/z column is located after Alignment ID."
        )

    final_ids = (
        pd.to_numeric(filtered_feature_df[id_col], errors="coerce")
        .dropna()
        .astype(int)
        .tolist()
    )

    final_id_set = set(final_ids)

    print(f"Input feature table: {mdf_filtered_features_file}")
    print(f"Output networking feature table: {output_features_file}")
    print(f"Number of MDF-filtered features: {original_feature_count}")
    print(f"Number of columns in the MDF-filtered table: {original_column_count}")
    print(f"Number of spectra passing DIF/NLF filtering: {len(passed_report_ids_df)}")
    print(f"Number of retained features: {len(filtered_feature_df)}")
    print(f"Number of columns before trimming: {filtered_column_count_before_trim}")
    print(f"Number of columns after trimming: {len(filtered_feature_df.columns)}")
    print(f"Number of retained Alignment ID values: {len(final_id_set)}")
    print("The output table retains only the original columns located before the internally generated m/z column.")
    print()

    return final_id_set


# ============================================================
# 12. Main workflow
# ============================================================

def main() -> None:
    """
    Execute the complete MDF-to-DIF/NLF preparation workflow.

    1. Read Alignment ID values from MDF_filtered_features.csv.
    2. Filter MSDIAL_raw_MS2_spectra.mgf to produce
       MDF_filtered_MS2_spectra.mgf.
    3. Apply the DIF OR NLF criterion and export the retained spectrum IDs
       and the detailed match report.
    4. Filter the feature table and retain only the original columns located
       before the internally generated m/z column.
    5. Generate targeted_network_input.mgf for downstream molecular
       networking.
    """

    # Verify the required input files
    if not os.path.exists(MDF_FILTERED_FEATURES_FILE):
        print(f"MDF-filtered feature table not found: {MDF_FILTERED_FEATURES_FILE}")
        return

    if not os.path.exists(MSDIAL_RAW_MS2_SPECTRA_FILE):
        print(f"Original MS-DIAL MS/MS MGF file not found: {MSDIAL_RAW_MS2_SPECTRA_FILE}")
        return

    # Step 1. Read Alignment ID values from MDF_filtered_features.csv
    alignment_ids = read_alignment_ids(MDF_FILTERED_FEATURES_FILE)

    if not alignment_ids:
        print("No valid Alignment ID values were found in MDF_filtered_features.csv. The workflow has been terminated.")
        return

    # Step 2. Filter the original MGF using the MDF-retained Alignment ID values
    filter_mgf_by_ids(
        input_mgf_file=MSDIAL_RAW_MS2_SPECTRA_FILE,
        output_mgf_file=MDF_FILTERED_MS2_SPECTRA_FILE,
        keep_ids=alignment_ids,
        step_name="Step 2: Filter the original MGF using the MDF-retained Alignment ID values"
    )

    if not os.path.exists(MDF_FILTERED_MS2_SPECTRA_FILE):
        print(f"MDF-filtered MGF file was not generated: {MDF_FILTERED_MS2_SPECTRA_FILE}")
        return

    # Step 3. Apply the DIF OR NLF criterion to MDF_filtered_MS2_spectra.mgf
    passed_scan_ids, report_df = run_dif_nlf_filter(
        input_mgf_file=MDF_FILTERED_MS2_SPECTRA_FILE,
        output_scans_file=DIF_NLF_FILTERED_SCANS_FILE,
        output_report_file=DIF_NLF_FILTER_REPORT_FILE
    )

    if not passed_scan_ids:
        print("No spectra passed the DIF OR NLF criterion.")
        print("DIF_NLF_filtered_features.csv and targeted_network_input.mgf cannot be generated with valid data.")
        return

    # Step 4. Filter the feature table using the DIF/NLF results
    final_feature_ids = export_dif_nlf_filtered_features(
        mdf_filtered_features_file=MDF_FILTERED_FEATURES_FILE,
        report_df=report_df,
        output_features_file=DIF_NLF_FILTERED_FEATURES_FILE
    )

    if not final_feature_ids:
        print("No valid Alignment ID values were found in DIF_NLF_filtered_features.csv.")
        print("targeted_network_input.mgf cannot be generated with valid spectra.")
        return

    # Step 5. Generate the final targeted-networking MGF file
    filter_mgf_by_ids(
        input_mgf_file=MDF_FILTERED_MS2_SPECTRA_FILE,
        output_mgf_file=TARGETED_NETWORK_INPUT_MGF_FILE,
        keep_ids=final_feature_ids,
        step_name="Step 5: Generate targeted_network_input.mgf using the DIF/NLF-retained Alignment ID values"
    )

    print("=" * 70)
    print("Workflow completed")
    print("=" * 70)
    print(f"1. MDF-filtered MS/MS spectra: {MDF_FILTERED_MS2_SPECTRA_FILE}")
    print(f"2. Spectrum IDs retained by DIF/NLF: {DIF_NLF_FILTERED_SCANS_FILE}")
    print(f"3. Detailed DIF/NLF report: {DIF_NLF_FILTER_REPORT_FILE}")
    print(f"4. DIF/NLF-filtered networking feature table: {DIF_NLF_FILTERED_FEATURES_FILE}")
    print(f"5. MGF file for targeted molecular networking: {TARGETED_NETWORK_INPUT_MGF_FILE}")
    print()
    print("Recommended inputs for the molecular-networking module:")
    print(f"MGF file: {TARGETED_NETWORK_INPUT_MGF_FILE}")
    print(f"CSV feature table: {DIF_NLF_FILTERED_FEATURES_FILE}")
    print()
    print("Notes:")
    print("DIF_NLF_filtered_features.csv retains only the original feature-table columns located before the internally generated m/z column.")
    print("See DIF_NLF_filter_report.csv for detailed diagnostic-ion and neutral-loss matches.")
    print()


# ============================================================
# 13. Program entry point
# ============================================================

if __name__ == "__main__":
    main()