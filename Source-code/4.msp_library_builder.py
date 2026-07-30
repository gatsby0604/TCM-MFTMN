#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Build annotated MSP library from targeted_network_input.mgf
and targeted_network_annotated_nodes.csv.

Features
----
1. Read targeted_network_annotated_nodes.csv.
2. Match the Alignment ID values in the CSV file to spectrum identifiers in the MGF file.
3. For MGF files exported from MS-DIAL 5.0:
   TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0

   The CSV Alignment ID should match PEAKID in the TITLE field:
   Alignment ID == PEAKID

4. After successful matching, write the annotation information from the CSV file to the MSP header.
5. Write the corresponding MS/MS fragment peaks from the MGF file to the MSP record.
6. Alignment ID and PEAKID are used only for internal matching and are not written to the final MSP file.
7. No fallback matching based on m/z, retention time, or precursor type is performed.
8. Export the annotated MSP library and a library-construction report.

Input files
--------
1. targeted_network_input.mgf
2. targeted_network_annotated_nodes.csv

Recommended CSV columns
------------
Alignment ID
RetentionTime
Precursor_type
PrecursorMZ
Formula
Name
Evidence_level
LogP
Structural_Type
candidate_herb_source_code
candidate_herb_source_latin

Output files
--------
1. annotated_spectral_library.msp
2. msp_build_report.csv

Usage
--------
Place this script, targeted_network_input.mgf, and targeted_network_annotated_nodes.csv
in the same directory and run the script directly in PyCharm or from the command line.
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Any


# ============================================================
# 0. File path settings
# ============================================================

MGF_INPUT_FILE = Path("targeted_network_input.mgf")
CSV_INPUT_FILE = Path("targeted_network_annotated_nodes.csv")

MSP_OUTPUT_FILE = Path("annotated_spectral_library.msp")
REPORT_OUTPUT_FILE = Path("msp_build_report.csv")


# ============================================================
# 1. Output settings
# ============================================================

# Whether fragment peaks should be sorted in ascending order of m/z
SORT_PEAKS_BY_MZ = True

# Whether only the top N most intense fragment peaks should be retained
# None retains all fragment peaks in the MGF file.
# To retain only the 30 most intense peaks, set TOP_N_PEAKS = 30.
TOP_N_PEAKS = None

# Number of decimal places used for numeric output
MZ_DECIMALS = 6
INTENSITY_DECIMALS = 6


# ============================================================
# 2. Required CSV columns
# ============================================================

REQUIRED_CSV_COLUMNS = [
    "Alignment ID",
    "RetentionTime",
    "Precursor_type",
    "PrecursorMZ",
    "Formula",
    "Name",
    "Evidence_level",
    "LogP",
    "Structural_Type",
    "candidate_herb_source_code",
    "candidate_herb_source_latin",
]


# ============================================================
# 3. Utility functions
# ============================================================

def is_empty(value: Any) -> bool:
    """Return True when a value is considered empty."""
    if value is None:
        return True

    if isinstance(value, float) and math.isnan(value):
        return True

    s = str(value).strip()

    if s == "":
        return True

    if s.lower() in {"nan", "none", "null", "na"}:
        return True

    return False


def clean_text(value: Any) -> str:
    """Remove line breaks, tab characters, and redundant whitespace from text."""
    if is_empty(value):
        return ""

    s = str(value)
    s = s.replace("\r", " ")
    s = s.replace("\n", " ")
    s = s.replace("\t", " ")
    s = re.sub(r"\s+", " ", s).strip()

    return s


def normalize_id(value: Any) -> str:
    """
    Normalize an identifier to a consistent string representation.

    Examples:
    17229      -> "17229"
    17229.0    -> "17229"
    " 17229 " -> "17229"

    Non-numeric identifiers are returned as cleaned strings.
    """
    s = clean_text(value)

    if s == "":
        return ""

    try:
        f = float(s)
        if f.is_integer():
            return str(int(f))
    except Exception:
        pass

    return s


def format_number(value: Any, decimals: int = 6) -> str:
    """Format a numeric value or return a cleaned string when conversion fails."""
    if is_empty(value):
        return ""

    try:
        f = float(value)
        return f"{f:.{decimals}f}"
    except Exception:
        return clean_text(value)


def ensure_parent_dir(file_path: Path) -> None:
    """Create the parent directory of an output file when required."""
    parent = file_path.parent
    if str(parent) and str(parent) != ".":
        parent.mkdir(parents=True, exist_ok=True)


# ============================================================
# 4. Read the annotated CSV node table
# ============================================================

def read_csv_annotated_nodes(csv_file: Path) -> List[Dict[str, str]]:
    """
    Read targeted_network_annotated_nodes.csv.

    Returns:
    List[Dict]
    """
    if not csv_file.exists():
        raise FileNotFoundError(f"CSV input file not found: {csv_file}")

    encodings = ["utf-8-sig", "utf-8", "gbk"]

    last_error = None

    for enc in encodings:
        try:
            with open(csv_file, "r", encoding=enc, newline="") as f:
                reader = csv.DictReader(f)

                if reader.fieldnames is None:
                    raise ValueError("The CSV file does not contain a header row.")

                # Remove leading and trailing whitespace from column names
                fieldnames = [clean_text(x) for x in reader.fieldnames]

                rows = []

                for row in reader:
                    new_row = {}
                    for old_key, new_key in zip(reader.fieldnames, fieldnames):
                        new_row[new_key] = clean_text(row.get(old_key, ""))
                    rows.append(new_row)

                missing_cols = [c for c in REQUIRED_CSV_COLUMNS if c not in fieldnames]

                if missing_cols:
                    raise ValueError(
                        "The CSV file is missing the following required columns:\n"
                        + "\n".join(missing_cols)
                        + "\n\nColumns detected in the CSV file:\n"
                        + ", ".join(fieldnames)
                    )

                return rows

        except UnicodeDecodeError as e:
            last_error = e
            continue

    raise UnicodeDecodeError(
        "unknown",
        b"",
        0,
        1,
        f"Unable to decode the CSV file. Last error: {last_error}"
    )


# ============================================================
# 5. MGF parsing
# ============================================================

def parse_title_fields(title: str) -> Dict[str, str]:
    """
    Parse fields embedded in the TITLE line of an MS-DIAL 5.0 MGF record.

    Example:
    TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0

    Returns:
    {
        "ID": "17216915.457",
        "RT": "15.812",
        "PEAKID": "17216",
        "ISOTOPE": "M+0"
    }
    """
    result = {}

    title = clean_text(title)

    if not title:
        return result

    parts = title.split("|")

    for part in parts:
        part = part.strip()

        if not part:
            continue

        if "=" not in part:
            continue

        key, value = part.split("=", 1)
        result[key.strip().upper()] = value.strip()

    return result


def parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
    """
    Parse a fragment-peak line from an MGF record.

    Valid format:
    100.1234  12345
    """
    s = line.strip()

    if not s:
        return None

    parts = s.split()

    if len(parts) < 2:
        return None

    try:
        mz = float(parts[0])
        intensity = float(parts[1])
        return mz, intensity
    except Exception:
        return None


def extract_mgf_id(meta: Dict[str, str]) -> str:
    """
    Extract the spectrum identifier used to match a CSV Alignment ID.

    Important note
    --------
    For an MGF file exported from MS-DIAL 5.0:

    TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0

    The CSV Alignment ID should match PEAKID rather than ID in the TITLE field.
    Therefore, PEAKID in the TITLE field is assigned the highest priority.

    Matching priority
    ----------
    1. PEAKID in the TITLE field
       Recommended identifier for MS-DIAL 5.0 exports.

    2. A standalone PEAKID metadata field
       Included for compatibility with alternative export formats.

    3. SCANS
       Included for compatibility with MS-DIAL 4.x, for example:
       SCANS=17216

    4. FEATURE_ID / FEATUREID
       Included for compatibility with files exported by other software.

    5. ID in the TITLE field
       Used only as a fallback because this value may not represent the Alignment ID in MS-DIAL 5.0.

    6. A standalone ID metadata field
       Used as the final fallback.
    """

    # 1. MS-DIAL 5.x: preferentially use PEAKID from the TITLE field
    title = meta.get("TITLE", "")
    title_fields = parse_title_fields(title)

    if "PEAKID" in title_fields:
        peak_id = normalize_id(title_fields.get("PEAKID", ""))
        if peak_id:
            return peak_id

    # 2. Use a standalone PEAKID metadata field when available
    if "PEAKID" in meta:
        peak_id = normalize_id(meta.get("PEAKID", ""))
        if peak_id:
            return peak_id

    # 3. Common MS-DIAL 4.x format: SCANS=17216
    if "SCANS" in meta:
        scan_id = normalize_id(meta.get("SCANS", ""))
        if scan_id:
            return scan_id

    # 4. Support additional feature-identifier fields
    for key in ["FEATURE_ID", "FEATUREID"]:
        if key in meta:
            feature_id = normalize_id(meta.get(key, ""))
            if feature_id:
                return feature_id

    # 5. Use ID from the TITLE field only as a fallback
    # In MS-DIAL 5.0, this value may not correspond to the Alignment ID.
    if "ID" in title_fields:
        title_id = normalize_id(title_fields.get("ID", ""))
        if title_id:
            return title_id

    # 6. Use a standalone ID metadata field as the final fallback
    if "ID" in meta:
        meta_id = normalize_id(meta.get("ID", ""))
        if meta_id:
            return meta_id

    return ""


def parse_mgf_block(lines: List[str]) -> Dict[str, Any]:
    """
    Parse one BEGIN IONS ... END IONS spectrum block.

    Returns:
    {
        "id": "17216",
        "meta": {...},
        "peaks": [(mz, intensity), ...],
        "raw_lines": [...]
    }
    """
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []

    for line in lines:
        s = line.strip()

        if not s:
            continue

        if s.upper() in {"BEGIN IONS", "END IONS"}:
            continue

        # Attempt to parse the line as a fragment peak
        peak = parse_peak_line(s)

        if peak is not None:
            peaks.append(peak)
            continue

        # Metadata line
        if "=" in s:
            key, value = s.split("=", 1)
            meta[key.strip().upper()] = value.strip()
            continue

        # Ignore unrecognized lines such as "Num Peaks: 47"

    mgf_id = extract_mgf_id(meta)

    return {
        "id": mgf_id,
        "meta": meta,
        "peaks": peaks,
        "raw_lines": lines,
    }


def read_mgf_blocks(mgf_file: Path) -> List[Dict[str, Any]]:
    """
    Read an MGF file and parse it into individual spectrum blocks.
    """
    if not mgf_file.exists():
        raise FileNotFoundError(f"MGF input file not found: {mgf_file}")

    blocks = []
    current_block = []
    inside_block = False

    with open(mgf_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")

            if line.strip().upper() == "BEGIN IONS":
                inside_block = True
                current_block = [line]

            elif line.strip().upper() == "END IONS" and inside_block:
                current_block.append(line)
                block = parse_mgf_block(current_block)
                blocks.append(block)
                current_block = []
                inside_block = False

            else:
                if inside_block:
                    current_block.append(line)

    return blocks


def build_mgf_id_map(blocks: List[Dict[str, Any]]) -> Tuple[Dict[str, Dict[str, Any]], List[str]]:
    """
    Build a mapping from MGF identifiers to spectrum blocks.

    When duplicate identifiers are present, retain the first spectrum and record subsequent duplicates.
    """
    mgf_map: Dict[str, Dict[str, Any]] = {}
    duplicate_ids: List[str] = []

    for block in blocks:
        mgf_id = normalize_id(block.get("id", ""))

        if not mgf_id:
            continue

        if mgf_id in mgf_map:
            duplicate_ids.append(mgf_id)
            continue

        mgf_map[mgf_id] = block

    return mgf_map, duplicate_ids


# ============================================================
# 6. Fragment-peak processing
# ============================================================

def prepare_peaks_for_msp(peaks: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """
    Prepare fragment peaks for MSP output.

    1. If TOP_N_PEAKS is None, retain all fragment peaks.
    2. If TOP_N_PEAKS is an integer, retain the N most intense peaks.
    3. Optionally sort the retained peaks by m/z.
    """
    out_peaks = list(peaks)

    if TOP_N_PEAKS is not None:
        try:
            n = int(TOP_N_PEAKS)
            if n > 0:
                out_peaks = sorted(out_peaks, key=lambda x: x[1], reverse=True)[:n]
        except Exception:
            pass

    if SORT_PEAKS_BY_MZ:
        out_peaks = sorted(out_peaks, key=lambda x: x[0])

    return out_peaks


# ============================================================
# 7. MSP record generation
# ============================================================

def make_msp_record(csv_row: Dict[str, str], mgf_block: Dict[str, Any]) -> str:
    """
    Combine one annotated CSV row and one MGF spectrum block into an MSP record.

    Notes:
    Alignment ID is not written to the MSP record.
    PEAKID is not written to the MSP record.
    SCANS is not written to the MSP record.
    """
    name = clean_text(csv_row.get("Name", "")) or "Unknown"
    formula = clean_text(csv_row.get("Formula", ""))
    precursor_mz = clean_text(csv_row.get("PrecursorMZ", ""))
    precursor_type = clean_text(csv_row.get("Precursor_type", ""))
    retention_time = clean_text(csv_row.get("RetentionTime", ""))
    evidence_level = clean_text(csv_row.get("Evidence_level", ""))
    logp = clean_text(csv_row.get("LogP", ""))
    structural_type = clean_text(csv_row.get("Structural_Type", ""))
    herb_code = clean_text(csv_row.get("candidate_herb_source_code", ""))
    herb_latin = clean_text(csv_row.get("candidate_herb_source_latin", ""))

    peaks = prepare_peaks_for_msp(mgf_block.get("peaks", []))

    lines = [
        f"Name: {name}",
        f"Formula: {formula}",
        f"PrecursorMZ: {precursor_mz}",
        f"Precursor_type: {precursor_type}",
        f"RetentionTime: {retention_time}",
        f"Evidence_level: {evidence_level}",
        f"LogP: {logp}",
        f"Structural_Type: {structural_type}",
        f"candidate_herb_source_code: {herb_code}",
        f"candidate_herb_source_latin: {herb_latin}",
        f"Num Peaks: {len(peaks)}",
    ]

    for mz, intensity in peaks:
        mz_text = format_number(mz, MZ_DECIMALS)
        intensity_text = format_number(intensity, INTENSITY_DECIMALS)
        lines.append(f"{mz_text}\t{intensity_text}")

    # Separate consecutive MSP records with one blank line
    return "\n".join(lines) + "\n\n"


# ============================================================
# 8. Main workflow
# ============================================================

def build_msp_library() -> None:
    print("=" * 80)
    print("Annotated MSP library builder")
    print("=" * 80)
    print(f"MGF input : {MGF_INPUT_FILE}")
    print(f"CSV input : {CSV_INPUT_FILE}")
    print(f"MSP output: {MSP_OUTPUT_FILE}")
    print(f"Report    : {REPORT_OUTPUT_FILE}")
    print()

    # ------------------------------------------------------------
    # 1. Read the annotated CSV node table
    # ------------------------------------------------------------
    csv_rows = read_csv_annotated_nodes(CSV_INPUT_FILE)

    print("=" * 80)
    print("Step 1. Read the annotated CSV node table")
    print("=" * 80)
    print(f"Number of annotated CSV rows: {len(csv_rows)}")
    print()

    if len(csv_rows) == 0:
        print("The CSV file does not contain any annotation rows. The program will stop.")
        return

    # ------------------------------------------------------------
    # 2. Read the MGF spectra
    # ------------------------------------------------------------
    mgf_blocks = read_mgf_blocks(MGF_INPUT_FILE)
    mgf_map, duplicate_mgf_ids = build_mgf_id_map(mgf_blocks)

    print("=" * 80)
    print("Step 2. Read MGF spectra")
    print("=" * 80)
    print(f"Total number of MGF spectrum blocks: {len(mgf_blocks)}")
    print(f"Number of MGF spectra with recognizable identifiers: {len(mgf_map)}")
    print(f"Number of duplicated MGF identifiers: {len(duplicate_mgf_ids)}")

    if duplicate_mgf_ids:
        print("Warning: duplicate identifiers were detected in the MGF file. The first spectrum associated with each identifier will be used.")
        print("Examples of duplicated identifiers:", ", ".join(duplicate_mgf_ids[:10]))

    print()

    if len(mgf_map) == 0:
        print("No PEAKID or SCANS values were recognized in the MGF file. The program will stop.")
        return

    # ------------------------------------------------------------
    # 3. Match identifiers and generate MSP records
    # ------------------------------------------------------------
    print("=" * 80)
    print("Step 3. Match MGF spectra by Alignment ID and generate MSP records")
    print("=" * 80)
    print("Primary matching rule: CSV Alignment ID == PEAKID in the MGF TITLE field")
    print("Compatibility rule: use SCANS when PEAKID is unavailable.")
    print("No fallback matching based on m/z, retention time, or precursor type is performed.")
    print()

    msp_records: List[str] = []
    report_rows: List[Dict[str, Any]] = []

    matched_count = 0
    unmatched_count = 0
    empty_peak_count = 0

    csv_id_seen: Dict[str, int] = {}

    for row_index, row in enumerate(csv_rows, start=1):
        alignment_id = normalize_id(row.get("Alignment ID", ""))

        name = clean_text(row.get("Name", ""))
        formula = clean_text(row.get("Formula", ""))
        precursor_mz = clean_text(row.get("PrecursorMZ", ""))
        precursor_type = clean_text(row.get("Precursor_type", ""))
        retention_time = clean_text(row.get("RetentionTime", ""))

        if not alignment_id:
            unmatched_count += 1
            report_rows.append({
                "Row": row_index,
                "Alignment ID": "",
                "Name": name,
                "Formula": formula,
                "PrecursorMZ": precursor_mz,
                "Precursor_type": precursor_type,
                "RetentionTime": retention_time,
                "Status": "UNMATCHED_EMPTY_ALIGNMENT_ID",
                "MGF matched ID": "",
                "MGF peak count": "",
                "Note": "CSV Alignment ID is empty.",
            })
            continue

        csv_id_seen[alignment_id] = csv_id_seen.get(alignment_id, 0) + 1

        if alignment_id not in mgf_map:
            unmatched_count += 1
            report_rows.append({
                "Row": row_index,
                "Alignment ID": alignment_id,
                "Name": name,
                "Formula": formula,
                "PrecursorMZ": precursor_mz,
                "Precursor_type": precursor_type,
                "RetentionTime": retention_time,
                "Status": "UNMATCHED_BY_ID",
                "MGF matched ID": "",
                "MGF peak count": "",
                "Note": "Alignment ID not found in MGF TITLE PEAKID / SCANS.",
            })
            continue

        mgf_block = mgf_map[alignment_id]
        peak_count = len(mgf_block.get("peaks", []))

        if peak_count == 0:
            empty_peak_count += 1

        msp_record = make_msp_record(row, mgf_block)
        msp_records.append(msp_record)

        matched_count += 1

        note = ""
        if csv_id_seen[alignment_id] > 1:
            note = "Duplicate Alignment ID in CSV; same MGF spectrum is written again for this row."

        report_rows.append({
            "Row": row_index,
            "Alignment ID": alignment_id,
            "Name": name,
            "Formula": formula,
            "PrecursorMZ": precursor_mz,
            "Precursor_type": precursor_type,
            "RetentionTime": retention_time,
            "Status": "MATCHED",
            "MGF matched ID": mgf_block.get("id", ""),
            "MGF peak count": peak_count,
            "Note": note,
        })

    # ------------------------------------------------------------
    # 4. Write the MSP library
    # ------------------------------------------------------------
    ensure_parent_dir(MSP_OUTPUT_FILE)

    with open(MSP_OUTPUT_FILE, "w", encoding="utf-8", newline="") as fw:
        for record in msp_records:
            fw.write(record)

    # ------------------------------------------------------------
    # 5. Write the construction report
    # ------------------------------------------------------------
    ensure_parent_dir(REPORT_OUTPUT_FILE)

    report_columns = [
        "Row",
        "Alignment ID",
        "Name",
        "Formula",
        "PrecursorMZ",
        "Precursor_type",
        "RetentionTime",
        "Status",
        "MGF matched ID",
        "MGF peak count",
        "Note",
    ]

    with open(REPORT_OUTPUT_FILE, "w", encoding="utf-8-sig", newline="") as fw:
        writer = csv.DictWriter(fw, fieldnames=report_columns)
        writer.writeheader()

        for r in report_rows:
            writer.writerow(r)

    # ------------------------------------------------------------
    # 6. Print the run summary
    # ------------------------------------------------------------
    duplicate_csv_ids = [k for k, v in csv_id_seen.items() if v > 1]

    print("=" * 80)
    print("MSP library construction completed")
    print("=" * 80)
    print(f"Number of annotated CSV rows: {len(csv_rows)}")
    print(f"Total number of MGF spectrum blocks: {len(mgf_blocks)}")
    print(f"Number of MGF spectra with recognizable identifiers: {len(mgf_map)}")
    print(f"Number of MSP records written successfully: {matched_count}")
    print(f"Number of unmatched CSV rows: {unmatched_count}")
    print(f"Number of matched records without fragment peaks: {empty_peak_count}")
    print(f"Number of duplicated Alignment IDs in the CSV file: {len(duplicate_csv_ids)}")
    print()

    if duplicate_csv_ids:
        print("Examples of duplicated Alignment IDs in the CSV file:")
        print(", ".join(duplicate_csv_ids[:20]))
        print()

    if matched_count == 0:
        print("Warning: no MSP records were generated.")
        print("Please verify the following:")
        print("1. CSV Alignment ID values match PEAKID values in the MGF TITLE fields.")
        print("2. The MGF file follows the MS-DIAL 5.0 format: TITLE=...|PEAKID=xxx|...")
        print("3. The CSV and MGF files originate from the same MS-DIAL deconvolution and export result.")
        print()

    if unmatched_count > 0:
        print("Unmatched CSV rows were detected. Review entries marked UNMATCHED_BY_ID in msp_build_report.csv.")
        print()

    print("Output files:")
    print(f"1. MSP spectral library: {MSP_OUTPUT_FILE}")
    print(f"2. MSP construction report: {REPORT_OUTPUT_FILE}")
    print()


# ============================================================
# 9. Program entry point
# ============================================================

if __name__ == "__main__":
    build_msp_library()
