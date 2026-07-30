#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Targeted Molecular Networking Based on Modified Cosine Similarity

This script constructs a targeted molecular network for the TCM-MFTMN
workflow using MS/MS spectral similarity calculated with the ModifiedCosine
algorithm implemented in matchms.

Workflow
--------
1. Read MS/MS spectra from targeted_network_input.mgf.
2. Read feature metadata from DIF_NLF_filtered_features.csv.
3. Match MGF spectrum identifiers to Alignment ID values in the feature table.
4. Calculate pairwise ModifiedCosine similarities between all matched spectra.
5. Create an undirected network edge when the ModifiedCosine score is greater
   than or equal to the specified threshold.
6. Export the edge table, node table, similarity-score distribution, and
   network summary.

Input files
-----------
1. targeted_network_input.mgf
   Final MGF file generated after MDF and DIF/NLF filtering.

2. DIF_NLF_filtered_features.csv
   Feature table generated after DIF/NLF filtering. The table must contain
   the following columns:
   - Alignment ID
   - Average Rt(min)
   - Average Mz

Output files
------------
1. MFTMN_Pure_network_edges_ModCos0.70.csv
   Network edge table containing connected feature pairs and their
   ModifiedCosine scores.

2. MFTMN_Pure_network_nodes.csv
   Node table containing all input features, an in-network indicator, and
   the network degree of each feature.

3. MFTMN_Pure_network_summary.csv
   Summary of input data, network parameters, and network statistics.

4. MFTMN_Pure_ModCos_score_distribution.csv
   ModifiedCosine score distribution for all spectrum pairs whose identifiers
   were successfully matched to the feature table.

Notes
-----
- Network edges are generated solely from MS/MS spectral similarity.
- Sample-response cosine similarity, RT-based redundancy classification,
  equal-fragment-ion counting, and redundancy-level assignment are not used.
- The current edge criterion is ModifiedCosine score >= MODCOS_THRESHOLD.
"""


import os
import csv
import numpy as np
import pandas as pd

from matchms.similarity import ModifiedCosine
from matchms import Spectrum


# ============================================================
# 0. File paths
# ============================================================

# Directory containing this script. Repository-relative paths allow the script
# to run after cloning the GitHub repository without editing local drive paths.
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Final MGF file generated after MDF and DIF/NLF filtering
TARGETED_NETWORK_INPUT_MGF_FILE = os.path.join(
    BASE_DIR,
    "targeted_network_input.mgf"
)

# Feature table generated after DIF/NLF filtering
DIF_NLF_FILTERED_FEATURES_FILE = os.path.join(
    BASE_DIR,
    "DIF_NLF_filtered_features.csv"
)

# Network edge table
MFTMN_NETWORK_EDGES_FILE = os.path.join(
    BASE_DIR,
    "MFTMN_Pure_network_edges_ModCos0.70.csv"
)

# Network node table
MFTMN_NETWORK_NODES_FILE = os.path.join(
    BASE_DIR,
    "MFTMN_Pure_network_nodes.csv"
)

# Network summary
MFTMN_NETWORK_SUMMARY_FILE = os.path.join(
    BASE_DIR,
    "MFTMN_Pure_network_summary.csv"
)

# ModifiedCosine score distribution
MFTMN_MODCOS_SCORE_DISTRIBUTION_FILE = os.path.join(
    BASE_DIR,
    "MFTMN_Pure_ModCos_score_distribution.csv"
)


# ============================================================
# 1. Network parameters
# ============================================================

MODCOS_THRESHOLD = 0.70

MODCOS_TOLERANCE = 0.01

SAVE_MODCOS_SCORE_DISTRIBUTION = True

PRINT_SCORE_RESULT_PREVIEW = True

SCORE_RESULT_PREVIEW_N = 5


# ============================================================
# 2. Utility functions
# ============================================================

def ensure_output_dir(file_path: str) -> None:
    folder = os.path.dirname(file_path)
    if folder:
        os.makedirs(folder, exist_ok=True)


def read_csv_safely(file_path: str) -> pd.DataFrame:
    try:
        df = pd.read_csv(file_path, encoding="utf-8-sig", low_memory=False)
    except UnicodeDecodeError:
        df = pd.read_csv(file_path, encoding="gbk", low_memory=False)

    df.columns = [str(col).strip() for col in df.columns]
    return df


def read_mgf_file(mgf_file: str):
    try:
        with open(mgf_file, "r", encoding="utf-8") as file:
            mgf_data = file.readlines()
    except UnicodeDecodeError:
        with open(mgf_file, "r", encoding="gbk") as file:
            mgf_data = file.readlines()

    return mgf_data


def parse_title_fields(title: str) -> dict:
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


def safe_float(value, default=None):
    try:
        return float(str(value).split()[0])
    except Exception:
        return default


def safe_int(value, default=None):
    try:
        return int(float(str(value).strip()))
    except Exception:
        return default


def extract_scan_id_from_metadata(metadata: dict, fallback_id=None):
    """
    Extract the spectrum identifier from MGF metadata.

    Priority:
    SCANS > TITLE ID > TITLE PEAKID > fallback_id
    """

    for key, value in metadata.items():
        if key.upper() == "SCANS":
            scan_id = safe_int(value, default=None)
            if scan_id is not None:
                return str(scan_id)

    title_value = ""

    for key, value in metadata.items():
        if key.upper() == "TITLE":
            title_value = value
            break

    title_fields = parse_title_fields(title_value)

    if "ID" in title_fields:
        scan_id = safe_int(title_fields["ID"], default=None)
        if scan_id is not None:
            return str(scan_id)

    if "PEAKID" in title_fields:
        scan_id = safe_int(title_fields["PEAKID"], default=None)
        if scan_id is not None:
            return str(scan_id)

    if fallback_id is not None:
        return str(fallback_id)

    return None


def extract_precursor_mz_from_metadata(metadata: dict):
    """
    Extract the precursor m/z value from MGF metadata.

    Priority:
    PEPMASS > PRECURSOR_MZ > TITLE MZ
    """

    for key, value in metadata.items():
        if key.upper() == "PEPMASS":
            precursor_mz = safe_float(value, default=None)
            if precursor_mz is not None:
                return precursor_mz

    for key, value in metadata.items():
        if key.upper() in ["PRECURSOR_MZ", "PRECURSORMZ"]:
            precursor_mz = safe_float(value, default=None)
            if precursor_mz is not None:
                return precursor_mz

    title_value = ""

    for key, value in metadata.items():
        if key.upper() == "TITLE":
            title_value = value
            break

    title_fields = parse_title_fields(title_value)

    if "MZ" in title_fields:
        precursor_mz = safe_float(title_fields["MZ"], default=None)
        if precursor_mz is not None:
            return precursor_mz

    return None


def normalize_metadata_for_matchms(metadata: dict) -> dict:
    """
    Standardize precursor_mz and parent_mass metadata for matchms ModifiedCosine.
    """

    metadata_new = dict(metadata)

    precursor_mz = extract_precursor_mz_from_metadata(metadata_new)

    if precursor_mz is not None:
        metadata_new["precursor_mz"] = precursor_mz
        metadata_new["parent_mass"] = precursor_mz
        metadata_new["pepmass"] = precursor_mz
        metadata_new["PEPMASS"] = str(precursor_mz)

    return metadata_new


# ============================================================
# 3. Parse MGF spectra into matchms Spectrum objects
# ============================================================

def extract_spectra_with_ids(mgf_data):
    spectra_list = []
    scan_ids = []
    spectrum_peak_counts = []
    precursor_mz_list = []

    mz_values = []
    intensities = []
    metadata = {}
    recording = False
    spectrum_index = 0

    for line in mgf_data:
        line = line.strip()

        if not line:
            continue

        if line == "BEGIN IONS":
            mz_values = []
            intensities = []
            metadata = {}
            recording = True

        elif line == "END IONS":
            spectrum_index += 1

            current_scan = extract_scan_id_from_metadata(
                metadata=metadata,
                fallback_id=spectrum_index
            )

            metadata = normalize_metadata_for_matchms(metadata)
            precursor_mz = metadata.get("precursor_mz", None)

            if mz_values and intensities and current_scan is not None:
                peaks = sorted(
                    zip(mz_values, intensities),
                    key=lambda x: x[0]
                )

                mz_array = np.array([p[0] for p in peaks], dtype=float)
                intensity_array = np.array([p[1] for p in peaks], dtype=float)

                spectrum = Spectrum(
                    mz=mz_array,
                    intensities=intensity_array,
                    metadata=metadata
                )

                spectra_list.append(spectrum)
                scan_ids.append(str(current_scan).strip())
                spectrum_peak_counts.append(len(mz_array))
                precursor_mz_list.append(precursor_mz)

            recording = False

        elif recording:
            if "=" in line:
                key, value = line.split("=", 1)
                key = key.strip()
                value = value.strip()
                metadata[key] = value

            else:
                parts = line.split()

                if len(parts) >= 2:
                    try:
                        mz = float(parts[0])
                        intensity = float(parts[1])
                        mz_values.append(mz)
                        intensities.append(intensity)
                    except Exception:
                        continue

    return spectra_list, scan_ids, spectrum_peak_counts, precursor_mz_list


# ============================================================
# 4. Compatibility helpers for ModifiedCosine return values
# ============================================================

def _extract_structured_field(score_result, field_name: str):
    try:
        dtype = getattr(score_result, "dtype", None)

        if dtype is not None and dtype.names is not None and field_name in dtype.names:
            value = score_result[field_name]

            if isinstance(value, np.ndarray):
                if value.shape == ():
                    value = value.item()
                elif value.size == 1:
                    value = value.reshape(-1)[0]
                else:
                    value = value[0]

            if hasattr(value, "item"):
                try:
                    value = value.item()
                except Exception:
                    pass

            return value

    except Exception:
        pass

    return None


def get_modified_cosine_score(score_result):
    if isinstance(score_result, dict):
        try:
            return float(score_result.get("score", 0.0))
        except Exception:
            return 0.0

    structured_score = _extract_structured_field(score_result, "score")
    if structured_score is not None:
        try:
            return float(structured_score)
        except Exception:
            pass

    if hasattr(score_result, "score"):
        try:
            return float(score_result.score)
        except Exception:
            pass

    if isinstance(score_result, (tuple, list)):
        if len(score_result) > 0:
            try:
                return float(score_result[0])
            except Exception:
                return 0.0

    try:
        return float(score_result)
    except Exception:
        return 0.0


def get_modified_cosine_matches(score_result):
    if isinstance(score_result, dict):
        try:
            return score_result.get("matches", "")
        except Exception:
            return ""

    structured_matches = _extract_structured_field(score_result, "matches")
    if structured_matches is not None:
        try:
            return int(structured_matches)
        except Exception:
            pass

    if hasattr(score_result, "matches"):
        try:
            return int(score_result.matches)
        except Exception:
            pass

    if isinstance(score_result, (tuple, list)):
        if len(score_result) > 1:
            try:
                return int(score_result[1])
            except Exception:
                return ""

    return ""


# ============================================================
# 5. ModifiedCosine score-distribution statistics
# ============================================================

def print_modcos_score_distribution(scores):
    if not scores:
        print("No ModifiedCosine scores were available for statistical analysis.")
        return

    score_array = np.array(scores, dtype=float)

    print()
    print("=" * 70)
    print("ModifiedCosine score distribution")
    print("=" * 70)
    print(f"Minimum: {score_array.min():.4f}")
    print(f"Maximum: {score_array.max():.4f}")
    print(f"Mean: {score_array.mean():.4f}")
    print(f"Median: {np.median(score_array):.4f}")
    print(f"Spectrum pairs with score >= 0.1: {(score_array >= 0.1).sum()}")
    print(f"Spectrum pairs with score >= 0.2: {(score_array >= 0.2).sum()}")
    print(f"Spectrum pairs with score >= 0.3: {(score_array >= 0.3).sum()}")
    print(f"Spectrum pairs with score >= 0.5: {(score_array >= 0.5).sum()}")
    print(f"Spectrum pairs with score >= 0.7: {(score_array >= 0.7).sum()}")
    print()


# ============================================================
# 6. Main workflow
# ============================================================

def main():
    # ------------------------------------------------------------
    # Validate input files
    # ------------------------------------------------------------
    if not os.path.exists(TARGETED_NETWORK_INPUT_MGF_FILE):
        print(f"MGF input file not found: {TARGETED_NETWORK_INPUT_MGF_FILE}")
        return

    if not os.path.exists(DIF_NLF_FILTERED_FEATURES_FILE):
        print(f"CSV input file not found: {DIF_NLF_FILTERED_FEATURES_FILE}")
        return

    # ------------------------------------------------------------
    # Read the MGF file
    # ------------------------------------------------------------
    mgf_data = read_mgf_file(TARGETED_NETWORK_INPUT_MGF_FILE)

    spectra, scan_ids, spectrum_peak_counts, precursor_mz_list = extract_spectra_with_ids(mgf_data)

    n = len(spectra)

    print("=" * 70)
    print("Step 1: Read targeted_network_input.mgf")
    print("=" * 70)
    print(f"Number of MGF spectra: {n}")
    print(f"First five spectrum IDs: {scan_ids[:5]}")

    if spectrum_peak_counts:
        peak_counts_array = np.array(spectrum_peak_counts)
        print(f"Fragment peaks per spectrum - minimum: {peak_counts_array.min()}")
        print(f"Fragment peaks per spectrum - maximum: {peak_counts_array.max()}")
        print(f"Fragment peaks per spectrum - mean: {peak_counts_array.mean():.2f}")
        print(f"Fragment peaks per spectrum - median: {np.median(peak_counts_array):.2f}")

    print(f"First five precursor m/z values: {precursor_mz_list[:5]}")
    print()

    if n == 0:
        print("No spectra were parsed. The program will terminate.")
        return

    # ------------------------------------------------------------
    # Read node metadata from the CSV feature table
    # ------------------------------------------------------------
    csv_data = read_csv_safely(DIF_NLF_FILTERED_FEATURES_FILE)

    required_cols = ["Alignment ID", "Average Rt(min)", "Average Mz"]

    for col in required_cols:
        if col not in csv_data.columns:
            raise ValueError(f"Required column '{col}' was not found in the CSV file. Please check the header names.")

    csv_data["Alignment ID"] = (
        pd.to_numeric(csv_data["Alignment ID"], errors="coerce")
        .astype("Int64")
        .astype(str)
        .str.replace("<NA>", "", regex=False)
        .str.strip()
    )

    csv_data["Average Rt(min)"] = (
        pd.to_numeric(csv_data["Average Rt(min)"], errors="coerce")
        .fillna(0)
    )

    csv_data["Average Mz"] = (
        pd.to_numeric(csv_data["Average Mz"], errors="coerce")
        .fillna(0)
    )

    print("=" * 70)
    print("Step 2: Read DIF_NLF_filtered_features.csv")
    print("=" * 70)
    print(f"Number of CSV features: {len(csv_data)}")
    print()

    # ------------------------------------------------------------
    # Construct a node-attribute dictionary
    # ------------------------------------------------------------
    csv_dict = {}

    for _, row in csv_data.iterrows():
        align_id = str(row["Alignment ID"]).strip()

        if not align_id:
            continue

        csv_dict[align_id] = {
            "rt": float(row["Average Rt(min)"]),
            "mz": float(row["Average Mz"])
        }

    # ------------------------------------------------------------
    # Initialize the ModifiedCosine similarity function
    # ------------------------------------------------------------
    mod_cos = ModifiedCosine(tolerance=MODCOS_TOLERANCE)

    # ------------------------------------------------------------
    # Calculate pairwise MS/MS spectral similarities
    # ------------------------------------------------------------
    print("=" * 70)
    print("Step 3: Construct the targeted MFTMN molecular network")
    print("=" * 70)
    print(f"ModifiedCosine threshold: {MODCOS_THRESHOLD}")
    print(f"ModifiedCosine tolerance: {MODCOS_TOLERANCE}")
    print()

    edge_rows = []
    score_rows = []
    all_modcos_scores = []

    total_pairs = 0
    id_matched_pairs = 0
    modcos_pass_pairs = 0

    preview_printed = 0

    for i in range(n):
        for j in range(i + 1, n):
            total_pairs += 1

            id1 = scan_ids[i]
            id2 = scan_ids[j]

            if id1 not in csv_dict or id2 not in csv_dict:
                continue

            id_matched_pairs += 1

            score_result = mod_cos.pair(spectra[i], spectra[j])

            modcos_score = get_modified_cosine_score(score_result)
            modcos_matches = get_modified_cosine_matches(score_result)

            if PRINT_SCORE_RESULT_PREVIEW and preview_printed < SCORE_RESULT_PREVIEW_N:
                print("-" * 70)
                print(f"ModifiedCosine raw result preview {preview_printed + 1}")
                print(f"ID1={id1}, ID2={id2}")
                print(f"raw score_result: {score_result}")
                print(f"type(score_result): {type(score_result)}")
                print(f"parsed score: {modcos_score}")
                print(f"parsed matches: {modcos_matches}")
                preview_printed += 1

            all_modcos_scores.append(modcos_score)

            mz1 = csv_dict[id1]["mz"]
            mz2 = csv_dict[id2]["mz"]
            rt1 = csv_dict[id1]["rt"]
            rt2 = csv_dict[id2]["rt"]

            mz_diff = abs(mz1 - mz2)
            rt_diff = abs(rt1 - rt2)

            if SAVE_MODCOS_SCORE_DISTRIBUTION:
                score_rows.append({
                    "ID1": id1,
                    "ID2": id2,
                    "Modified Cosine Value": modcos_score,
                    "Modified Cosine Matches": modcos_matches,
                    "MZ Diff": mz_diff,
                    "Retention Time Diff": rt_diff,
                })

            # Create network edges solely from MS/MS spectral similarity
            if modcos_score < MODCOS_THRESHOLD:
                continue

            modcos_pass_pairs += 1

            edge_rows.append({
                "ID1": id1,
                "ID2": id2,
                "Modified Cosine Value": modcos_score,
                "Modified Cosine Matches": modcos_matches,
                "MZ Diff": mz_diff,
                "Retention Time Diff": rt_diff,
            })

    # ------------------------------------------------------------
    # Export the score distribution
    # ------------------------------------------------------------
    print_modcos_score_distribution(all_modcos_scores)

    if SAVE_MODCOS_SCORE_DISTRIBUTION:
        df_scores = pd.DataFrame(score_rows)

        ensure_output_dir(MFTMN_MODCOS_SCORE_DISTRIBUTION_FILE)
        df_scores.to_csv(
            MFTMN_MODCOS_SCORE_DISTRIBUTION_FILE,
            index=False,
            encoding="utf-8-sig"
        )

        print(f"ModifiedCosine score distribution saved to: {MFTMN_MODCOS_SCORE_DISTRIBUTION_FILE}")

    # ------------------------------------------------------------
    # Export the network edge table
    # ------------------------------------------------------------
    df_edges = pd.DataFrame(
        edge_rows,
        columns=[
            "ID1",
            "ID2",
            "Modified Cosine Value",
            "Modified Cosine Matches",
            "MZ Diff",
            "Retention Time Diff",
        ]
    )

    ensure_output_dir(MFTMN_NETWORK_EDGES_FILE)

    df_edges.to_csv(
        MFTMN_NETWORK_EDGES_FILE,
        index=False,
        encoding="utf-8-sig"
    )

    print(f"Network edge table saved to: {MFTMN_NETWORK_EDGES_FILE}")

    # ------------------------------------------------------------
    # Export the network node table
    # ------------------------------------------------------------
    involved_ids = set()

    if not df_edges.empty:
        involved_ids = set(df_edges["ID1"].astype(str)) | set(df_edges["ID2"].astype(str))

    # Export all nodes and indicate whether each node is connected
    df_nodes = csv_data.copy()

    degree_map = {}

    for node_id in involved_ids:
        degree_map[node_id] = 0

    if not df_edges.empty:
        for _, row in df_edges.iterrows():
            id1 = str(row["ID1"])
            id2 = str(row["ID2"])

            degree_map[id1] = degree_map.get(id1, 0) + 1
            degree_map[id2] = degree_map.get(id2, 0) + 1

    df_nodes["In_network"] = df_nodes["Alignment ID"].astype(str).isin(involved_ids)
    df_nodes["Network_degree"] = (
        df_nodes["Alignment ID"]
        .astype(str)
        .map(degree_map)
        .fillna(0)
        .astype(int)
    )

    ensure_output_dir(MFTMN_NETWORK_NODES_FILE)

    df_nodes.to_csv(
        MFTMN_NETWORK_NODES_FILE,
        index=False,
        encoding="utf-8-sig"
    )

    print(f"Network node table saved to: {MFTMN_NETWORK_NODES_FILE}")

    # ------------------------------------------------------------
    # Export the network summary
    # ------------------------------------------------------------
    if all_modcos_scores:
        score_array = np.array(all_modcos_scores, dtype=float)
        score_min = score_array.min()
        score_max = score_array.max()
        score_mean = score_array.mean()
        score_median = np.median(score_array)
        score_ge_01 = int((score_array >= 0.1).sum())
        score_ge_02 = int((score_array >= 0.2).sum())
        score_ge_03 = int((score_array >= 0.3).sum())
        score_ge_05 = int((score_array >= 0.5).sum())
        score_ge_07 = int((score_array >= 0.7).sum())
    else:
        score_min = score_max = score_mean = score_median = ""
        score_ge_01 = score_ge_02 = score_ge_03 = score_ge_05 = score_ge_07 = ""

    summary_rows = [
        ["MGF input file", TARGETED_NETWORK_INPUT_MGF_FILE],
        ["CSV input file", DIF_NLF_FILTERED_FEATURES_FILE],
        ["MGF spectra count", n],
        ["CSV feature count", len(csv_data)],
        ["Total theoretical spectrum pairs", total_pairs],
        ["Pairs with IDs found in CSV", id_matched_pairs],
        ["Pairs passing ModifiedCosine threshold", modcos_pass_pairs],
        ["Final network edge count", len(df_edges)],
        ["Connected node count", len(involved_ids)],
        ["Total node table count", len(df_nodes)],
        ["ModifiedCosine threshold", MODCOS_THRESHOLD],
        ["ModifiedCosine tolerance", MODCOS_TOLERANCE],
        ["ModifiedCosine score min", score_min],
        ["ModifiedCosine score max", score_max],
        ["ModifiedCosine score mean", score_mean],
        ["ModifiedCosine score median", score_median],
        ["ModifiedCosine pairs >= 0.1", score_ge_01],
        ["ModifiedCosine pairs >= 0.2", score_ge_02],
        ["ModifiedCosine pairs >= 0.3", score_ge_03],
        ["ModifiedCosine pairs >= 0.5", score_ge_05],
        ["ModifiedCosine pairs >= 0.7", score_ge_07],
    ]

    ensure_output_dir(MFTMN_NETWORK_SUMMARY_FILE)

    with open(MFTMN_NETWORK_SUMMARY_FILE, "w", newline="", encoding="utf-8-sig") as fw:
        writer = csv.writer(fw)
        writer.writerow(["Item", "Value"])
        writer.writerows(summary_rows)

    print(f"Network summary saved to: {MFTMN_NETWORK_SUMMARY_FILE}")

    # ------------------------------------------------------------
    # Print a workflow summary to the terminal
    # ------------------------------------------------------------
    print()
    print("=" * 70)
    print("Targeted MFTMN molecular-network construction completed")
    print("=" * 70)
    print(f"Input MGF: {TARGETED_NETWORK_INPUT_MGF_FILE}")
    print(f"Input CSV: {DIF_NLF_FILTERED_FEATURES_FILE}")
    print(f"Number of MGF spectra: {n}")
    print(f"Number of CSV features: {len(csv_data)}")
    print(f"Total theoretical spectrum pairs: {total_pairs}")
    print(f"Spectrum pairs with IDs matched to the CSV table: {id_matched_pairs}")
    print(f"Spectrum pairs passing the ModifiedCosine threshold: {modcos_pass_pairs}")
    print(f"Final network edge count: {len(df_edges)}")
    print(f"Connected node count: {len(involved_ids)}")
    print(f"Total node-table count: {len(df_nodes)}")
    print()
    print("Output files:")
    print(f"1. Network edge table: {MFTMN_NETWORK_EDGES_FILE}")
    print(f"2. Network node table: {MFTMN_NETWORK_NODES_FILE}")
    print(f"3. Network summary: {MFTMN_NETWORK_SUMMARY_FILE}")
    print(f"4. ModifiedCosine score distribution: {MFTMN_MODCOS_SCORE_DISTRIBUTION_FILE}")
    print()


# ============================================================
# 7. Program entry point
# ============================================================

if __name__ == "__main__":
    main()