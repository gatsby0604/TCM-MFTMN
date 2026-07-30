# -*- coding: utf-8 -*-
"""
TCM-MFTMN Automated Workstation
- Run in PyCharm: python this_file.py
- Build EXE (Windows): python this_file.py --build-exe
  * add --onefile if you really want single exe (larger, slower to start)
"""

import customtkinter as ctk
import tkinter as tk
from tkinter import filedialog, messagebox

import pandas as pd
import numpy as np
import os
import csv
import math
import datetime
import time
import sys
import subprocess
import argparse
import multiprocessing as mp
import re

# ---- Matplotlib: embed figures in Tk ----
# (Important) set backend early for packaged exe stability
import matplotlib
matplotlib.use("TkAgg")  # safe for tkinter embedding

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from scipy.spatial import ConvexHull
from shapely.geometry import Point, Polygon
from matchms.similarity import ModifiedCosine
from matchms import Spectrum as MatchmsSpectrum
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from typing import List, Tuple, Dict, Optional, Any, Set


# ============================================================
# 0) Theme: Manuscript screenshot mode (Light) + presentation mode (Dark)
# ============================================================
ctk.set_default_color_theme("blue")

PALETTES = {
    "Light": {
        "app_bg": "#F6F8FC",
        "panel_bg": "#FFFFFF",
        "card_bg": "#FFFFFF",
        "card2_bg": "#F3F6FF",
        "stroke": "#D7E0F2",
        "text": "#0B1220",
        "muted": "#51607A",
        "primary": "#2563EB",
        "primary_hover": "#1D4ED8",
        "primary_soft": "#E7EFFF",
        "good": "#16A34A",
        "warn": "#D97706",
        "bad": "#DC2626",
        "shadow_hint": "#E9EEF9",
    },
    "Dark": {
        "app_bg": "#0B0F17",
        "panel_bg": "#0F1623",
        "card_bg": "#111B2B",
        "card2_bg": "#0E1727",
        "stroke": "#1E2A3F",
        "text": "#E8EEF9",
        "muted": "#9FB0CC",
        "primary": "#2563EB",
        "primary_hover": "#3B82F6",
        "primary_soft": "#0F274D",
        "good": "#22C55E",
        "warn": "#F59E0B",
        "bad": "#EF4444",
        "shadow_hint": "#0B1220",
    },
}

FONT_FAMILY = "Segoe UI"


def f(size=13, weight="normal"):
    return ctk.CTkFont(family=FONT_FAMILY, size=size, weight=weight)


def fmt_bytes(n: int) -> str:
    if n < 1024:
        return f"{n} B"
    if n < 1024**2:
        return f"{n/1024:.1f} KB"
    if n < 1024**3:
        return f"{n/1024**2:.1f} MB"
    return f"{n/1024**3:.1f} GB"


def file_meta(path: str) -> Dict[str, str]:
    try:
        st = os.stat(path)
        mtime = datetime.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M")
        return {"name": os.path.basename(path), "size": fmt_bytes(st.st_size), "mtime": mtime}
    except Exception:
        return {"name": os.path.basename(path), "size": "—", "mtime": "—"}


# ✅ used by Network module (A+C)
def open_in_file_manager(path: str):
    if not path or not os.path.exists(path):
        return
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)  # type: ignore[attr-defined]
        elif sys.platform == "darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
    except Exception:
        pass




# ============================================================
# MDF utilities: MS-DIAL detected table reading + blank filtering
# ============================================================
def split_user_columns(text: str) -> List[str]:
    """
    Parse user-input column names. Supports comma / semicolon / newline separated values.
    Example: "KB1, KB2" or "KB1\nKB2" -> ["KB1", "KB2"]
    """
    if text is None:
        return []
    raw = str(text).replace("；", ";").replace("，", ",")
    parts = re.split(r"[,;\n]+", raw)
    return [x.strip() for x in parts if x.strip()]


def read_csv_flexible(path: str, header=0, dtype=str) -> pd.DataFrame:
    """Read CSV with utf-8-sig first and gbk fallback."""
    try:
        return pd.read_csv(path, header=header, encoding="utf-8-sig", dtype=dtype, low_memory=False)
    except UnicodeDecodeError:
        return pd.read_csv(path, header=header, encoding="gbk", dtype=dtype, low_memory=False)


def detect_msdial_header_row(file_path: str, max_scan_rows: int = 80) -> int:
    """
    Auto-detect the true header row in MS-DIAL 4/5 CSV exports.

    MS-DIAL alignment files often have several metadata rows before the real header.
    This function looks for rows containing typical header columns such as:
    Alignment ID, Average Mz, Average Rt(min), MS/MS spectrum.

    Return value is the zero-based pandas header row index.
    """
    preview = read_csv_flexible(file_path, header=None, dtype=str)
    preview = preview.head(max_scan_rows)

    best_row = 0
    best_score = -1
    mz_keywords = {"average mz", "average m/z", "mz", "m/z", "precursormz", "precursor mz", "pepmass"}

    for idx, row in preview.iterrows():
        vals = [str(x).strip() for x in row.tolist() if str(x).strip() and str(x).strip().lower() != "nan"]
        lower_vals = [v.lower() for v in vals]
        compact_vals = [re.sub(r"[^a-z0-9]+", "", v) for v in lower_vals]

        score = 0
        if any(v == "alignment id" for v in lower_vals) or any(v == "alignmentid" for v in compact_vals):
            score += 5
        if any(v in mz_keywords for v in lower_vals) or any(v in {"averagemz", "averagemz", "mz", "precursormz"} for v in compact_vals):
            score += 5
        if any("average rt" in v or v in {"averagert(min)", "averagert"} for v in lower_vals):
            score += 2
        if any("ms/ms spectrum" in v.lower() or "msmsspectrum" in re.sub(r"[^a-z0-9]+", "", v.lower()) for v in vals):
            score += 2
        if any("metabolite name" in v.lower() for v in vals):
            score += 1

        # Plain user-prepared CSV with only m/z also works.
        if idx == 0 and any(v in {"m/z", "mz"} for v in lower_vals):
            score += 3

        if score > best_score:
            best_score = score
            best_row = int(idx)

    return best_row


def resolve_mz_column(df: pd.DataFrame, requested_col: str = "Average Mz") -> str:
    """Resolve the detected-ion m/z column with sensible fallbacks."""
    cols = [str(c).strip() for c in df.columns]
    df.columns = cols

    if requested_col and requested_col.strip().lower() not in {"auto", "自动"}:
        req = requested_col.strip()
        if req in df.columns:
            return req
        lower_map = {c.lower(): c for c in df.columns}
        if req.lower() in lower_map:
            return lower_map[req.lower()]

    candidates = [
        "Average Mz", "Average m/z", "Average MZ", "average mz", "average m/z",
        "m/z", "M/Z", "mz", "MZ", "PrecursorMZ", "Precursor Mz", "Precursor m/z", "PEPMASS",
    ]
    lower_map = {c.lower(): c for c in df.columns}
    compact_map = {re.sub(r"[^a-z0-9]+", "", c.lower()): c for c in df.columns}

    for c in candidates:
        if c in df.columns:
            return c
        if c.lower() in lower_map:
            return lower_map[c.lower()]
        ck = re.sub(r"[^a-z0-9]+", "", c.lower())
        if ck in compact_map:
            return compact_map[ck]

    raise ValueError(
        f"没有找到 m/z 列。请检查 m/z column 设置。\n"
        f"当前文件中的列名为：{list(df.columns)}"
    )


def read_msdial_detected_ions(file_path: str, header_row: str = "auto", mz_column: str = "Average Mz") -> Tuple[pd.DataFrame, int, str]:
    """
    Read MS-DIAL 4/5 detected/alignment table.

    Parameters
    ----------
    header_row:
        "auto" or a zero-based pandas header row index, e.g. 4 for classic MS-DIAL exports.
    mz_column:
        Preferred m/z column name. Use "auto" to let the program pick a column.

    Returns
    -------
    df, used_header_row, used_mz_column
    """
    if str(header_row).strip().lower() in {"auto", "", "none", "自动"}:
        used_header = detect_msdial_header_row(file_path)
    else:
        used_header = int(float(str(header_row).strip()))

    df = read_csv_flexible(file_path, header=used_header, dtype=str)
    df.columns = [str(col).strip() for col in df.columns]

    used_mz = resolve_mz_column(df, mz_column)
    df["m/z"] = pd.to_numeric(df[used_mz], errors="coerce")
    df = df.dropna(subset=["m/z"]).copy()
    return df, used_header, used_mz


def read_mdf_window_table(file_path: str) -> pd.DataFrame:
    """Read theoretical MDF window table and create m/z, Da and mDa columns."""
    df = read_csv_flexible(file_path, header=0, dtype=str)
    df.columns = [str(c).strip() for c in df.columns]
    mz_col = resolve_mz_column(df, "m/z")
    df["m/z"] = pd.to_numeric(df[mz_col], errors="coerce")
    df = df.dropna(subset=["m/z"]).copy()
    if len(df) < 3:
        raise ValueError("理论 MDF 窗口文件中有效 m/z 少于 3 个，无法构建 ConvexHull。")
    df["Da"] = df["m/z"].astype(int)
    df["mDa"] = (df["m/z"] - df["Da"]) * 1000
    return df


def blank_filter_detected_ions(
    df: pd.DataFrame,
    blank_columns: List[str],
    sample_columns: List[str],
    blank_fold_change: float = 5.0,
    min_sample_intensity: float = 0.0,
) -> pd.DataFrame:
    """
    Blank filtering for MS-DIAL detected ions.

    Keep rules:
    1. blank_mean > 0: sample_mean >= blank_mean * blank_fold_change
    2. blank_mean = 0: sample_mean > min_sample_intensity
    """
    if not blank_columns:
        raise ValueError("Blank columns 为空。请手动输入空白列，例如：KB 或 Blank1,Blank2")
    if not sample_columns:
        raise ValueError("Sample columns 为空。请手动输入样品列，例如：houpo 或 Sample1,Sample2")

    out = df.copy()
    out.columns = [str(c).strip() for c in out.columns]

    missing_blank = [c for c in blank_columns if c not in out.columns]
    missing_sample = [c for c in sample_columns if c not in out.columns]
    if missing_blank:
        raise ValueError(
            f"没有找到空白列：{missing_blank}\n"
            f"当前可用列名为：{list(out.columns)}"
        )
    if missing_sample:
        raise ValueError(
            f"没有找到样品列：{missing_sample}\n"
            f"当前可用列名为：{list(out.columns)}"
        )

    for col in blank_columns + sample_columns:
        out[col] = pd.to_numeric(out[col], errors="coerce").fillna(0)

    out["blank_mean"] = out[blank_columns].mean(axis=1)
    out["sample_mean"] = out[sample_columns].mean(axis=1)

    blank = out["blank_mean"].to_numpy(dtype=float)
    sample = out["sample_mean"].to_numpy(dtype=float)
    ratio = np.zeros_like(sample, dtype=float)

    positive_blank = blank > 0
    ratio[positive_blank] = sample[positive_blank] / blank[positive_blank]

    zero_blank = blank == 0
    ratio[zero_blank] = np.where(sample[zero_blank] > min_sample_intensity, np.inf, 0)
    out["sample_blank_ratio"] = ratio

    keep = ((blank > 0) & (sample >= blank * blank_fold_change)) | ((blank == 0) & (sample > min_sample_intensity))
    out["blank_filter_passed"] = keep
    return out[keep].copy()


def make_mdf_figures(
    df_theory: pd.DataFrame,
    polygon: pd.DataFrame,
    hull: ConvexHull,
    df_blank: pd.DataFrame,
    filtered: pd.DataFrame
) -> Dict[str, Figure]:
    """
    Build Fig1-Fig4 for MDF workflow using embedded Matplotlib Figure objects.

    This plotting block restores the visual style of the original standalone MDF script:
    - default-like matplotlib white background
    - default 4:3 figure ratio
    - default-like scatter point size
    - plot marker size close to plt.plot(..., "o")
    - automatic x/y axis ranges
    - no grid / no forced aspect / no fixed xlim or ylim
    """
    figs: Dict[str, Figure] = {}

    # ------------------------------------------------------------
    # Original standalone-script-like Matplotlib parameters
    # ------------------------------------------------------------
    fig_size = (6.4, 4.8)       # matplotlib default-like 4:3 ratio
    fig_dpi = 100               # matplotlib default-like dpi

    scatter_size = 20           # close to plt.scatter default s=20
    plot_marker_size = 6        # close to plt.plot(..., "o") default markersize
    line_width = 1.5            # close to plt.plot(..., "k-") default linewidth
    legend_fontsize = 10

    # ============================================================
    # Fig 1: Theory Da/mDa scatter
    # Original style:
    # plt.scatter(df["Da"], df["mDa"], c="blue", label="Theory")
    # ============================================================
    fig1 = Figure(figsize=fig_size, dpi=fig_dpi)
    ax1 = fig1.add_subplot(111)

    ax1.scatter(
        df_theory["Da"],
        df_theory["mDa"],
        c="blue",
        label="Theory",
        s=scatter_size
    )

    ax1.set_xlabel("Da")
    ax1.set_ylabel("mDa")
    ax1.set_title("Scatter Plot of Theory Da, mDa Values")
    ax1.legend(loc="best", fontsize=legend_fontsize)

    # Keep automatic axis ranges and no grid, same as the original plt script.
    fig1.tight_layout()
    figs["Fig 1"] = fig1

    # ============================================================
    # Fig 2: Convex hull of theory MDF window
    # Original style:
    # plt.plot(df["Da"], df["mDa"], "o")
    # for simplex in hull.simplices:
    #     plt.plot(df["Da"].iloc[simplex], df["mDa"].iloc[simplex], "k-")
    # ============================================================
    fig2 = Figure(figsize=fig_size, dpi=fig_dpi)
    ax2 = fig2.add_subplot(111)

    ax2.plot(
        df_theory["Da"],
        df_theory["mDa"],
        "o",
        markersize=plot_marker_size
    )

    for simplex in hull.simplices:
        ax2.plot(
            df_theory["Da"].iloc[simplex],
            df_theory["mDa"].iloc[simplex],
            "k-",
            linewidth=line_width
        )

    ax2.set_xlabel("Da")
    ax2.set_ylabel("mDa")
    ax2.set_title("Convex Hull of Theory Da, mDa Values")

    fig2.tight_layout()
    figs["Fig 2"] = fig2

    # ============================================================
    # Fig 3: Blank-filtered actual Da/mDa scatter
    # Original style:
    # plt.scatter(df2["Da"], df2["mDa"], c="green", label="Blank-filtered Actual")
    # ============================================================
    fig3 = Figure(figsize=fig_size, dpi=fig_dpi)
    ax3 = fig3.add_subplot(111)

    if len(df_blank) > 0:
        ax3.scatter(
            df_blank["Da"],
            df_blank["mDa"],
            c="green",
            label="Blank-filtered Actual",
            s=scatter_size
        )

    ax3.set_xlabel("Da")
    ax3.set_ylabel("mDa")
    ax3.set_title("Scatter Plot of Blank-filtered Actual Da, mDa Values")
    ax3.legend(loc="best", fontsize=legend_fontsize)

    fig3.tight_layout()
    figs["Fig 3"] = fig3

    # ============================================================
    # Fig 4: MDF filtering result
    # Original style:
    # plt.plot(df2["Da"], df2["mDa"], "o", label="Blank-filtered Actual")
    # plt.plot(filtered["Da"], filtered["mDa"], "ro", label="MDF Filtered")
    # plt.plot(polygon["Da"], polygon["mDa"], "k-")
    # ============================================================
    fig4 = Figure(figsize=fig_size, dpi=fig_dpi)
    ax4 = fig4.add_subplot(111)

    if len(df_blank) > 0:
        ax4.plot(
            df_blank["Da"],
            df_blank["mDa"],
            "o",
            markersize=plot_marker_size,
            label="Blank-filtered Actual"
        )

    if len(filtered) > 0:
        ax4.plot(
            filtered["Da"],
            filtered["mDa"],
            "ro",
            markersize=plot_marker_size,
            label="MDF Filtered"
        )

    ax4.plot(
        polygon["Da"],
        polygon["mDa"],
        "k-",
        linewidth=line_width
    )

    ax4.set_xlabel("Da")
    ax4.set_ylabel("mDa")
    ax4.set_title("Filtered Actual Da, mDa Values and Polygon Region")
    ax4.legend(loc="best", fontsize=legend_fontsize)

    fig4.tight_layout()
    figs["Fig 4"] = fig4

    return figs



def run_mdf_pipeline(
    mdf_window_file: str,
    detected_ions_file: str,
    header_row: str,
    mz_column: str,
    blank_columns: List[str],
    sample_columns: List[str],
    blank_fold_change: float,
    min_sample_intensity: float,
    mdf_boundary_tolerance: float,
) -> Dict[str, object]:
    """Run complete MDF workflow: MS-DIAL read -> blank filter -> MDF filter -> figures."""
    df_theory = read_mdf_window_table(mdf_window_file)

    hull = ConvexHull(df_theory[["Da", "mDa"]])
    polygon_vertices = hull.vertices.tolist()
    polygon_vertices.append(polygon_vertices[0])
    polygon = df_theory.iloc[polygon_vertices].copy()
    polygon_shapely = Polygon(np.array(polygon[["Da", "mDa"]]))

    df_raw, used_header, used_mz = read_msdial_detected_ions(detected_ions_file, header_row=header_row, mz_column=mz_column)
    original_count = len(df_raw)

    df_blank = blank_filter_detected_ions(
        df_raw,
        blank_columns=blank_columns,
        sample_columns=sample_columns,
        blank_fold_change=blank_fold_change,
        min_sample_intensity=min_sample_intensity,
    )
    blank_filtered_count = len(df_blank)

    df_blank = df_blank.copy()
    if len(df_blank) > 0:
        df_blank["Da"] = df_blank["m/z"].astype(int)
        df_blank["mDa"] = (df_blank["m/z"] - df_blank["Da"]) * 1000

        actual_points = [Point(xy) for xy in np.array(df_blank[["Da", "mDa"]])]
        distances = np.array([polygon_shapely.distance(point) for point in actual_points], dtype=float)
        mask = np.array([
            (distance <= mdf_boundary_tolerance) or polygon_shapely.contains(point)
            for distance, point in zip(distances, actual_points)
        ])
        filtered = df_blank[mask].copy()
        filtered["MDF_distance"] = distances[mask]
        filtered["MDF_filter_passed"] = True
    else:
        filtered = df_blank.copy()
        filtered["Da"] = []
        filtered["mDa"] = []
        filtered["MDF_distance"] = []
        filtered["MDF_filter_passed"] = []

    mdf_filtered_count = len(filtered)
    figs = make_mdf_figures(df_theory, polygon, hull, df_blank, filtered)

    summary = {
        "Original detected ions": original_count,
        "After blank filtering": blank_filtered_count,
        "After MDF filtering": mdf_filtered_count,
        "Blank retention (%)": (blank_filtered_count / original_count * 100) if original_count else 0.0,
        "MDF retention after blank (%)": (mdf_filtered_count / blank_filtered_count * 100) if blank_filtered_count else 0.0,
        "Overall retention (%)": (mdf_filtered_count / original_count * 100) if original_count else 0.0,
        "Used header row": used_header,
        "Used m/z column": used_mz,
    }

    return {
        "df_theory": df_theory,
        "df_raw": df_raw,
        "df_blank_filtered": df_blank,
        "filtered": filtered,
        "polygon": polygon,
        "hull": hull,
        "figures": figs,
        "summary": summary,
    }



# ============================================================
# Module 2 utilities: MDF-guided DIF/NLF refinement
# - Compatible with MS-DIAL 4.0 MGF (SCANS=...)
# - Compatible with MS-DIAL 5.0 MGF (TITLE=...|ID=...|MZ=...|RT=...|PEAKID=...)
# ============================================================
def read_feature_csv_safely(file_path: str) -> pd.DataFrame:
    """Read feature table with utf-8-sig first and gbk fallback; strip column names."""
    try:
        df = pd.read_csv(file_path, encoding="utf-8-sig", low_memory=False)
    except UnicodeDecodeError:
        df = pd.read_csv(file_path, encoding="gbk", low_memory=False)
    df.columns = [str(col).strip() for col in df.columns]
    return df


def safe_float(value: Any, default: float = 0.0) -> float:
    """Safely convert MGF parameter value to float."""
    try:
        return float(str(value).split()[0])
    except Exception:
        return default


def safe_int(value: Any, default: int = 0) -> int:
    """Safely convert MGF parameter value to int."""
    try:
        return int(float(str(value).strip()))
    except Exception:
        return default


def parse_title_fields(title: str) -> Dict[str, str]:
    """
    Parse MS-DIAL 5.0 TITLE fields.

    Example:
    TITLE=Unknown|ID=1|MZ=70.0654|RT=0.8||PEAKID=1|ISOTOPE=M+0
    """
    out: Dict[str, str] = {}
    if not title:
        return out

    for part in str(title).split("|"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        key, value = part.split("=", 1)
        out[key.strip().upper()] = value.strip()

    return out


def get_mgf_id_from_params(params: Dict[str, str], fallback_id: int = 0) -> Optional[int]:
    """
    Extract spectrum ID from MGF parameters.

    Compatibility:
    1) MS-DIAL 4.0: SCANS=590
    2) MS-DIAL 5.0: TITLE=Unknown|ID=1|MZ=...|RT=...||PEAKID=1|...

    Priority:
    SCANS > TITLE.ID > TITLE.PEAKID > fallback_id
    """
    if "SCANS" in params:
        return safe_int(params.get("SCANS", ""), default=fallback_id)

    title_fields = parse_title_fields(params.get("TITLE", ""))

    if "ID" in title_fields:
        return safe_int(title_fields["ID"], default=fallback_id)

    if "PEAKID" in title_fields:
        return safe_int(title_fields["PEAKID"], default=fallback_id)

    if fallback_id > 0:
        return fallback_id

    return None


def get_pepmass_from_params(params: Dict[str, str]) -> float:
    """Get precursor m/z from PEPMASS or MS-DIAL 5.0 TITLE.MZ."""
    if "PEPMASS" in params:
        return safe_float(params["PEPMASS"], default=0.0)

    title_fields = parse_title_fields(params.get("TITLE", ""))
    if "MZ" in title_fields:
        return safe_float(title_fields["MZ"], default=0.0)

    return 0.0


def get_rt_from_params(params: Dict[str, str]) -> float:
    """Get retention time in minutes from RTINMINUTES or MS-DIAL 5.0 TITLE.RT."""
    if "RTINMINUTES" in params:
        return safe_float(params["RTINMINUTES"], default=0.0)

    title_fields = parse_title_fields(params.get("TITLE", ""))
    if "RT" in title_fields:
        return safe_float(title_fields["RT"], default=0.0)

    return 0.0


def extract_mgf_id_from_block(block_lines: List[str]) -> Optional[int]:
    """Extract MS-DIAL 4/5 spectrum ID from a raw MGF block."""
    params: Dict[str, str] = {}

    for line in block_lines:
        line = line.strip()
        if "=" in line:
            key, value = line.split("=", 1)
            params[key.strip().upper()] = value.strip()

    return get_mgf_id_from_params(params, fallback_id=0)


def get_alignment_id_column(df: pd.DataFrame) -> str:
    """Return Alignment ID column if available; otherwise use the first column."""
    df.columns = [str(c).strip() for c in df.columns]
    if "Alignment ID" in df.columns:
        return "Alignment ID"

    lower_map = {str(c).strip().lower(): c for c in df.columns}
    if "alignment id" in lower_map:
        return lower_map["alignment id"]

    return df.columns[0]


def read_alignment_ids_from_feature_table(feature_csv: str) -> Tuple[Set[int], str, int]:
    """Read Alignment ID set from MDF-filtered feature table."""
    df = read_feature_csv_safely(feature_csv)
    id_col = get_alignment_id_column(df)
    ids = (
        pd.to_numeric(df[id_col], errors="coerce")
        .dropna()
        .astype(int)
        .tolist()
    )
    return set(ids), id_col, len(df)


def trim_columns_before_mz(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep columns before internal m/z column.

    Module 1 MDF output keeps original MS-DIAL columns and appends internal columns:
    m/z, blank_mean, sample_mean, Da, mDa, MDF_distance, etc.

    For Module 3 network input, we keep only columns before m/z so the output table
    stays close to the original MS-DIAL peak table.
    """
    if "m/z" not in df.columns:
        return df.copy()

    idx = df.columns.get_loc("m/z")
    if idx <= 0:
        return df.copy()

    return df.iloc[:, :idx].copy()


def format_diagnostic_hits(found_diag: Dict[float, Tuple[float, float]]) -> str:
    """Format diagnostic ion hits as readable report text."""
    if not found_diag:
        return ""
    return "; ".join([f"{target:.4f}@{mz:.4f}({inten:.0f})" for target, (mz, inten) in found_diag.items()])


def format_neutral_loss_hits(found_nl: Dict[float, List[Tuple[Tuple[float, float], Tuple[float, float]]]]) -> str:
    """Format neutral loss hits as readable report text."""
    items: List[str] = []
    for loss, pairs in found_nl.items():
        for hi, lo in pairs:
            items.append(f"{loss:.4f}:{hi[0]:.4f}->{lo[0]:.4f}")
    return "; ".join(items)


def filter_mgf_by_ids(
    input_mgf_file: str,
    output_mgf_file: str,
    keep_ids: Set[int],
) -> Dict[str, int]:
    """
    Filter raw MGF by Alignment ID / SCANS / TITLE ID.

    The original MGF block text is preserved, so MS-DIAL 4.0 and 5.0 format details
    are kept in the output file.
    """
    os.makedirs(os.path.dirname(output_mgf_file), exist_ok=True)

    total = 0
    kept = 0
    missing_id = 0

    current_block: List[str] = []
    inside = False

    with open(input_mgf_file, "r", encoding="utf-8", errors="ignore") as infile, \
            open(output_mgf_file, "w", encoding="utf-8", newline="") as outfile:

        for line in infile:
            line_strip = line.strip()

            if line_strip == "BEGIN IONS":
                inside = True
                current_block = [line]

            elif line_strip == "END IONS" and inside:
                current_block.append(line)
                total += 1

                mgf_id = extract_mgf_id_from_block(current_block)
                if mgf_id is None:
                    missing_id += 1
                elif mgf_id in keep_ids:
                    outfile.writelines(current_block)
                    outfile.write("\n")
                    kept += 1

                current_block = []
                inside = False

            else:
                if inside:
                    current_block.append(line)

    return {
        "total_spectra": total,
        "kept_spectra": kept,
        "missing_id_spectra": missing_id,
    }


def parse_target_values(text: str) -> List[float]:
    """
    Parse user input for DIF/NLF values.

    Supported lines:
    153.0185
    C9H5O3: 161.0239
    C9H5O3 161.0239
    # comments ignored
    """
    values: List[float] = []

    for line in str(text).splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue

        if ":" in s:
            s = s.split(":", 1)[1]

        nums = re.findall(r"[-+]?\d*\.\d+|[-+]?\d+", s)
        if not nums:
            continue

        # Use the last number to avoid formula numbers such as C9H5O3.
        try:
            values.append(float(nums[-1]))
        except Exception:
            continue

    return values


def analyze_spectrum_for_dif_nlf(
    spectrum: "MS2Spectrum",
    diagnostic_ions: List[float],
    neutral_losses: List[float],
    use_dif: bool,
    use_nlf: bool,
    logic: str,
    diagnostic_tolerance: float,
    neutral_loss_tolerance: float,
    abundance_threshold_pct: float,
) -> Dict[str, Any]:
    """
    Analyze one MS/MS spectrum using DIF/NLF rules.

    Category logic:
    - OR: pass if enabled DIF has at least one hit OR enabled NLF has at least one hit.
    - AND: pass if every enabled category has at least one hit.
      If only DIF is enabled, AND means DIF hit is required.
      If only NLF is enabled, AND means NLF hit is required.
    """
    base_intensity = max((i for _, i in spectrum.peaks), default=1.0)
    threshold = base_intensity * (abundance_threshold_pct / 100.0)

    peaks_filtered = [
        (mz, intensity)
        for mz, intensity in spectrum.peaks
        if intensity >= threshold
    ]

    found_diag: Dict[float, Tuple[float, float]] = {}
    if use_dif:
        for target in diagnostic_ions:
            for mz, intensity in peaks_filtered:
                if abs(mz - target) <= diagnostic_tolerance:
                    found_diag[target] = (mz, intensity)
                    break

    found_nl: Dict[float, List[Tuple[Tuple[float, float], Tuple[float, float]]]] = {
        target: [] for target in neutral_losses
    }
    if use_nlf:
        # Include precursor ion to allow precursor -> fragment neutral loss.
        ext_peaks = [(spectrum.pepmass, 0.0)] + peaks_filtered

        for i in range(len(ext_peaks)):
            for j in range(i + 1, len(ext_peaks)):
                hi, lo = sorted([ext_peaks[i], ext_peaks[j]], key=lambda x: x[0], reverse=True)
                diff = hi[0] - lo[0]

                for target in neutral_losses:
                    if abs(diff - target) <= neutral_loss_tolerance:
                        found_nl[target].append((hi, lo))

    has_diag = bool(found_diag)
    has_nl = any(len(v) > 0 for v in found_nl.values())

    enabled_results: List[bool] = []
    if use_dif:
        enabled_results.append(has_diag)
    if use_nlf:
        enabled_results.append(has_nl)

    if not enabled_results:
        filter_passed = False
    elif str(logic).upper() == "AND":
        filter_passed = all(enabled_results)
    else:
        filter_passed = any(enabled_results)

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


def run_dif_nlf_filter_on_mgf(
    input_mgf_file: str,
    output_scans_file: str,
    output_report_file: str,
    diagnostic_ions: List[float],
    neutral_losses: List[float],
    use_dif: bool,
    use_nlf: bool,
    logic: str,
    diagnostic_tolerance: float,
    neutral_loss_tolerance: float,
    abundance_threshold_pct: float,
) -> Tuple[Set[int], pd.DataFrame]:
    """Run DIF/NLF filtering and export passed scan IDs and detailed report."""
    spectra = Engines.parse_mgf_to_dataclass(input_mgf_file)

    rows: List[Dict[str, Any]] = []
    passed_ids: List[int] = []

    for sp in spectra:
        res = analyze_spectrum_for_dif_nlf(
            sp,
            diagnostic_ions=diagnostic_ions,
            neutral_losses=neutral_losses,
            use_dif=use_dif,
            use_nlf=use_nlf,
            logic=logic,
            diagnostic_tolerance=diagnostic_tolerance,
            neutral_loss_tolerance=neutral_loss_tolerance,
            abundance_threshold_pct=abundance_threshold_pct,
        )

        if res["filter_passed"]:
            passed_ids.append(int(sp.scans))

        rows.append({
            "Spectrum SCANS": sp.scans,
            "PEPMASS": sp.pepmass,
            "RTINMINUTES": sp.rtinminutes,
            "ION": sp.ion,
            "MSLEVEL": sp.mslevel,
            "peaks_total": res["peaks_total"],
            "peaks_after_threshold_filter": res["peaks_after_abundance_filter"],
            "base_intensity": res["base_intensity"],
            "abundance_threshold": res["abundance_threshold"],
            "has_diagnostic_ion": res["has_diagnostic_ion"],
            "has_neutral_loss": res["has_neutral_loss"],
            "filter_logic": f"DIF {str(logic).upper()} NLF" if use_dif and use_nlf else ("DIF only" if use_dif else "NLF only"),
            "filter_passed": res["filter_passed"],
            "diagnostic_hits": format_diagnostic_hits(res["diagnostic_ions"]),
            "neutral_loss_hits": format_neutral_loss_hits(res["neutral_losses"]),
        })

    passed_set = set(passed_ids)
    report_df = pd.DataFrame(rows)

    os.makedirs(os.path.dirname(output_scans_file), exist_ok=True)
    with open(output_scans_file, "w", newline="", encoding="utf-8-sig") as fw:
        writer = csv.writer(fw)
        writer.writerow(["Spectrum SCANS"])
        for scan_id in passed_ids:
            writer.writerow([scan_id])

    os.makedirs(os.path.dirname(output_report_file), exist_ok=True)
    report_df.to_csv(output_report_file, index=False, encoding="utf-8-sig")

    return passed_set, report_df


def export_dif_nlf_filtered_features(
    mdf_filtered_features_file: str,
    report_df: pd.DataFrame,
    output_features_file: str,
) -> Set[int]:
    """
    Back-filter MDF-filtered feature table using DIF/NLF passed Spectrum SCANS.

    Output feature table only keeps columns before m/z, so it remains network-friendly.
    """
    feature_df = read_feature_csv_safely(mdf_filtered_features_file)
    id_col = get_alignment_id_column(feature_df)

    if report_df.empty or "filter_passed" not in report_df.columns or "Spectrum SCANS" not in report_df.columns:
        empty = trim_columns_before_mz(feature_df.iloc[0:0].copy())
        os.makedirs(os.path.dirname(output_features_file), exist_ok=True)
        empty.to_csv(output_features_file, index=False, encoding="utf-8-sig")
        return set()

    passed_report = report_df[report_df["filter_passed"] == True].copy()
    if passed_report.empty:
        empty = trim_columns_before_mz(feature_df.iloc[0:0].copy())
        os.makedirs(os.path.dirname(output_features_file), exist_ok=True)
        empty.to_csv(output_features_file, index=False, encoding="utf-8-sig")
        return set()

    feature_df["_DIF_NLF_SCAN_ID"] = pd.to_numeric(feature_df[id_col], errors="coerce").astype("Int64")
    passed_report["_DIF_NLF_SCAN_ID"] = pd.to_numeric(passed_report["Spectrum SCANS"], errors="coerce").astype("Int64")

    passed_ids_df = passed_report[["_DIF_NLF_SCAN_ID"]].drop_duplicates()
    filtered_features = feature_df.merge(passed_ids_df, on="_DIF_NLF_SCAN_ID", how="inner")
    filtered_features = filtered_features.drop(columns=["_DIF_NLF_SCAN_ID"])

    filtered_features = trim_columns_before_mz(filtered_features)

    os.makedirs(os.path.dirname(output_features_file), exist_ok=True)
    filtered_features.to_csv(output_features_file, index=False, encoding="utf-8-sig")

    if id_col not in filtered_features.columns:
        return set()

    final_ids = (
        pd.to_numeric(filtered_features[id_col], errors="coerce")
        .dropna()
        .astype(int)
        .tolist()
    )
    return set(final_ids)




# ============================================================
# Module 3 utilities: Pure MFTMN / ModifiedCosine molecular network
# - No sample-response similarity
# - No redundancy level
# - Compatible with MS-DIAL 4.0 / 5.0 MGF metadata
# ============================================================
def extract_precursor_mz_from_metadata(metadata: Dict[str, Any]) -> Optional[float]:
    """
    Extract precursor m/z for matchms ModifiedCosine.

    Priority:
    PEPMASS > PRECURSOR_MZ / PRECURSORMZ > TITLE.MZ
    """
    for key, value in metadata.items():
        if str(key).upper() == "PEPMASS":
            precursor_mz = safe_float(value, default=None)
            if precursor_mz is not None:
                return precursor_mz

    for key, value in metadata.items():
        if str(key).upper() in {"PRECURSOR_MZ", "PRECURSORMZ"}:
            precursor_mz = safe_float(value, default=None)
            if precursor_mz is not None:
                return precursor_mz

    title_value = ""
    for key, value in metadata.items():
        if str(key).upper() == "TITLE":
            title_value = str(value)
            break

    title_fields = parse_title_fields(title_value)
    if "MZ" in title_fields:
        precursor_mz = safe_float(title_fields["MZ"], default=None)
        if precursor_mz is not None:
            return precursor_mz

    return None


def normalize_metadata_for_modified_cosine(metadata: Dict[str, Any]) -> Dict[str, Any]:
    """
    Normalize matchms metadata so ModifiedCosine can reliably read precursor m/z.
    """
    out = dict(metadata)
    precursor_mz = extract_precursor_mz_from_metadata(out)

    if precursor_mz is not None:
        out["precursor_mz"] = precursor_mz
        out["parent_mass"] = precursor_mz
        out["pepmass"] = precursor_mz
        out["PEPMASS"] = str(precursor_mz)

    return out


def read_mgf_lines_safely(mgf_path: str) -> List[str]:
    """Read MGF text with utf-8 first and gbk fallback."""
    try:
        with open(mgf_path, "r", encoding="utf-8", errors="ignore") as f_:
            return f_.readlines()
    except UnicodeDecodeError:
        with open(mgf_path, "r", encoding="gbk", errors="ignore") as f_:
            return f_.readlines()


def extract_spectra_for_modified_cosine(mgf_path: str) -> Tuple[List[MatchmsSpectrum], List[str], List[int], List[Optional[float]]]:
    """
    Extract matchms Spectrum objects and scan IDs from MS-DIAL 4/5 MGF.

    ID priority:
    SCANS > TITLE.ID > TITLE.PEAKID > fallback spectrum index

    Precursor m/z priority:
    PEPMASS > PRECURSOR_MZ > TITLE.MZ
    """
    lines = read_mgf_lines_safely(mgf_path)

    spectra_list: List[MatchmsSpectrum] = []
    scan_ids: List[str] = []
    spectrum_peak_counts: List[int] = []
    precursor_mz_list: List[Optional[float]] = []

    mz_values: List[float] = []
    intensities: List[float] = []
    metadata: Dict[str, Any] = {}
    recording = False
    spectrum_index = 0

    for line in lines:
        line = line.strip()

        if not line:
            continue

        if line == "BEGIN IONS":
            mz_values = []
            intensities = []
            metadata = {}
            recording = True

        elif line == "END IONS" and recording:
            spectrum_index += 1

            params_upper = {str(k).upper(): str(v) for k, v in metadata.items()}
            current_scan = get_mgf_id_from_params(params_upper, fallback_id=spectrum_index)

            metadata_norm = normalize_metadata_for_modified_cosine(metadata)
            precursor_mz = metadata_norm.get("precursor_mz", None)

            if mz_values and intensities and current_scan is not None:
                peaks = sorted(zip(mz_values, intensities), key=lambda x: x[0])
                mz_array = np.array([p[0] for p in peaks], dtype=float)
                intensity_array = np.array([p[1] for p in peaks], dtype=float)

                metadata_norm["scans"] = str(current_scan)
                metadata_norm["SCANS"] = str(current_scan)

                spectrum = MatchmsSpectrum(
                    mz=mz_array,
                    intensities=intensity_array,
                    metadata=metadata_norm
                )

                spectra_list.append(spectrum)
                scan_ids.append(str(current_scan).strip())
                spectrum_peak_counts.append(len(mz_array))
                precursor_mz_list.append(precursor_mz if precursor_mz is None else float(precursor_mz))

            recording = False

        elif recording:
            if "=" in line:
                key, value = line.split("=", 1)
                key = key.strip()
                value = value.strip()
                metadata[key] = value
                metadata[key.upper()] = value
            else:
                parts = line.split()
                if len(parts) >= 2:
                    try:
                        mz_values.append(float(parts[0]))
                        intensities.append(float(parts[1]))
                    except Exception:
                        continue

    return spectra_list, scan_ids, spectrum_peak_counts, precursor_mz_list


def _extract_structured_field(score_result: Any, field_name: str) -> Any:
    """Compatibility helper for different matchms return formats."""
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


def get_modified_cosine_score(score_result: Any) -> float:
    """Extract ModifiedCosine score from dict / structured array / tuple / object."""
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


def get_modified_cosine_matches(score_result: Any) -> Any:
    """Extract ModifiedCosine matched peak count from different matchms return formats."""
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


def normalize_alignment_id_series(series: pd.Series) -> pd.Series:
    """Normalize Alignment ID values for robust matching to MGF scan IDs."""
    return (
        pd.to_numeric(series, errors="coerce")
        .astype("Int64")
        .astype(str)
        .str.replace("<NA>", "", regex=False)
        .str.strip()
    )


def score_distribution_counts(scores: List[float]) -> Dict[str, int]:
    """Return score distribution counts used by UI and summary output."""
    if not scores:
        return {"≥0.1": 0, "≥0.2": 0, "≥0.3": 0, "≥0.5": 0, "≥0.7": 0}
    arr = np.array(scores, dtype=float)
    return {
        "≥0.1": int((arr >= 0.1).sum()),
        "≥0.2": int((arr >= 0.2).sum()),
        "≥0.3": int((arr >= 0.3).sum()),
        "≥0.5": int((arr >= 0.5).sum()),
        "≥0.7": int((arr >= 0.7).sum()),
    }



# ============================================================
# Module 4 utilities: Annotated MSP library builder
# - Build MSP from targeted_network_input.mgf + annotated node table
# - MS-DIAL 5.0 MGF: CSV Alignment ID should match TITLE PEAKID
# - No m/z / RT / precursor type fallback matching is used
# ============================================================
MSP_REQUIRED_COLUMNS = [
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


def msp_is_empty(value: Any) -> bool:
    """Return True when a CSV value is empty-like."""
    if value is None:
        return True
    try:
        if isinstance(value, float) and math.isnan(value):
            return True
    except Exception:
        pass
    s = str(value).strip()
    if s == "":
        return True
    if s.lower() in {"nan", "none", "null", "na"}:
        return True
    return False


def msp_clean_text(value: Any) -> str:
    """Clean line breaks, tabs and repeated spaces for MSP header text."""
    if msp_is_empty(value):
        return ""
    s = str(value)
    s = s.replace("\r", " ").replace("\n", " ").replace("\t", " ")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def msp_normalize_id(value: Any) -> str:
    """
    Normalize ID for exact CSV/MGF matching.

    Examples:
    17229 -> "17229"; 17229.0 -> "17229"; " 17229 " -> "17229".
    Non-numeric strings are kept after cleaning.
    """
    s = msp_clean_text(value)
    if s == "":
        return ""
    try:
        fval = float(s)
        if fval.is_integer():
            return str(int(fval))
    except Exception:
        pass
    return s


def msp_format_number(value: Any, decimals: int = 6) -> str:
    """Format numeric MSP fields; non-numeric values are cleaned and returned."""
    if msp_is_empty(value):
        return ""
    try:
        fval = float(value)
        return f"{fval:.{int(decimals)}f}"
    except Exception:
        return msp_clean_text(value)


def msp_read_annotated_nodes(csv_file: str) -> List[Dict[str, str]]:
    """
    Read annotated network nodes CSV and validate required MSP columns.
    """
    if not csv_file or not os.path.exists(csv_file):
        raise FileNotFoundError(f"Annotated nodes CSV not found: {csv_file}")

    encodings = ["utf-8-sig", "utf-8", "gbk"]
    last_error: Optional[Exception] = None

    for enc in encodings:
        try:
            with open(csv_file, "r", encoding=enc, newline="") as f_:
                reader = csv.DictReader(f_)
                if reader.fieldnames is None:
                    raise ValueError("Annotated nodes CSV has no header row.")

                original_fields = list(reader.fieldnames)
                clean_fields = [msp_clean_text(x) for x in original_fields]

                missing = [c for c in MSP_REQUIRED_COLUMNS if c not in clean_fields]
                if missing:
                    raise ValueError(
                        "Annotated nodes CSV is missing required columns:\n"
                        + "\n".join(missing)
                        + "\n\nCurrent columns:\n"
                        + ", ".join(clean_fields)
                    )

                rows: List[Dict[str, str]] = []
                for row in reader:
                    cleaned_row: Dict[str, str] = {}
                    for old_key, new_key in zip(original_fields, clean_fields):
                        cleaned_row[new_key] = msp_clean_text(row.get(old_key, ""))
                    rows.append(cleaned_row)
                return rows

        except UnicodeDecodeError as e:
            last_error = e
            continue

    raise UnicodeDecodeError("unknown", b"", 0, 1, f"CSV encoding failed. Last error: {last_error}")


def msp_parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
    """Parse an MGF fragment peak line: mz intensity."""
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


def msp_extract_mgf_id(meta: Dict[str, str]) -> str:
    """
    Extract the MGF spectrum ID used for MSP matching.

    Important for MS-DIAL 5.0:
    TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0
    CSV Alignment ID should match TITLE PEAKID, not TITLE ID.

    Priority:
    TITLE.PEAKID > PEAKID > SCANS > FEATURE_ID/FEATUREID > TITLE.ID > ID
    """
    meta_upper = {str(k).upper(): str(v) for k, v in meta.items()}

    title_fields = parse_title_fields(meta_upper.get("TITLE", ""))
    if "PEAKID" in title_fields:
        peak_id = msp_normalize_id(title_fields.get("PEAKID", ""))
        if peak_id:
            return peak_id

    if "PEAKID" in meta_upper:
        peak_id = msp_normalize_id(meta_upper.get("PEAKID", ""))
        if peak_id:
            return peak_id

    if "SCANS" in meta_upper:
        scan_id = msp_normalize_id(meta_upper.get("SCANS", ""))
        if scan_id:
            return scan_id

    for key in ["FEATURE_ID", "FEATUREID"]:
        if key in meta_upper:
            feature_id = msp_normalize_id(meta_upper.get(key, ""))
            if feature_id:
                return feature_id

    if "ID" in title_fields:
        title_id = msp_normalize_id(title_fields.get("ID", ""))
        if title_id:
            return title_id

    if "ID" in meta_upper:
        meta_id = msp_normalize_id(meta_upper.get("ID", ""))
        if meta_id:
            return meta_id

    return ""


def msp_parse_mgf_block(lines: List[str]) -> Dict[str, Any]:
    """Parse one BEGIN IONS ... END IONS block and preserve original fragment peak lines."""
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    peak_lines: List[str] = []

    for line in lines:
        original = str(line).strip()
        if not original:
            continue
        if original.upper() in {"BEGIN IONS", "END IONS"}:
            continue

        peak = msp_parse_peak_line(original)
        if peak is not None:
            peaks.append(peak)
            peak_lines.append(original)
            continue

        if "=" in original:
            key, value = original.split("=", 1)
            meta[key.strip().upper()] = value.strip()
            continue

        # Other lines such as "Num Peaks: 47" are ignored.

    mgf_id = msp_extract_mgf_id(meta)
    return {
        "id": mgf_id,
        "meta": meta,
        "peaks": peaks,
        "peak_lines": peak_lines,
        "raw_lines": lines,
    }


def msp_read_mgf_blocks(mgf_file: str) -> List[Dict[str, Any]]:
    """Read MGF file and parse all spectrum blocks."""
    if not mgf_file or not os.path.exists(mgf_file):
        raise FileNotFoundError(f"MGF file not found: {mgf_file}")

    blocks: List[Dict[str, Any]] = []
    current_block: List[str] = []
    inside = False

    with open(mgf_file, "r", encoding="utf-8", errors="replace") as f_:
        for line in f_:
            line = line.rstrip("\n")
            tag = line.strip().upper()
            if tag == "BEGIN IONS":
                inside = True
                current_block = [line]
            elif tag == "END IONS" and inside:
                current_block.append(line)
                blocks.append(msp_parse_mgf_block(current_block))
                current_block = []
                inside = False
            else:
                if inside:
                    current_block.append(line)

    return blocks


def msp_build_mgf_id_map(blocks: List[Dict[str, Any]]) -> Tuple[Dict[str, Dict[str, Any]], List[str]]:
    """Build unique MGF ID -> block map. Duplicate IDs keep first occurrence."""
    mgf_map: Dict[str, Dict[str, Any]] = {}
    duplicate_ids: List[str] = []

    for block in blocks:
        mgf_id = msp_normalize_id(block.get("id", ""))
        if not mgf_id:
            continue
        if mgf_id in mgf_map:
            duplicate_ids.append(mgf_id)
            continue
        mgf_map[mgf_id] = block

    return mgf_map, duplicate_ids


def msp_prepare_peaks(peaks: List[Tuple[float, float]], sort_by_mz: bool = True, top_n: Optional[int] = None) -> List[Tuple[float, float]]:
    """Apply optional top-N filtering and m/z sorting for MSP output."""
    out = list(peaks)
    if top_n is not None:
        try:
            n = int(top_n)
            if n > 0:
                out = sorted(out, key=lambda x: x[1], reverse=True)[:n]
        except Exception:
            pass
    if sort_by_mz:
        out = sorted(out, key=lambda x: x[0])
    return out


def msp_make_record(
    csv_row: Dict[str, str],
    mgf_block: Dict[str, Any],
    sort_by_mz: bool,
    top_n: Optional[int],
    mz_decimals: int,
    intensity_decimals: int,
) -> str:
    """
    Combine one annotated CSV row and one MGF block into one MSP record.

    Alignment ID / PEAKID / SCANS are internal matching IDs and are not written
    to the final MSP header.
    """
    name = msp_clean_text(csv_row.get("Name", "")) or "Unknown"
    formula = msp_clean_text(csv_row.get("Formula", ""))
    precursor_mz = msp_clean_text(csv_row.get("PrecursorMZ", ""))
    precursor_type = msp_clean_text(csv_row.get("Precursor_type", ""))
    retention_time = msp_clean_text(csv_row.get("RetentionTime", ""))
    evidence_level = msp_clean_text(csv_row.get("Evidence_level", ""))
    logp = msp_clean_text(csv_row.get("LogP", ""))
    structural_type = msp_clean_text(csv_row.get("Structural_Type", ""))
    herb_code = msp_clean_text(csv_row.get("candidate_herb_source_code", ""))
    herb_latin = msp_clean_text(csv_row.get("candidate_herb_source_latin", ""))

    peaks = msp_prepare_peaks(mgf_block.get("peaks", []), sort_by_mz=sort_by_mz, top_n=top_n)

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
        lines.append(f"{msp_format_number(mz, mz_decimals)}\t{msp_format_number(intensity, intensity_decimals)}")

    return "\n".join(lines) + "\n\n"


def parse_optional_top_n(text: str) -> Optional[int]:
    """Parse top-N entry. Blank/None/all means keep all peaks."""
    s = str(text).strip()
    if not s or s.lower() in {"none", "all", "全部"}:
        return None
    n = int(float(s))
    if n <= 0:
        return None
    return n


def msp_make_record_raw(csv_row: Dict[str, str], mgf_block: Dict[str, Any]) -> str:
    """
    Combine one annotated CSV row and one MGF block into one MSP record.

    The fragment peak list is kept in the original MGF numeric format whenever possible.
    Alignment ID / PEAKID / SCANS are internal matching IDs and are not written to the MSP header.
    """
    name = msp_clean_text(csv_row.get("Name", "")) or "Unknown"
    formula = msp_clean_text(csv_row.get("Formula", ""))
    precursor_mz = msp_clean_text(csv_row.get("PrecursorMZ", ""))
    precursor_type = msp_clean_text(csv_row.get("Precursor_type", ""))
    retention_time = msp_clean_text(csv_row.get("RetentionTime", ""))
    evidence_level = msp_clean_text(csv_row.get("Evidence_level", ""))
    logp = msp_clean_text(csv_row.get("LogP", ""))
    structural_type = msp_clean_text(csv_row.get("Structural_Type", ""))
    herb_code = msp_clean_text(csv_row.get("candidate_herb_source_code", ""))
    herb_latin = msp_clean_text(csv_row.get("candidate_herb_source_latin", ""))

    raw_peak_lines = [msp_clean_text(x) for x in mgf_block.get("peak_lines", []) if msp_clean_text(x)]
    if not raw_peak_lines:
        # Very rare fallback: if raw peak lines are unavailable, use parsed numeric peaks.
        raw_peak_lines = [f"{mz}\t{intensity}" for mz, intensity in mgf_block.get("peaks", [])]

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
        f"Num Peaks: {len(raw_peak_lines)}",
    ]
    lines.extend(raw_peak_lines)
    return "\n".join(lines) + "\n\n"


def run_msp_build_pipeline(
    mgf_file: str,
    annotated_nodes_csv: str,
    output_dir: str,
    sort_by_mz: bool = True,
    top_n: Optional[int] = None,
    mz_decimals: int = 6,
    intensity_decimals: int = 6,
) -> Dict[str, Any]:
    """
    Build a single-herb annotated MSP library and report.

    Current workstation design intentionally keeps this step simple:
    MGF + annotated CSV = single-herb MSP. Fragment peak lines are retained from the MGF
    as-is; no Top-N filtering, m/z sorting, or decimal reformatting is applied here.
    The old parameters are kept in the function signature for backward compatibility.
    """
    output_dir = os.path.abspath(output_dir)
    os.makedirs(output_dir, exist_ok=True)

    msp_path = os.path.join(output_dir, "annotated_spectral_library.msp")
    report_path = os.path.join(output_dir, "msp_build_report.csv")

    csv_rows = msp_read_annotated_nodes(annotated_nodes_csv)
    mgf_blocks = msp_read_mgf_blocks(mgf_file)
    mgf_map, duplicate_mgf_ids = msp_build_mgf_id_map(mgf_blocks)

    msp_records: List[str] = []
    report_rows: List[Dict[str, Any]] = []

    matched_count = 0
    unmatched_count = 0
    empty_peak_count = 0
    csv_id_seen: Dict[str, int] = {}

    for row_index, row in enumerate(csv_rows, start=1):
        alignment_id = msp_normalize_id(row.get("Alignment ID", ""))
        name = msp_clean_text(row.get("Name", ""))
        formula = msp_clean_text(row.get("Formula", ""))
        precursor_mz = msp_clean_text(row.get("PrecursorMZ", ""))
        precursor_type = msp_clean_text(row.get("Precursor_type", ""))
        retention_time = msp_clean_text(row.get("RetentionTime", ""))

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
                "Note": "Alignment ID not found in MGF TITLE PEAKID / PEAKID / SCANS.",
            })
            continue

        mgf_block = mgf_map[alignment_id]
        peak_count = len(mgf_block.get("peak_lines", [])) or len(mgf_block.get("peaks", []))
        if peak_count == 0:
            empty_peak_count += 1

        msp_records.append(msp_make_record_raw(row, mgf_block))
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

    with open(msp_path, "w", encoding="utf-8", newline="") as fw:
        for record in msp_records:
            fw.write(record)

    report_columns = [
        "Row", "Alignment ID", "Name", "Formula", "PrecursorMZ", "Precursor_type",
        "RetentionTime", "Status", "MGF matched ID", "MGF peak count", "Note",
    ]
    with open(report_path, "w", encoding="utf-8-sig", newline="") as fw:
        writer = csv.DictWriter(fw, fieldnames=report_columns)
        writer.writeheader()
        writer.writerows(report_rows)

    duplicate_csv_ids = [k for k, v in csv_id_seen.items() if v > 1]

    return {
        "csv_rows": len(csv_rows),
        "mgf_blocks": len(mgf_blocks),
        "recognized_mgf_ids": len(mgf_map),
        "duplicate_mgf_ids": len(duplicate_mgf_ids),
        "duplicate_mgf_id_examples": duplicate_mgf_ids[:10],
        "matched_count": matched_count,
        "unmatched_count": unmatched_count,
        "empty_peak_count": empty_peak_count,
        "duplicate_csv_ids": len(duplicate_csv_ids),
        "duplicate_csv_id_examples": duplicate_csv_ids[:10],
        "msp_output": msp_path,
        "report_output": report_path,
        "fragment_handling": "Original MGF fragment peak lines retained; no Top-N, no sorting, no decimal reformatting.",
    }


# ============================================================
# Module 4 utilities: merge multiple MSP libraries
# - Multiple MSP files can be uploaded at once
# - Merge key: Name + Formula + RT cluster
# - Precursor_type is kept for traceability, but not used for merging
# - Best representative spectrum is selected by effective fragment count
# ============================================================
SUBSCRIPT_MAP = str.maketrans({
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
    "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
})

MERGE_HERB_CODE_LATIN_MAP = {
    "AR": "Astragali Radix",
    "SR": "Saposhnikoviae Radix",
    "AMR": "Atractylodis Macrocephalae Rhizoma",
    "TP": "Trichosanthes kirilowii Maxim",
    "MO": "Magnolia obovata Thunberg",
    "CR": "Cinnamomi Ramulus",
    "AMB": "Allii Macrostemonis Bulbus",
    "PRPCA": "Pinelliae Rhizoma Praeparatum Cum Alumine",
    "AFI": "Aurantii Fructus Immaturus",
}

MERGE_STRUCTURAL_TYPE_ORDER = [
    "OA", "Organic_acids", "Organic acids",
    "C", "Coumarins",
    "P", "PG", "Phenylpropanoid_glycosides", "Phenylpropanoid glycosides",
    "F", "Flavonoids",
    "N", "Alkaloids",
    "L", "Lignans",
    "S", "Steroidal_saponins", "Steroidal saponins",
    "T", "Triterpenoids",
    "O", "Others",
]


@dataclass
class MSPMergeRecord:
    headers: Dict[str, str]
    peaks: List[Tuple[float, float]]
    peak_lines: List[str]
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


def merge_to_float(value: Any, default: float = math.nan) -> float:
    try:
        s = msp_clean_text(value)
        if not s:
            return default
        return float(s)
    except Exception:
        return default


def merge_get_header(headers: Dict[str, str], candidates: List[str], default: str = "") -> str:
    lower_map = {str(k).lower(): k for k in headers}
    for c in candidates:
        if c in headers:
            return headers[c]
        ck = c.lower()
        if ck in lower_map:
            return headers[lower_map[ck]]
    return default


def merge_set_header(headers: Dict[str, str], preferred_key: str, value: Any) -> None:
    for k in [x for x in headers if x.lower() == preferred_key.lower() and x != preferred_key]:
        headers.pop(k, None)
    headers[preferred_key] = msp_clean_text(value)


def merge_normalize_name(name: str) -> str:
    s = msp_clean_text(name).lower()
    s = s.replace("′", "'").replace("’", "'").replace("`", "'")
    s = s.replace("–", "-").replace("—", "-").replace("−", "-")
    s = re.sub(r"[^a-z0-9\u4e00-\u9fa5]+", "", s)
    return s


def merge_parse_formula_to_counts(formula: str) -> Optional[Dict[str, int]]:
    s = msp_clean_text(formula).translate(SUBSCRIPT_MAP).replace(" ", "").replace("·", ".")
    if "." in s:
        s = s.split(".")[0]
    if not s:
        return None
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not parts:
        return None
    joined = "".join(e + n for e, n in parts)
    if joined != s:
        return None
    counts: Dict[str, int] = {}
    for elem, num in parts:
        counts[elem] = counts.get(elem, 0) + (int(num) if num else 1)
    return counts


def merge_canonical_formula(formula: str) -> str:
    counts = merge_parse_formula_to_counts(formula)
    if not counts:
        return msp_clean_text(formula).translate(SUBSCRIPT_MAP).replace(" ", "")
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


def merge_split_values(text: str) -> List[str]:
    s = msp_clean_text(text)
    if not s:
        return []
    return [msp_clean_text(x) for x in re.split(r"\s*;\s*|\s*,\s*", s) if msp_clean_text(x)]


def merge_unique_preserve_order(values: List[str]) -> List[str]:
    seen = set()
    out = []
    for v in values:
        vv = msp_clean_text(v)
        if not vv:
            continue
        key = vv.lower()
        if key not in seen:
            seen.add(key)
            out.append(vv)
    return out


def merge_is_peak_line(line: str) -> bool:
    return re.match(r"^\s*[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", line) is not None


def merge_parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
    if not merge_is_peak_line(line):
        return None
    parts = line.strip().split()
    if len(parts) < 2:
        return None
    try:
        return float(parts[0]), float(parts[1])
    except Exception:
        return None


def merge_effective_peak_metrics(peaks: List[Tuple[float, float]], min_mz: float = 50.0, min_rel_percent: float = 1.0) -> Tuple[int, float]:
    if not peaks:
        return 0, 0.0
    max_int = max((i for _, i in peaks), default=0.0)
    if max_int <= 0:
        return 0, 0.0
    count = 0
    total = 0.0
    for mz, inten in peaks:
        if mz >= min_mz and (inten / max_int * 100.0) >= min_rel_percent:
            count += 1
            total += max(0.0, inten)
    return count, total


def merge_enrich_record(rec: MSPMergeRecord) -> None:
    name = merge_get_header(rec.headers, ["Name", "Compound", "Identification"])
    formula = merge_get_header(rec.headers, ["Formula", "Molecular formula", "Molecular Formula"])
    rt = merge_get_header(rec.headers, ["RetentionTime", "RETENTIONTIME", "RT", "rt", "tR(min)"])
    rec.name_key = merge_normalize_name(name)
    rec.formula_key = merge_canonical_formula(formula)
    rec.rt_value = merge_to_float(rt, math.nan)
    rec.raw_peak_count = len(rec.peaks)
    rec.raw_intensity_sum = sum(max(0.0, inten) for _, inten in rec.peaks)
    rec.effective_peak_count, rec.effective_intensity_sum = merge_effective_peak_metrics(rec.peaks)


def merge_parse_msp_file(path: Path) -> List[MSPMergeRecord]:
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    records: List[MSPMergeRecord] = []
    headers: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    peak_lines: List[str] = []
    in_record = False
    record_index = 0

    def finish_record():
        nonlocal headers, peaks, peak_lines, in_record, record_index
        if not headers and not peaks:
            return
        record_index += 1
        rec = MSPMergeRecord(
            headers=dict(headers),
            peaks=list(peaks),
            peak_lines=list(peak_lines),
            source_file=path.name,
            source_path=str(path),
            record_index=record_index,
        )
        merge_enrich_record(rec)
        records.append(rec)
        headers = {}
        peaks = []
        peak_lines = []
        in_record = False

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        stripped = line.strip()
        if not stripped:
            if in_record:
                finish_record()
            continue
        if stripped.lower().startswith("name:") and (headers or peaks):
            finish_record()
        in_record = True
        if merge_is_peak_line(stripped):
            p = merge_parse_peak_line(stripped)
            if p is not None:
                peaks.append(p)
                peak_lines.append(stripped)
            continue
        if ":" in stripped:
            key, value = stripped.split(":", 1)
            key = msp_clean_text(key)
            if key:
                headers[key] = msp_clean_text(value)
    if headers or peaks:
        finish_record()
    return records


def merge_cluster_records_by_rt(records: List[MSPMergeRecord], rt_tol: float, merge_missing_rt: bool = False) -> List[List[MSPMergeRecord]]:
    numeric = [r for r in records if not math.isnan(r.rt_value)]
    missing = [r for r in records if math.isnan(r.rt_value)]
    clusters: List[List[MSPMergeRecord]] = []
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
            for rec in missing:
                clusters.append([rec])
    return clusters


def merge_select_best_record(cluster: List[MSPMergeRecord]) -> MSPMergeRecord:
    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_med = median(rt_values) if rt_values else math.nan

    def sort_key(r: MSPMergeRecord):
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


def merge_source_fields(cluster: List[MSPMergeRecord]) -> Tuple[str, str]:
    codes: List[str] = []
    latins_raw: List[str] = []
    for r in cluster:
        codes.extend(merge_split_values(merge_get_header(r.headers, ["candidate_herb_source_code", "HERBSOURCECODE", "HerbCode", "Source"])))
        latins_raw.extend(merge_split_values(merge_get_header(r.headers, ["candidate_herb_source_latin", "HERBSOURCELATIN", "SourceLatin"])))
    codes_unique = merge_unique_preserve_order(codes)
    latins: List[str] = []
    for code in codes_unique:
        mapped = MERGE_HERB_CODE_LATIN_MAP.get(code, "")
        if mapped:
            latins.append(mapped)
    for latin in latins_raw:
        if latin not in codes_unique:
            latins.append(latin)
    return "; ".join(codes_unique), "; ".join(merge_unique_preserve_order(latins))


def merge_structural_type(cluster: List[MSPMergeRecord]) -> str:
    vals: List[str] = []
    for r in cluster:
        vals.extend(merge_split_values(merge_get_header(r.headers, ["Structural_Type", "Structural type", "Class", "Type"])))
    return "; ".join(merge_unique_preserve_order(vals))


def merge_best_evidence_level(cluster: List[MSPMergeRecord]) -> str:
    nums = []
    raw_vals = []
    for r in cluster:
        val = merge_get_header(r.headers, ["Evidence_level", "EvidenceLevel", "Level"])
        if val:
            raw_vals.append(val)
        fval = merge_to_float(val, math.nan)
        if not math.isnan(fval):
            nums.append(fval)
    if nums:
        best = min(nums)
        return str(int(best)) if abs(best - int(best)) < 1e-9 else str(best)
    return raw_vals[0] if raw_vals else ""


def merge_choose_logp(cluster: List[MSPMergeRecord], best: MSPMergeRecord) -> str:
    best_val = merge_get_header(best.headers, ["LogP", "logP", "XLogP"])
    if msp_clean_text(best_val):
        return msp_clean_text(best_val)
    for r in cluster:
        val = merge_get_header(r.headers, ["LogP", "logP", "XLogP"])
        if msp_clean_text(val):
            return msp_clean_text(val)
    return ""


def merge_normalize_adduct(adduct: str) -> str:
    s = msp_clean_text(adduct).replace(" ", "")
    return s.replace("[M+FA-H]-", "[M+HCOO]-")


def merge_fmt_float(x: Any, decimals: int = 4) -> str:
    val = merge_to_float(x, math.nan)
    if math.isnan(val):
        return ""
    return f"{val:.{decimals}f}"


def merge_make_merged_record(cluster: List[MSPMergeRecord], best: MSPMergeRecord) -> MSPMergeRecord:
    headers = dict(best.headers)
    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_med = median(rt_values) if rt_values else math.nan
    source_code, source_latin = merge_source_fields(cluster)
    structural_type = merge_structural_type(cluster)

    merge_set_header(headers, "Name", merge_get_header(best.headers, ["Name", "Compound", "Identification"]))
    merge_set_header(headers, "Formula", merge_get_header(best.headers, ["Formula", "Molecular formula", "Molecular Formula"]))
    merge_set_header(headers, "PrecursorMZ", merge_get_header(best.headers, ["PrecursorMZ", "PEPMASS", "Precursor MZ"]))
    merge_set_header(headers, "Precursor_type", merge_normalize_adduct(merge_get_header(best.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"])))
    merge_set_header(headers, "RetentionTime", merge_fmt_float(rt_med, 4))
    evidence = merge_best_evidence_level(cluster)
    if evidence:
        merge_set_header(headers, "Evidence_level", evidence)
    logp = merge_choose_logp(cluster, best)
    if logp:
        merge_set_header(headers, "LogP", logp)
    if structural_type:
        merge_set_header(headers, "Structural_Type", structural_type)
    if source_code:
        merge_set_header(headers, "candidate_herb_source_code", source_code)
    if source_latin:
        merge_set_header(headers, "candidate_herb_source_latin", source_latin)

    merged = MSPMergeRecord(
        headers=headers,
        peaks=list(best.peaks),
        peak_lines=list(best.peak_lines),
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


def merge_report_row(cluster: List[MSPMergeRecord], best: MSPMergeRecord, merged_id: str, status: str) -> Dict[str, Any]:
    rt_values = [r.rt_value for r in cluster if not math.isnan(r.rt_value)]
    rt_min = min(rt_values) if rt_values else math.nan
    rt_max = max(rt_values) if rt_values else math.nan
    rt_med = median(rt_values) if rt_values else math.nan
    source_code, source_latin = merge_source_fields(cluster)
    source_files = merge_unique_preserve_order([r.source_file for r in cluster])
    record_ids = [f"{r.source_file}#record_{r.record_index}" for r in cluster]
    precursor_types = merge_unique_preserve_order([
        merge_normalize_adduct(merge_get_header(r.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"]))
        for r in cluster
    ])
    return {
        "Merged_ID": merged_id,
        "Merge_Status": status,
        "Name": merge_get_header(best.headers, ["Name", "Compound", "Identification"]),
        "Name_key": best.name_key,
        "Formula": merge_get_header(best.headers, ["Formula", "Molecular formula", "Molecular Formula"]),
        "Formula_key": best.formula_key,
        "Structural_Type": merge_structural_type(cluster),
        "RT_Median": merge_fmt_float(rt_med, 4),
        "RT_Min": merge_fmt_float(rt_min, 4),
        "RT_Max": merge_fmt_float(rt_max, 4),
        "Merged_Record_Count": len(cluster),
        "Merged_Source_Files": "; ".join(source_files),
        "Merged_Source_Record_IDs": "; ".join(record_ids),
        "Merged_Herb_Source_Code": source_code,
        "Merged_Herb_Source_Latin": source_latin,
        "Merged_Precursor_types_for_trace_only": "; ".join(precursor_types),
        "Best_Spectrum_Source_File": best.source_file,
        "Best_Spectrum_Record_Index": best.record_index,
        "Best_Record_RetentionTime": merge_fmt_float(best.rt_value, 4),
        "Best_Record_PrecursorMZ": merge_get_header(best.headers, ["PrecursorMZ", "PEPMASS", "Precursor MZ"]),
        "Best_Record_Precursor_type": merge_normalize_adduct(merge_get_header(best.headers, ["Precursor_type", "PrecursorType", "PRECURSORTYPE", "Adduct", "Adduct type"])),
        "Best_Effective_Peak_Count": best.effective_peak_count,
        "Best_Raw_Peak_Count": best.raw_peak_count,
        "Effective_Peak_Rule": "m/z >= 50 and relative intensity >= 1%",
    }


def merge_structural_type_sort_index(structural_type: str) -> int:
    order_map: Dict[str, int] = {}
    for i, item in enumerate(MERGE_STRUCTURAL_TYPE_ORDER):
        raw = msp_clean_text(item)
        norm = raw.replace(" ", "_").lower()
        compact = re.sub(r"[^a-z0-9]+", "", raw.lower())
        order_map[raw.lower()] = i
        order_map[norm] = i
        order_map[compact] = i
    tokens = merge_split_values(structural_type)
    if not tokens:
        return len(order_map) + 9999
    best = len(order_map) + 9999
    for token in tokens:
        raw = msp_clean_text(token)
        norm = raw.replace(" ", "_").lower()
        compact = re.sub(r"[^a-z0-9]+", "", raw.lower())
        best = min(best, order_map.get(raw.lower(), order_map.get(norm, order_map.get(compact, len(order_map) + 9999))))
    return best


def merge_record_sort_key(rec: MSPMergeRecord) -> Tuple[Any, ...]:
    st = merge_get_header(rec.headers, ["Structural_Type", "Structural type", "Class", "Type"])
    rt = merge_to_float(merge_get_header(rec.headers, ["RetentionTime", "RT", "rt", "tR(min)"]), math.nan)
    rt_key = rt if not math.isnan(rt) else float("inf")
    name = merge_get_header(rec.headers, ["Name", "Compound", "Identification"])
    formula = merge_get_header(rec.headers, ["Formula", "Molecular formula", "Molecular Formula"])
    return (merge_structural_type_sort_index(st), st.lower(), rt_key, merge_normalize_name(name), merge_canonical_formula(formula))


def merge_write_msp(records: List[MSPMergeRecord], out_file: str) -> None:
    preferred_order = [
        "Name", "Formula", "PrecursorMZ", "Precursor_type", "RetentionTime", "Evidence_level",
        "LogP", "Structural_Type", "candidate_herb_source_code", "candidate_herb_source_latin",
    ]
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    with open(out_file, "w", encoding="utf-8", newline="") as fw:
        for rec in records:
            headers = dict(rec.headers)
            peak_lines = [msp_clean_text(x) for x in rec.peak_lines if msp_clean_text(x)]
            if not peak_lines:
                peak_lines = [f"{mz:.6f}\t{inten:.6f}" for mz, inten in rec.peaks]
            merge_set_header(headers, "Num Peaks", str(len(peak_lines)))

            written = set()
            for key in preferred_order:
                val = merge_get_header(headers, [key])
                if val != "":
                    fw.write(f"{key}: {val}\n")
                    written.add(key.lower())
            for key, val in headers.items():
                kl = key.lower()
                if kl in written or kl == "num peaks":
                    continue
                if msp_clean_text(val):
                    fw.write(f"{key}: {val}\n")
            fw.write(f"Num Peaks: {len(peak_lines)}\n")
            for line in peak_lines:
                fw.write(f"{line}\n")
            fw.write("\n")


def merge_write_csv(rows: List[Dict[str, Any]], out_file: str) -> None:
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    if not rows:
        with open(out_file, "w", encoding="utf-8-sig") as fw:
            fw.write("")
        return
    fieldnames: List[str] = []
    for row in rows:
        for k in row.keys():
            if k not in fieldnames:
                fieldnames.append(k)
    with open(out_file, "w", encoding="utf-8-sig", newline="") as fw:
        writer = csv.DictWriter(fw, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def merge_formula_conflicts(records: List[MSPMergeRecord]) -> List[Dict[str, Any]]:
    by_name: Dict[str, List[MSPMergeRecord]] = {}
    for r in records:
        if r.name_key:
            by_name.setdefault(r.name_key, []).append(r)
    rows = []
    for name_key, group in by_name.items():
        formulas = merge_unique_preserve_order([r.formula_key for r in group if r.formula_key])
        if len(formulas) <= 1:
            continue
        names = merge_unique_preserve_order([merge_get_header(r.headers, ["Name", "Compound", "Identification"]) for r in group])
        rows.append({
            "Name_key": name_key,
            "Names": "; ".join(names),
            "Formula_Count": len(formulas),
            "Formulas": "; ".join(formulas),
            "Source_Records": "; ".join([f"{r.source_file}#record_{r.record_index}" for r in group]),
            "Note": "Same normalized Name has multiple Formula values; records are not merged across different Formula_key.",
        })
    return rows


def merge_write_summary(summary: Dict[str, Any], out_file: str) -> None:
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    lines = [
        "MSP library merge summary",
        "=" * 60,
        "",
        f"Input MSP file count: {summary.get('input_file_count', 0)}",
    ]
    for p in summary.get("input_files", []):
        lines.append(f"  - {p}")
    lines.extend([
        "",
        f"Raw MSP records: {summary.get('raw_record_count', 0)}",
        f"Usable records with Name + Formula: {summary.get('usable_record_count', 0)}",
        f"Skipped records missing Name or Formula: {summary.get('skipped_records_missing_name_or_formula', 0)}",
        f"Name + Formula groups: {summary.get('name_formula_group_count', 0)}",
        f"Final merged MSP records: {summary.get('merged_output_record_count', 0)}",
        f"Merged clusters (>1 record): {summary.get('merged_cluster_count', 0)}",
        f"Single-record clusters: {summary.get('single_cluster_count', 0)}",
        f"Name groups with Formula conflicts: {summary.get('formula_conflict_name_count', 0)}",
        "",
        "Key rules:",
        "  - Merge key: Name + Formula + RT cluster.",
        f"  - RT cluster tolerance: ±{summary.get('rt_merge_tol_min', 0.30)} min.",
        "  - Precursor_type is NOT used for merge grouping; it is retained only from the selected best spectrum.",
        "  - Best spectrum: maximum effective fragment count, where effective fragment means m/z >= 50 and relative intensity >= 1%.",
        "  - Final MSP keeps all MS/MS peaks from the selected best spectrum.",
        "  - Output sorting: Structural_Type -> RetentionTime -> Name -> Formula.",
    ])
    with open(out_file, "w", encoding="utf-8") as fw:
        fw.write("\n".join(lines))


def run_msp_merge_pipeline(input_msp_files: List[str], output_dir: str, rt_tol: float = 0.30) -> Dict[str, Any]:
    """Merge multiple single-herb MSP files into one integrated MSP library."""
    files = []
    seen = set()
    for item in input_msp_files:
        if not item:
            continue
        p = os.path.abspath(item)
        if p not in seen:
            seen.add(p)
            files.append(p)
    if not files:
        raise ValueError("Please select at least one MSP file for merging.")
    missing = [p for p in files if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError("Missing MSP files:\n" + "\n".join(missing))

    output_dir = os.path.abspath(output_dir)
    os.makedirs(output_dir, exist_ok=True)
    out_msp = os.path.join(output_dir, "integrated_merged_spectral_library.msp")
    out_report = os.path.join(output_dir, "merge_report.csv")
    out_conflict = os.path.join(output_dir, "name_formula_conflicts.csv")
    out_summary = os.path.join(output_dir, "merge_summary.txt")

    all_records: List[MSPMergeRecord] = []
    per_file_counts: Dict[str, int] = {}
    for p in files:
        recs = merge_parse_msp_file(Path(p))
        per_file_counts[os.path.basename(p)] = len(recs)
        all_records.extend(recs)

    usable_records = [r for r in all_records if r.name_key and r.formula_key]
    skipped_records = len(all_records) - len(usable_records)

    grouped: Dict[Tuple[str, str], List[MSPMergeRecord]] = {}
    for r in usable_records:
        grouped.setdefault((r.name_key, r.formula_key), []).append(r)

    merged_records: List[MSPMergeRecord] = []
    report_rows: List[Dict[str, Any]] = []
    counter = 0
    for key, records in sorted(grouped.items(), key=lambda x: (x[0][0], x[0][1])):
        clusters = merge_cluster_records_by_rt(records, rt_tol=rt_tol, merge_missing_rt=False)
        for cluster in clusters:
            counter += 1
            merged_id = f"M{counter:06d}"
            best = merge_select_best_record(cluster)
            status = "MERGED" if len(cluster) > 1 else "SINGLE"
            merged_records.append(merge_make_merged_record(cluster, best))
            report_rows.append(merge_report_row(cluster, best, merged_id, status))

    paired = list(zip(merged_records, report_rows))
    paired.sort(key=lambda x: merge_record_sort_key(x[0]))
    merged_records = []
    report_rows = []
    for i, (rec, row) in enumerate(paired, start=1):
        row = dict(row)
        row["Merged_ID"] = f"M{i:06d}"
        merged_records.append(rec)
        report_rows.append(row)

    conflict_rows = merge_formula_conflicts(usable_records)
    summary = {
        "input_file_count": len(files),
        "input_files": files,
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
    }

    merge_write_msp(merged_records, out_msp)
    merge_write_csv(report_rows, out_report)
    merge_write_csv(conflict_rows, out_conflict)
    merge_write_summary(summary, out_summary)

    summary.update({
        "output_msp": out_msp,
        "output_report": out_report,
        "output_conflict": out_conflict,
        "output_summary": out_summary,
    })
    return summary




# ============================================================
# Module 5 utilities: MSP-based prescription annotation
# - Prescription MS-DIAL Height table + optional prescription MGF
# - Integrated single-herb MSP library from Module 4
# - Herb-source constrained RT + theoretical adduct m/z + MS/MS cosine annotation
# ============================================================
ANN_HERB_NAME_TO_CODE_DEFAULT = {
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
    "Astragali Radix": "AR",
    "AR": "AR",
    "Saposhnikoviae Radix": "SR",
    "SR": "SR",
    "Atractylodis Macrocephalae Rhizoma": "AMR",
    "AMR": "AMR",
}

ANN_ATOMIC_MASS = {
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
ANN_ELECTRON = 0.000548579909
ANN_PROTON = 1.007276466621
ANN_H2O = 2 * ANN_ATOMIC_MASS["H"] + ANN_ATOMIC_MASS["O"]
ANN_NH4_PLUS = ANN_ATOMIC_MASS["N"] + 4 * ANN_ATOMIC_MASS["H"] - ANN_ELECTRON
ANN_NA_PLUS = ANN_ATOMIC_MASS["Na"] - ANN_ELECTRON
ANN_K_PLUS = ANN_ATOMIC_MASS["K"] - ANN_ELECTRON
ANN_FORMATE_ADDUCT = 44.998201
ANN_ACETATE_ADDUCT = 59.013851
ANN_ACN = 2 * ANN_ATOMIC_MASS["C"] + 3 * ANN_ATOMIC_MASS["H"] + ANN_ATOMIC_MASS["N"]
ANN_CL_MINUS = ANN_ATOMIC_MASS["Cl"] + ANN_ELECTRON

ANN_POSITIVE_THEORETICAL_ADDUCTS = [
    "[M]+", "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+",
    "[M+H-H2O]+", "[M+H-2H2O]+", "[M+H-3H2O]+",
    "[M+Na-H2O]+", "[M+Na-2H2O]+", "[M+K-H2O]+", "[M+NH4-H2O]+",
    "[M+2Na-H]+", "[M+Na+K-H]+", "[M+2K-H]+",
    "[M+ACN+H]+", "[M+ACN+Na]+",
    "[M+2H]2+", "[M+H+Na]2+", "[M+2Na]2+",
    "[2M+H]+", "[2M+Na]+", "[2M+K]+",
]

ANN_NEGATIVE_THEORETICAL_ADDUCTS = [
    "[M-H]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Cl]-",
    "[M-H-H2O]-", "[M-H-2H2O]-", "[M-2H]2-",
    "[2M-H]-", "[2M+HCOO]-", "[2M+CH3COO]-", "[2M+Cl]-",
]


def ann_is_empty(x: Any) -> bool:
    if x is None:
        return True
    try:
        if isinstance(x, float) and math.isnan(x):
            return True
    except Exception:
        pass
    s = str(x).strip()
    return s == "" or s.lower() in {"nan", "none", "null", "na"}


def ann_clean_text(x: Any, max_len: int = 3000) -> str:
    if ann_is_empty(x):
        return ""
    s = str(x).replace("\r", " ").replace("\n", " ").replace("\t", " ")
    s = re.sub(r"\s+", " ", s).strip()
    if len(s) > max_len:
        s = s[:max_len] + "..."
    return s


def ann_to_float(x: Any, default: float = np.nan) -> float:
    try:
        if ann_is_empty(x):
            return default
        s = str(x).strip().split()[0]
        return float(s)
    except Exception:
        return default


def ann_normalize_id(x: Any) -> str:
    if ann_is_empty(x):
        return ""
    s = str(x).strip()
    try:
        fval = float(s)
        if fval.is_integer():
            return str(int(fval))
    except Exception:
        pass
    return s


def ann_ppm_error(obs_mz: float, ref_mz: float) -> float:
    if math.isnan(obs_mz) or math.isnan(ref_mz) or ref_mz == 0:
        return np.nan
    return (obs_mz - ref_mz) / ref_mz * 1e6


def ann_round_or_blank(x: Any, ndigits: int = 6) -> Any:
    try:
        fval = float(x)
        if math.isnan(fval):
            return ""
        return round(fval, ndigits)
    except Exception:
        return x


def ann_find_col(columns: List[str], candidates: List[str], required: bool = True) -> Optional[str]:
    col_list = list(columns)
    for cand in candidates:
        if cand in col_list:
            return cand
    lower_map = {str(c).strip().lower(): c for c in col_list}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lower_map:
            return lower_map[key]

    def compact(s: str) -> str:
        return re.sub(r"[\s_\-()/]+", "", str(s).lower())

    compact_map = {compact(c): c for c in col_list}
    for cand in candidates:
        key = compact(cand)
        if key in compact_map:
            return compact_map[key]

    if required:
        raise KeyError(f"找不到必需列：{candidates}\n现有列：{col_list}")
    return None


def ann_parse_herb_rules(text: str) -> Dict[str, List[str]]:
    """
    Parse formula herb rules from user text.
    Supported formats:
        GX = TP, AMB
        GXB: TP, AMB, PRPCA
    """
    rules: Dict[str, List[str]] = {}
    for line in str(text).splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if "=" in s:
            name, herbs = s.split("=", 1)
        elif ":" in s:
            name, herbs = s.split(":", 1)
        else:
            continue
        formula_name = ann_clean_text(name)
        herb_list = split_user_columns(herbs)
        if formula_name and herb_list:
            rules[formula_name] = [h.strip().upper() for h in herb_list if h.strip()]
    if not rules:
        raise ValueError("复方组成规则为空或格式错误。示例：GX = TP, AMB")
    return rules


def ann_read_csv_rows(path: str) -> List[List[str]]:
    encodings = ["utf-8-sig", "utf-8", "gbk"]
    last_err = None
    for enc in encodings:
        try:
            with open(path, "r", encoding=enc, errors="strict", newline="") as f_:
                return list(csv.reader(f_))
        except Exception as e:
            last_err = e
    raise RuntimeError(f"CSV 读取失败：{path}; last_error={last_err}")


def ann_detect_height_header_row(rows: List[List[str]]) -> int:
    required = ["Alignment ID", "Average Rt(min)", "Average Mz", "MS/MS spectrum"]
    for i, row in enumerate(rows):
        row_set = {str(x).strip() for x in row}
        if all(r in row_set for r in required):
            return i
    for i, row in enumerate(rows):
        text = "\t".join(row).lower()
        if "alignment id" in text and "average mz" in text and "ms/ms spectrum" in text:
            return i
    raise ValueError("没有找到 MS-DIAL Height 表真正表头行。请确认包含 Alignment ID / Average Rt(min) / Average Mz / MS/MS spectrum。")


def ann_make_unique_headers(headers: List[str]) -> List[str]:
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


def ann_read_msdial_height_table(path: str, sample_cols: List[str], blank_cols: List[str]) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    if not path or not os.path.exists(path):
        raise FileNotFoundError(f"Height 表不存在：{path}")
    rows = ann_read_csv_rows(path)
    header_idx = ann_detect_height_header_row(rows)
    header = ann_make_unique_headers(rows[header_idx])

    data_rows = []
    for row in rows[header_idx + 1:]:
        if not any(str(x).strip() for x in row):
            continue
        if len(row) < len(header):
            row = row + [""] * (len(header) - len(row))
        elif len(row) > len(header):
            row = row[:len(header)]
        data_rows.append(row)
    df = pd.DataFrame(data_rows, columns=header)

    msms_col = ann_find_col(header, ["MS/MS spectrum", "MSMS spectrum", "MS2 spectrum"], required=True)
    msms_idx = header.index(msms_col)
    height_cols = [h for h in header[msms_idx + 1:] if h and not h.startswith("Unnamed_")]

    missing_sample = [c for c in sample_cols if c not in height_cols]
    missing_blank = [c for c in blank_cols if c not in height_cols]
    if missing_sample:
        raise ValueError(
            f"手动指定的复方/样本列在 Height 表中找不到：{missing_sample}\n"
            f"当前可用高度列为：{height_cols}"
        )
    if missing_blank:
        raise ValueError(
            f"手动指定的空白列在 Height 表中找不到：{missing_blank}\n"
            f"当前可用高度列为：{height_cols}"
        )
    if not sample_cols:
        raise ValueError("Sample columns 为空，请填写复方样本列，例如：GX, GXB, ZXG")
    if not blank_cols:
        raise ValueError("Blank columns 为空，请填写空白列，例如：Blank 或 Blank1, Blank2")

    for col in height_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    id_col = ann_find_col(list(df.columns), ["Alignment ID", "Peak ID", "ID"], required=True)
    rt_col = ann_find_col(list(df.columns), ["Average Rt(min)", "Average RT(min)", "Average Rt", "RT", "RetentionTime"], required=True)
    mz_col = ann_find_col(list(df.columns), ["Average Mz", "Average m/z", "PrecursorMZ", "Precursor MZ"], required=True)
    adduct_col = ann_find_col(list(df.columns), ["Adduct type", "Adduct", "Precursor_type"], required=False)

    df["_feature_id"] = df[id_col].apply(ann_normalize_id)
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
        "feature_count": len(df),
    }
    return df, info


def ann_parse_peak_line(line: str) -> Optional[Tuple[float, float]]:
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


def ann_split_msp_records(text: str) -> List[str]:
    records = []
    cur: List[str] = []
    for line in text.splitlines():
        if line.startswith("Name:") and cur:
            block = "\n".join(cur).strip()
            if block:
                records.append(block + "\n")
            cur = [line]
        else:
            cur.append(line)
    if cur:
        block = "\n".join(cur).strip()
        if block:
            records.append(block + "\n")
    return [r for r in records if re.search(r"^Name:", r, flags=re.M)]


def ann_parse_msp_block(block: str) -> Dict[str, Any]:
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    in_peaks = False
    for line in block.splitlines():
        s = line.strip()
        if not s:
            continue
        if in_peaks:
            p = ann_parse_peak_line(s)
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
            p = ann_parse_peak_line(s)
            if p is not None:
                peaks.append(p)
                in_peaks = True

    def first(keys: List[str]) -> str:
        for key in keys:
            for mk, mv in meta.items():
                if mk.strip().lower() == key.strip().lower() and not ann_is_empty(mv):
                    return str(mv).strip()
        return ""

    return {
        "Name": first(["Name"]),
        "Formula": first(["Formula", "FORMULA"]),
        "MSP_PrecursorMZ": ann_to_float(first(["PrecursorMZ", "Precursor_mz", "PEPMASS"]), np.nan),
        "MSP_Precursor_type": first(["Precursor_type", "Precursor Type", "PrecursorType", "Adduct"]),
        "RetentionTime": ann_to_float(first(["RetentionTime", "RETENTIONTIME", "RT", "RTINMINUTES"]), np.nan),
        "Evidence_level": first(["Evidence_level", "Evidence Level"]),
        "LogP": first(["LogP", "logP", "XLogP", "XLOGP", "MolLogP"]),
        "Structural_Type": first(["Structural_Type", "Structural Type", "Type"]),
        "candidate_herb_source_code": first(["candidate_herb_source_code", "Candidate_Herb_Source_Code", "Herb_Source_Code", "Source"]),
        "candidate_herb_source_latin": first(["candidate_herb_source_latin", "Candidate_Herb_Source_Latin", "Herb_Source_Latin", "Latin"]),
        "peaks": peaks,
        "raw_meta": meta,
    }


def ann_load_msp_library(path: str) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    if not path or not os.path.exists(path):
        raise FileNotFoundError(f"MSP 文件不存在：{path}")
    with open(path, "r", encoding="utf-8", errors="ignore") as f_:
        text = f_.read()
    blocks = ann_split_msp_records(text)
    records = []
    for i, block in enumerate(blocks, start=1):
        rec = ann_parse_msp_block(block)
        rec["msp_record_index"] = i
        records.append(rec)
    df = pd.DataFrame(records)
    before = len(df)
    if df.empty:
        return df, {"msp_library_file": path, "msp_records_raw": len(blocks), "msp_records_valid_formula_rt_msms": 0, "msp_records_dropped": len(blocks)}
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


def ann_extract_mgf_feature_id(meta: Dict[str, str], fallback: Optional[int] = None) -> str:
    title = ""
    for k, v in meta.items():
        if k.upper() == "TITLE":
            title = v
            break
    title_fields = parse_title_fields(title)
    if "PEAKID" in title_fields:
        sid = ann_normalize_id(title_fields["PEAKID"])
        if sid:
            return sid
    for key in ["PEAKID", "SCANS", "SCAN", "FEATURE_ID", "FEATUREID", "ALIGNMENTID", "ALIGNMENT ID"]:
        for k, v in meta.items():
            if k.upper().replace(" ", "") == key.upper().replace(" ", ""):
                sid = ann_normalize_id(v)
                if sid:
                    return sid
    if "ID" in title_fields:
        sid = ann_normalize_id(title_fields["ID"])
        if sid:
            return sid
    if fallback is not None:
        return str(fallback)
    return ""


def ann_parse_mgf_file(path: str) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, Any]]:
    if not path or not os.path.exists(path):
        return {}, {"mgf_file": str(path or ""), "mgf_loaded": False, "mgf_spectrum_count": 0, "mgf_spectrum_with_feature_id_count": 0}

    spectra_by_id: Dict[str, Dict[str, Any]] = {}
    spectra_all = []
    in_block = False
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    block_i = 0

    with open(path, "r", encoding="utf-8", errors="ignore") as f_:
        for line in f_:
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
                    feature_id = ann_extract_mgf_feature_id(meta, fallback=block_i)
                    pepmass = ann_to_float(meta.get("PEPMASS", meta.get("PRECURSORMZ", np.nan)), np.nan)
                    rt = np.nan
                    if "RTINMINUTES" in meta:
                        rt = ann_to_float(meta.get("RTINMINUTES"), np.nan)
                    elif "RTINSECONDS" in meta:
                        rt = ann_to_float(meta.get("RTINSECONDS"), np.nan) / 60.0
                    elif "RT" in meta:
                        rt = ann_to_float(meta.get("RT"), np.nan)
                    spec = {"feature_id": feature_id, "pepmass": pepmass, "rt": rt, "title": meta.get("TITLE", ""), "meta": dict(meta), "peaks": peaks}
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
                p = ann_parse_peak_line(s)
                if p is not None:
                    peaks.append(p)

    info = {"mgf_file": str(path), "mgf_loaded": True, "mgf_spectrum_count": len(spectra_all), "mgf_spectrum_with_feature_id_count": len(spectra_by_id)}
    return spectra_by_id, info


def ann_parse_height_msms_spectrum_cell(cell: Any) -> List[Tuple[float, float]]:
    if ann_is_empty(cell):
        return []
    s = str(cell).strip()
    peaks: List[Tuple[float, float]] = []
    for m in re.finditer(r"([0-9]+(?:\.[0-9]+)?)\s*[:;,]\s*([0-9]+(?:\.[0-9]+)?)", s):
        mz = ann_to_float(m.group(1), np.nan)
        inten = ann_to_float(m.group(2), np.nan)
        if not math.isnan(mz) and not math.isnan(inten) and inten > 0:
            peaks.append((mz, inten))
    if peaks:
        return peaks
    nums = re.findall(r"[0-9]+(?:\.[0-9]+)?", s)
    if len(nums) >= 2 and len(nums) % 2 == 0:
        for i in range(0, len(nums), 2):
            mz = ann_to_float(nums[i], np.nan)
            inten = ann_to_float(nums[i + 1], np.nan)
            if not math.isnan(mz) and not math.isnan(inten) and inten > 0:
                peaks.append((mz, inten))
    return peaks


def ann_get_experimental_peaks_for_feature(row: pd.Series, spectra_by_id: Dict[str, Dict[str, Any]], msms_col: str) -> Tuple[List[Tuple[float, float]], str]:
    fid = ann_normalize_id(row.get("_feature_id", ""))
    if fid and fid in spectra_by_id:
        peaks = spectra_by_id[fid].get("peaks", [])
        if peaks:
            return peaks, "MGF_by_PeakID"
    peaks2 = ann_parse_height_msms_spectrum_cell(row.get(msms_col, ""))
    if peaks2:
        return peaks2, "Height_MS/MS_spectrum_column"
    return [], "no_experimental_msms"


def ann_normalize_formula(formula: str) -> str:
    sub_map = str.maketrans({"₀":"0", "₁":"1", "₂":"2", "₃":"3", "₄":"4", "₅":"5", "₆":"6", "₇":"7", "₈":"8", "₉":"9"})
    s = ann_clean_text(formula, 500).translate(sub_map)
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"[+\-]+$", "", s)
    return s


def ann_parse_formula(formula: str) -> Dict[str, int]:
    s = ann_normalize_formula(formula)
    if not s:
        return {}
    counts: Dict[str, int] = {}
    pattern = re.compile(r"([A-Z][a-z]?)([0-9]*)")
    for m in pattern.finditer(s):
        elem = m.group(1)
        num = int(m.group(2)) if m.group(2) else 1
        counts[elem] = counts.get(elem, 0) + num
    return counts


def ann_neutral_mass_from_formula(formula: str) -> float:
    counts = ann_parse_formula(formula)
    if not counts:
        return np.nan
    mass = 0.0
    for elem, n in counts.items():
        if elem not in ANN_ATOMIC_MASS:
            return np.nan
        mass += ANN_ATOMIC_MASS[elem] * n
    return mass


def ann_theoretical_mz_from_formula_adduct(formula: str, adduct: str) -> float:
    m = ann_neutral_mass_from_formula(formula)
    if math.isnan(m):
        return np.nan
    a = str(adduct).strip()
    if a == "[M]+": return m - ANN_ELECTRON
    if a == "[M+H]+": return m + ANN_PROTON
    if a == "[M+Na]+": return m + ANN_NA_PLUS
    if a == "[M+K]+": return m + ANN_K_PLUS
    if a == "[M+NH4]+": return m + ANN_NH4_PLUS
    if a == "[M+H-H2O]+": return m + ANN_PROTON - ANN_H2O
    if a == "[M+H-2H2O]+": return m + ANN_PROTON - 2 * ANN_H2O
    if a == "[M+H-3H2O]+": return m + ANN_PROTON - 3 * ANN_H2O
    if a == "[M+Na-H2O]+": return m + ANN_NA_PLUS - ANN_H2O
    if a == "[M+Na-2H2O]+": return m + ANN_NA_PLUS - 2 * ANN_H2O
    if a == "[M+K-H2O]+": return m + ANN_K_PLUS - ANN_H2O
    if a == "[M+NH4-H2O]+": return m + ANN_NH4_PLUS - ANN_H2O
    if a == "[M+2Na-H]+": return m + 2 * ANN_NA_PLUS - ANN_PROTON
    if a == "[M+Na+K-H]+": return m + ANN_NA_PLUS + ANN_K_PLUS - ANN_PROTON
    if a == "[M+2K-H]+": return m + 2 * ANN_K_PLUS - ANN_PROTON
    if a == "[M+ACN+H]+": return m + ANN_ACN + ANN_PROTON
    if a == "[M+ACN+Na]+": return m + ANN_ACN + ANN_NA_PLUS
    if a == "[M+2H]2+": return (m + 2 * ANN_PROTON) / 2.0
    if a == "[M+H+Na]2+": return (m + ANN_PROTON + ANN_NA_PLUS) / 2.0
    if a == "[M+2Na]2+": return (m + 2 * ANN_NA_PLUS) / 2.0
    if a == "[2M+H]+": return 2 * m + ANN_PROTON
    if a == "[2M+Na]+": return 2 * m + ANN_NA_PLUS
    if a == "[2M+K]+": return 2 * m + ANN_K_PLUS
    if a == "[M-H]-": return m - ANN_PROTON
    if a == "[M+HCOO]-": return m + ANN_FORMATE_ADDUCT
    if a == "[M+CH3COO]-": return m + ANN_ACETATE_ADDUCT
    if a == "[M+Cl]-": return m + ANN_CL_MINUS
    if a == "[M-H-H2O]-": return m - ANN_PROTON - ANN_H2O
    if a == "[M-H-2H2O]-": return m - ANN_PROTON - 2 * ANN_H2O
    if a == "[M-2H]2-": return (m - 2 * ANN_PROTON) / 2.0
    if a == "[2M-H]-": return 2 * m - ANN_PROTON
    if a == "[2M+HCOO]-": return 2 * m + ANN_FORMATE_ADDUCT
    if a == "[2M+CH3COO]-": return 2 * m + ANN_ACETATE_ADDUCT
    if a == "[2M+Cl]-": return 2 * m + ANN_CL_MINUS
    return np.nan


def ann_get_adducts_for_mode(mode: str) -> List[str]:
    mode = str(mode).strip().lower()
    if mode in {"positive", "pos", "+"}:
        return list(ANN_POSITIVE_THEORETICAL_ADDUCTS)
    if mode in {"negative", "neg", "-"}:
        return list(ANN_NEGATIVE_THEORETICAL_ADDUCTS)
    if mode in {"both", "all", "+-"}:
        return list(ANN_POSITIVE_THEORETICAL_ADDUCTS) + list(ANN_NEGATIVE_THEORETICAL_ADDUCTS)
    raise ValueError("Ion mode 只能是 positive、negative 或 both。")


def ann_preprocess_peaks(peaks: List[Tuple[float, float]], precursor_mz: float, config: Dict[str, Any]) -> List[Tuple[float, float]]:
    if not peaks:
        return []
    cleaned: List[Tuple[float, float]] = []
    for mz, inten in peaks:
        mz = ann_to_float(mz, np.nan)
        inten = ann_to_float(inten, np.nan)
        if math.isnan(mz) or math.isnan(inten) or inten <= 0:
            continue
        if config.get("REMOVE_PRECURSOR_PEAK", False) and not math.isnan(precursor_mz):
            if abs(mz - precursor_mz) <= float(config.get("REMOVE_PRECURSOR_WINDOW_DA", 1.5)):
                continue
        if config.get("DROP_FRAGMENTS_ABOVE_PRECURSOR", False) and not math.isnan(precursor_mz):
            if mz > precursor_mz + float(config.get("FRAGMENT_ABOVE_PRECURSOR_MARGIN_DA", 1.0)):
                continue
        cleaned.append((mz, inten))
    if not cleaned:
        return []
    max_i = max(i for _, i in cleaned)
    min_rel = float(config.get("MIN_RELATIVE_INTENSITY_PERCENT", 0.0)) / 100.0
    if min_rel > 0:
        cleaned = [(mz, inten) for mz, inten in cleaned if inten / max_i >= min_rel]
    top_n = config.get("MAX_FRAGMENT_PEAKS", 100)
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
        raise ValueError(f"未知 INTENSITY_TRANSFORM: {transform}")
    norm = math.sqrt(sum(i * i for _, i in cleaned))
    if norm <= 0:
        return []
    cleaned = [(mz, inten / norm) for mz, inten in cleaned]
    cleaned.sort(key=lambda x: x[0])
    return cleaned


def ann_greedy_direct_cosine(query_peaks: List[Tuple[float, float]], ref_peaks: List[Tuple[float, float]], tolerance_da: float) -> Tuple[float, int, str]:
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
    used_q, used_r = set(), set()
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


def ann_greedy_modified_cosine(query_peaks: List[Tuple[float, float]], ref_peaks: List[Tuple[float, float]], tolerance_da: float, precursor_shift: float) -> Tuple[float, int, str]:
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
                diff = diff_direct if diff_direct <= diff_shifted else diff_shifted
                candidate_pairs.append((qint * rint, diff, qi, ri, qmz, rmz))
    if not candidate_pairs:
        return 0.0, 0, ""
    candidate_pairs.sort(key=lambda x: (-x[0], x[1]))
    used_q, used_r = set(), set()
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


def ann_normalize_herb_code_token(x: Any, mapping: Dict[str, str]) -> str:
    s = ann_clean_text(x, 300)
    if not s:
        return ""
    for k, v in mapping.items():
        if s == k:
            return str(v).strip().upper()
    s_upper = s.upper().strip()
    s_compact = re.sub(r"[\s_\-;/,|（）()\[\]{}\.]+", "", s_upper)
    for k, v in mapping.items():
        k_upper = str(k).upper().strip()
        k_compact = re.sub(r"[\s_\-;/,|（）()\[\]{}\.]+", "", k_upper)
        if s_upper == k_upper or s_compact == k_compact:
            return str(v).strip().upper()
        if k_upper and k_upper in s_upper:
            return str(v).strip().upper()
        if k_compact and k_compact in s_compact:
            return str(v).strip().upper()
    if re.fullmatch(r"[A-Z0-9]+", s_upper):
        return s_upper
    return s_upper


def ann_split_herb_source_codes(x: Any, mapping: Dict[str, str]) -> List[str]:
    s = ann_clean_text(x, 3000)
    if not s:
        return []
    parts = re.split(r"[;|/,]+", s)
    out, seen = [], set()
    for part in parts:
        code = ann_normalize_herb_code_token(part, mapping)
        if code and code not in seen:
            out.append(code)
            seen.add(code)
    return out


def ann_prefilter_msp_by_formula_herbs(msp_df: pd.DataFrame, herb_rules: Dict[str, List[str]], mapping: Dict[str, str]) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    all_herbs = set()
    for herbs in herb_rules.values():
        for h in herbs:
            all_herbs.add(ann_normalize_herb_code_token(h, mapping))
    keep_mask = []
    source_code_list = []
    for _, row in msp_df.iterrows():
        codes = ann_split_herb_source_codes(row.get("candidate_herb_source_code", ""), mapping)
        source_code_list.append(codes)
        keep_mask.append(bool(set(codes) & all_herbs))
    out = msp_df.copy()
    out["_source_codes"] = source_code_list
    before = len(out)
    out = out[keep_mask].copy().reset_index(drop=True)
    return out, {"msp_records_before_herb_prefilter": before, "msp_records_after_herb_prefilter": len(out), "formula_herb_union": ";".join(sorted(all_herbs))}


def ann_compute_blank_mean(row: pd.Series, blank_cols: List[str]) -> float:
    vals = []
    for c in blank_cols:
        if c in row.index:
            v = ann_to_float(row.get(c), np.nan)
            if not math.isnan(v):
                vals.append(v)
    return float(np.mean(vals)) if vals else 0.0


def ann_compute_abundance_positive(row: pd.Series, active_prescriptions: List[str], blank_cols: List[str], fold: float = 1.0) -> List[str]:
    blank_mean = ann_compute_blank_mean(row, blank_cols)
    positive = []
    for p in active_prescriptions:
        if p not in row.index:
            continue
        v = ann_to_float(row.get(p), np.nan)
        if not math.isnan(v) and v > blank_mean * fold:
            positive.append(p)
    return positive


def ann_trace_source_by_prescription(source_codes: List[str], active_prescriptions: List[str], herb_rules: Dict[str, List[str]], mapping: Dict[str, str]) -> Dict[str, str]:
    source_set = set(source_codes)
    out = {}
    for p in active_prescriptions:
        allowed = [ann_normalize_herb_code_token(h, mapping) for h in herb_rules.get(p, [])]
        matched = [h for h in allowed if h in source_set]
        out[f"{p}_matched_herbs"] = "; ".join(matched)
    return out


def ann_build_rt_index(msp_df: pd.DataFrame) -> Tuple[pd.DataFrame, List[float]]:
    df = msp_df.sort_values("RetentionTime").reset_index(drop=True).copy()
    return df, df["RetentionTime"].astype(float).tolist()


def ann_candidate_rt_slice(sorted_msp: pd.DataFrame, rt_values: List[float], feature_rt: float, rt_tol: float) -> pd.DataFrame:
    from bisect import bisect_left, bisect_right
    if math.isnan(feature_rt):
        return sorted_msp.iloc[0:0]
    left = bisect_left(rt_values, feature_rt - rt_tol)
    right = bisect_right(rt_values, feature_rt + rt_tol)
    if right <= left:
        return sorted_msp.iloc[0:0]
    return sorted_msp.iloc[left:right]


def ann_match_features(height_df: pd.DataFrame, height_info: Dict[str, Any], msp_df: pd.DataFrame, spectra_by_id: Dict[str, Dict[str, Any]], config: Dict[str, Any]) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    herb_rules = config["FORMULA_HERB_SOURCE_RULES"]
    mapping = config.get("HERB_NAME_TO_CODE", ANN_HERB_NAME_TO_CODE_DEFAULT)
    active_prescriptions = [p for p in herb_rules.keys() if p in height_info.get("sample_columns", [])] or list(herb_rules.keys())
    blank_cols = height_info.get("blank_columns", [])
    msms_col = height_info["msms_spectrum_col"]
    sorted_msp, rt_values = ann_build_rt_index(msp_df)
    rt_tol = float(config["RT_TOL_MIN"])
    mz_tol_ppm = float(config["MZ_TOL_PPM"])
    frag_tol = float(config["FRAGMENT_TOL_DA"])
    cos_th = float(config["MODIFIED_COSINE_THRESHOLD"])
    ndigits = int(config.get("ROUND_DIGITS", 6))
    adducts = ann_get_adducts_for_mode(config.get("ION_MODE", "positive"))

    final_rows: List[Dict[str, Any]] = []
    debug_rows: List[Dict[str, Any]] = []
    counters = {
        "features_total": len(height_df), "features_with_exp_msms": 0,
        "rt_candidate_pairs": 0, "ms1_candidate_pairs": 0, "ppm_candidate_pairs": 0,
        "msms_pass_pairs": 0, "rt_pass_features": 0, "ms1_pass_features": 0,
        "msms_pass_features": 0, "final_output_features": 0, "final_output_rows": 0,
    }
    rt_pass_feature_ids, ms1_pass_feature_ids, msms_pass_feature_ids, final_output_feature_ids = set(), set(), set(), set()
    mz_cache: Dict[Tuple[str, str], float] = {}

    for _, frow in height_df.iterrows():
        fid = ann_normalize_id(frow.get("_feature_id", ""))
        feature_rt = ann_to_float(frow.get("_feature_rt"), np.nan)
        feature_mz = ann_to_float(frow.get("_feature_mz"), np.nan)
        if not fid or math.isnan(feature_rt) or math.isnan(feature_mz):
            continue
        exp_peaks_raw, exp_source = ann_get_experimental_peaks_for_feature(frow, spectra_by_id, msms_col)
        if exp_peaks_raw:
            counters["features_with_exp_msms"] += 1
        abundance_positive = ann_compute_abundance_positive(frow, active_prescriptions, blank_cols, fold=float(config.get("ABUNDANCE_FOLD_OVER_BLANK", 1.0)))
        rt_cands = ann_candidate_rt_slice(sorted_msp, rt_values, feature_rt, rt_tol)
        if rt_cands.empty:
            continue
        counters["rt_candidate_pairs"] += len(rt_cands)
        rt_pass_feature_ids.add(fid)
        q_peaks = ann_preprocess_peaks(exp_peaks_raw, feature_mz, config) if exp_peaks_raw else []

        for _, cand in rt_cands.iterrows():
            formula = ann_clean_text(cand.get("Formula", ""), 500)
            if not formula:
                continue
            cand_rt = ann_to_float(cand.get("RetentionTime"), np.nan)
            rt_err = feature_rt - cand_rt if not math.isnan(cand_rt) else np.nan
            best = None
            for adduct in adducts:
                key = (formula, adduct)
                theo_mz = mz_cache.get(key)
                if theo_mz is None:
                    theo_mz = ann_theoretical_mz_from_formula_adduct(formula, adduct)
                    mz_cache[key] = theo_mz
                if math.isnan(theo_mz):
                    continue
                ppm = ann_ppm_error(feature_mz, theo_mz)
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
            counters["ppm_candidate_pairs"] += 1
            ms1_pass_feature_ids.add(fid)

            lib_peaks_raw = cand.get("peaks", [])
            lib_precursor = ann_to_float(cand.get("MSP_PrecursorMZ"), np.nan)
            if math.isnan(lib_precursor):
                lib_precursor = theoretical_mz
            precursor_shift = feature_mz - lib_precursor if not math.isnan(lib_precursor) else 0.0
            r_peaks = ann_preprocess_peaks(lib_peaks_raw, lib_precursor, config)
            direct_cos, direct_matched_count, direct_matched_fragments = ann_greedy_direct_cosine(q_peaks, r_peaks, frag_tol)
            modified_cos, modified_matched_count, matched_fragments = ann_greedy_modified_cosine(q_peaks, r_peaks, frag_tol, precursor_shift)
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
                source_codes = ann_split_herb_source_codes(cand.get("candidate_herb_source_code", ""), mapping)
            trace_cols = ann_trace_source_by_prescription(source_codes, active_prescriptions, herb_rules, mapping)
            source_compatible = [p for p in active_prescriptions if ann_clean_text(trace_cols.get(f"{p}_matched_herbs", ""))]
            final_prescription = [p for p in active_prescriptions if (p in abundance_positive and p in source_compatible)]

            base_out = {
                "Alignment ID": fid,
                "RetentionTime": ann_round_or_blank(feature_rt, ndigits),
                "matched_theoretical_adduct": matched_adduct,
                "theoretical_mz": ann_round_or_blank(theoretical_mz, ndigits),
                "PrecursorMZ": ann_round_or_blank(feature_mz, ndigits),
                "Formula": formula,
                "mz_error_ppm": ann_round_or_blank(signed_ppm, ndigits),
                "Name": ann_clean_text(cand.get("Name", ""), 1000),
                "Evidence_level": ann_clean_text(cand.get("Evidence_level", ""), 100),
                "LogP": ann_clean_text(cand.get("LogP", ""), 100),
                "Structural_Type": ann_clean_text(cand.get("Structural_Type", ""), 300),
                "candidate_herb_source_code": ann_clean_text(cand.get("candidate_herb_source_code", ""), 1000),
                "candidate_herb_source_latin": ann_clean_text(cand.get("candidate_herb_source_latin", ""), 2000),
                "modified_cosine": ann_round_or_blank(modified_cos, ndigits),
                "direct_cosine": ann_round_or_blank(direct_cos, ndigits),
                "experimental_msms_source": exp_source,
                "matched_fragments": matched_fragments,
            }
            base_out.update(trace_cols)
            base_out["final_prescription"] = "; ".join(final_prescription)

            debug_out = dict(base_out)
            debug_out.update({
                "rt_error_min": ann_round_or_blank(rt_err, ndigits),
                "modified_matched_peaks": modified_matched_count,
                "direct_matched_peaks": direct_matched_count,
                "precursor_shift_for_modified_cosine": ann_round_or_blank(precursor_shift, ndigits),
                "direct_matched_fragments": direct_matched_fragments,
                "MSMS_score_status": msms_score_status,
                "MSMS_match_status": msms_score_status,
                "abundance_positive_prescriptions": "; ".join(abundance_positive),
                "source_compatible_prescriptions": "; ".join(source_compatible),
                "MSP_Precursor_type": ann_clean_text(cand.get("MSP_Precursor_type", ""), 100),
                "MSP_PrecursorMZ": ann_round_or_blank(cand.get("MSP_PrecursorMZ", np.nan), ndigits),
                "MSP_RetentionTime": ann_round_or_blank(cand.get("RetentionTime", np.nan), ndigits),
                "msp_record_index": cand.get("msp_record_index", ""),
            })
            debug_rows.append(debug_out)

            final_output_level = str(config.get("FINAL_OUTPUT_LEVEL", "ms1_all")).lower().strip()
            include_in_final = msms_pass if final_output_level in {"msms", "msms_pass", "ms2", "ms2_pass"} else True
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

    dynamic_cols = [f"{p}_matched_herbs" for p in active_prescriptions]
    final_cols = [
        "Alignment ID", "RetentionTime", "matched_theoretical_adduct", "theoretical_mz", "PrecursorMZ",
        "Formula", "mz_error_ppm", "Name", "Evidence_level", "LogP", "Structural_Type",
        "candidate_herb_source_code", "candidate_herb_source_latin", "modified_cosine", "direct_cosine",
        "experimental_msms_source", "matched_fragments",
    ] + dynamic_cols + ["final_prescription"]
    for c in final_cols:
        if c not in final_df.columns:
            final_df[c] = ""
    final_df = final_df[final_cols]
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


def ann_write_outputs(final_df: pd.DataFrame, debug_df: pd.DataFrame, report_info: Dict[str, Any], output_dir: str, write_xlsx: bool = True, write_debug: bool = True) -> Dict[str, str]:
    os.makedirs(output_dir, exist_ok=True)
    final_csv = os.path.join(output_dir, "prescription_annotation_results.csv")
    final_df.to_csv(final_csv, index=False, encoding="utf-8-sig")
    paths = {"final_csv": final_csv}
    if write_xlsx:
        final_xlsx = os.path.join(output_dir, "prescription_annotation_results.xlsx")
        try:
            final_df.to_excel(final_xlsx, index=False)
            paths["final_xlsx"] = final_xlsx
        except Exception as e:
            report_info["xlsx_write_warning"] = f"XLSX 写出失败，可能缺少 openpyxl：{e}"
    if write_debug:
        debug_csv = os.path.join(output_dir, "all_candidate_matches.csv")
        debug_df.to_csv(debug_csv, index=False, encoding="utf-8-sig")
        paths["debug_csv"] = debug_csv
    report_txt = os.path.join(output_dir, "annotation_run_report.txt")
    with open(report_txt, "w", encoding="utf-8") as f_:
        f_.write("Prescription MGF-MSP direct annotation run report\n")
        f_.write("=" * 70 + "\n")
        for k, v in report_info.items():
            f_.write(f"{k}: {v}\n")
    paths["report_txt"] = report_txt
    return paths


def run_prescription_annotation_pipeline(
    height_table_file: str,
    experimental_mgf_file: str,
    msp_library_file: str,
    output_dir: str,
    sample_columns: List[str],
    blank_columns: List[str],
    herb_rules_text: str,
    ion_mode: str = "positive",
    rt_tol_min: float = 0.50,
    mz_tol_ppm: float = 20.0,
    fragment_tol_da: float = 0.05,
    modified_cosine_threshold: float = 0.70,
    final_output_level: str = "ms1_all",
    filter_final_by_prescription_positive: bool = False,
) -> Dict[str, Any]:
    """Run Module 5 prescription annotation workflow."""
    t0 = time.time()
    herb_rules = ann_parse_herb_rules(herb_rules_text)
    config = {
        "FORMULA_HERB_SOURCE_RULES": herb_rules,
        "HERB_NAME_TO_CODE": ANN_HERB_NAME_TO_CODE_DEFAULT,
        "RT_TOL_MIN": float(rt_tol_min),
        "MZ_TOL_PPM": float(mz_tol_ppm),
        "FRAGMENT_TOL_DA": float(fragment_tol_da),
        "MODIFIED_COSINE_THRESHOLD": float(modified_cosine_threshold),
        "MIN_RELATIVE_INTENSITY_PERCENT": 0.0,
        "MAX_FRAGMENT_PEAKS": 100,
        "INTENSITY_TRANSFORM": "sqrt",
        "REMOVE_PRECURSOR_PEAK": False,
        "REMOVE_PRECURSOR_WINDOW_DA": 1.5,
        "DROP_FRAGMENTS_ABOVE_PRECURSOR": False,
        "FRAGMENT_ABOVE_PRECURSOR_MARGIN_DA": 1.0,
        "ION_MODE": ion_mode,
        "ABUNDANCE_FOLD_OVER_BLANK": 1.0,
        "FINAL_OUTPUT_LEVEL": final_output_level,
        "FILTER_FINAL_BY_PRESCRIPTION_POSITIVE": bool(filter_final_by_prescription_positive),
        "ROUND_DIGITS": 6,
    }

    height_df, height_info = ann_read_msdial_height_table(height_table_file, sample_columns, blank_columns)
    spectra_by_id, mgf_info = ann_parse_mgf_file(experimental_mgf_file)
    msp_df, msp_info = ann_load_msp_library(msp_library_file)
    msp_filtered, herb_filter_info = ann_prefilter_msp_by_formula_herbs(msp_df, herb_rules, ANN_HERB_NAME_TO_CODE_DEFAULT)
    final_df, debug_df, match_info = ann_match_features(height_df, height_info, msp_filtered, spectra_by_id, config)

    report_info: Dict[str, Any] = {}
    report_info.update(height_info)
    report_info.update(mgf_info)
    report_info.update(msp_info)
    report_info.update(herb_filter_info)
    report_info.update(match_info)
    report_info["RT_TOL_MIN"] = config["RT_TOL_MIN"]
    report_info["MZ_TOL_PPM"] = config["MZ_TOL_PPM"]
    report_info["FRAGMENT_TOL_DA"] = config["FRAGMENT_TOL_DA"]
    report_info["MODIFIED_COSINE_THRESHOLD"] = config["MODIFIED_COSINE_THRESHOLD"]
    report_info["MIN_MATCHED_FRAGMENT_PEAKS"] = "disabled"
    report_info["FINAL_OUTPUT_LEVEL"] = config["FINAL_OUTPUT_LEVEL"]
    report_info["FILTER_FINAL_BY_PRESCRIPTION_POSITIVE"] = config["FILTER_FINAL_BY_PRESCRIPTION_POSITIVE"]
    report_info["ION_MODE"] = config["ION_MODE"]
    report_info["POSITIVE_THEORETICAL_ADDUCTS"] = ";".join(ANN_POSITIVE_THEORETICAL_ADDUCTS)
    report_info["NEGATIVE_THEORETICAL_ADDUCTS"] = ";".join(ANN_NEGATIVE_THEORETICAL_ADDUCTS)
    report_info["elapsed_seconds"] = round(time.time() - t0, 3)

    paths = ann_write_outputs(final_df, debug_df, report_info, output_dir=output_dir, write_xlsx=True, write_debug=True)

    return {
        "summary": report_info,
        "paths": paths,
        "final_rows": len(final_df),
        "debug_rows": len(debug_df),
        "output_dir": output_dir,
    }

# ============================================================
# 1) Data structures and core engine (original algorithmic logic preserved)
# ============================================================
@dataclass
class MS2Spectrum:
    scans: int
    pepmass: float
    mslevel: int
    charge: str
    rtinminutes: float
    ion: str
    peaks: List[Tuple[float, float]]


class Engines:
    @staticmethod
    def parse_mgf_to_dataclass(file_path: str) -> List[MS2Spectrum]:
        """
        Parse MGF to MS2Spectrum dataclasses.

        Compatibility:
        - MS-DIAL 4.0: SCANS / PEPMASS / RTINMINUTES
        - MS-DIAL 5.0: TITLE contains ID / MZ / RT / PEAKID
        """
        spectra: List[MS2Spectrum] = []

        with open(file_path, "r", encoding="utf-8", errors="ignore") as f_:
            lines = f_.readlines()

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
                scan_id = get_mgf_id_from_params(current_params, fallback_id=len(spectra) + 1)

                spectra.append(
                    MS2Spectrum(
                        scans=scan_id if scan_id is not None else len(spectra) + 1,
                        pepmass=get_pepmass_from_params(current_params),
                        mslevel=safe_int(current_params.get("MSLEVEL", "2"), default=2),
                        charge=current_params.get("CHARGE", ""),
                        rtinminutes=get_rt_from_params(current_params),
                        ion=current_params.get("ION", ""),
                        peaks=current_peaks,
                    )
                )

            elif "=" in line:
                k, v = line.split("=", 1)
                current_params[k.strip().upper()] = v.strip()

            else:
                # MS-DIAL 5.0 may include lines such as "Num Peaks: 47"; ignore them.
                parts = line.split()
                if len(parts) == 2:
                    try:
                        mz, inten = map(float, parts)
                        current_peaks.append((mz, inten))
                    except Exception:
                        pass

        return spectra

    @staticmethod
    def extract_spectra_matchms(mgf_path: str):
        """
        Extract spectra for MatchMS.

        Updated to use the same MS-DIAL 4/5 ID extraction logic, so the Network
        module can also accept targeted_network_input.mgf generated by Module 2.
        """
        spectra_list, scan_ids = [], []

        with open(mgf_path, "r", encoding="utf-8", errors="ignore") as f_:
            lines = f_.readlines()

        mz_vals: List[float] = []
        intensities: List[float] = []
        metadata: Dict[str, str] = {}
        recording = False

        for line in lines:
            line = line.strip()

            if line == "BEGIN IONS":
                mz_vals, intensities, metadata, recording = [], [], {}, True

            elif line == "END IONS":
                if mz_vals:
                    scan_id = get_mgf_id_from_params({str(k).upper(): str(v) for k, v in metadata.items()},
                                                     fallback_id=len(spectra_list) + 1)
                    if scan_id is not None:
                        metadata["scans"] = str(scan_id)
                        metadata["SCANS"] = str(scan_id)
                        spec = MatchmsSpectrum(
                            mz=np.array(mz_vals, dtype=float),
                            intensities=np.array(intensities, dtype=float),
                            metadata=metadata
                        )
                        spectra_list.append(spec)
                        scan_ids.append(str(scan_id))
                recording = False

            elif recording:
                if "=" in line:
                    key, val = line.split("=", 1)
                    key, val = key.strip(), val.strip()
                    metadata[key] = val
                    metadata[key.upper()] = val
                else:
                    parts = line.split()
                    if len(parts) == 2:
                        try:
                            mz_vals.append(float(parts[0]))
                            intensities.append(float(parts[1]))
                        except Exception:
                            continue

        return spectra_list, scan_ids

    @staticmethod
    def count_equal_ions(spec1, spec2, tol: float):
        count = 0
        mz2 = spec2.mz
        used = [False] * len(mz2)
        for v1 in spec1.mz:
            for idx, v2 in enumerate(mz2):
                if not used[idx] and abs(v1 - v2) <= tol:
                    count += 1
                    used[idx] = True
                    break
        return count


# ============================================================
# 2) UI components: Card / Summary / Sidebar Item
# ============================================================
class Card(ctk.CTkFrame):
    def __init__(self, master, palette: dict, title: str, subtitle: str = ""):
        super().__init__(
            master,
            fg_color=palette["card_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        self.palette = palette
        self.grid_columnconfigure(0, weight=1)

        header = ctk.CTkFrame(self, fg_color="transparent")
        header.grid(row=0, column=0, sticky="ew", padx=18, pady=(16, 6))
        header.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(header, text=title, font=f(15, "bold"), text_color=palette["text"]).grid(
            row=0, column=0, sticky="w"
        )
        if subtitle:
            ctk.CTkLabel(header, text=subtitle, font=f(11), text_color=palette["muted"]).grid(
                row=1, column=0, sticky="w", pady=(4, 0)
            )


class SummaryCard(ctk.CTkFrame):
    def __init__(self, master, palette: dict, title: str = "Run Summary"):
        super().__init__(
            master,
            fg_color=palette["card2_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        self.palette = palette
        self.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(self, text=title, font=f(14, "bold"), text_color=palette["text"]).grid(
            row=0, column=0, sticky="w", padx=18, pady=(14, 6)
        )
        self.body = ctk.CTkFrame(self, fg_color="transparent")
        self.body.grid(row=1, column=0, sticky="ew", padx=18, pady=(0, 14))
        self.body.grid_columnconfigure(1, weight=1)

        self._rows = 0

    def clear(self):
        for w in self.body.winfo_children():
            w.destroy()
        self._rows = 0

    def add(self, k: str, v: str):
        ctk.CTkLabel(self.body, text=k, font=f(11, "bold"), text_color=self.palette["muted"]).grid(
            row=self._rows, column=0, sticky="w", pady=4
        )
        ctk.CTkLabel(self.body, text=v, font=f(11), text_color=self.palette["text"]).grid(
            row=self._rows, column=1, sticky="w", pady=4
        )
        self._rows += 1


class SidebarItem(ctk.CTkFrame):
    def __init__(self, master, palette: dict, text: str, command):
        super().__init__(master, fg_color="transparent", corner_radius=12)
        self.palette = palette
        self.command = command
        self.grid_columnconfigure(1, weight=1)

        self.ind = ctk.CTkFrame(self, width=4, height=28, fg_color="transparent", corner_radius=4)
        self.ind.grid(row=0, column=0, sticky="nsw", padx=(6, 10), pady=6)

        self.btn = ctk.CTkButton(
            self,
            text=text,
            command=self.command,
            height=40,
            corner_radius=12,
            fg_color="transparent",
            hover_color=palette["primary_soft"],
            text_color=palette["text"],
            font=f(12, "bold"),
            anchor="w",
        )
        self.btn.grid(row=0, column=1, sticky="ew", padx=(0, 10), pady=6)

    def set_active(self, active: bool):
        if active:
            self.ind.configure(fg_color=self.palette["primary"])
            self.btn.configure(fg_color=self.palette["primary_soft"])
        else:
            self.ind.configure(fg_color="transparent")
            self.btn.configure(fg_color="transparent")


# ============================================================
# ✅ NEW: Network UI (A+C)
# ============================================================
class KPIChip(ctk.CTkFrame):
    def __init__(self, master, palette: dict, label: str, value: str = "—"):
        super().__init__(
            master,
            fg_color=palette["card2_bg"],
            corner_radius=14,
            border_width=1,
            border_color=palette["stroke"],
        )
        self.palette = palette
        self.grid_columnconfigure(0, weight=1)

        self.lbl_value = ctk.CTkLabel(self, text=value, font=f(16, "bold"), text_color=palette["text"])
        self.lbl_value.grid(row=0, column=0, sticky="w", padx=12, pady=(10, 0))

        self.lbl_label = ctk.CTkLabel(self, text=label, font=f(11), text_color=palette["muted"])
        self.lbl_label.grid(row=1, column=0, sticky="w", padx=12, pady=(4, 10))

    def set_value(self, v: str):
        self.lbl_value.configure(text=v)



class NetworkSummaryPanel(ctk.CTkFrame):
    """
    Network summary panel for Pure MFTMN.

    The previous redundancy distribution chart is replaced by a ModifiedCosine
    score-distribution chart. The visual layout remains consistent with the
    workstation style: KPI chips + chart + details + export row.
    """
    def __init__(self, master, palette: dict):
        super().__init__(
            master,
            fg_color=palette["card_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        self.palette = palette
        self.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(self, text="Run Summary (Pure MFTMN)", font=f(15, "bold"), text_color=palette["text"]).grid(
            row=0, column=0, sticky="w", padx=18, pady=(14, 8)
        )

        # KPI row
        kpi_row = ctk.CTkFrame(self, fg_color="transparent")
        kpi_row.grid(row=1, column=0, sticky="ew", padx=18)
        for i in range(4):
            kpi_row.grid_columnconfigure(i, weight=1)

        self.kpi_spectra = KPIChip(kpi_row, palette, "Spectra loaded")
        self.kpi_edges = KPIChip(kpi_row, palette, "Edges exported")
        self.kpi_nodes = KPIChip(kpi_row, palette, "Total nodes")
        self.kpi_runtime = KPIChip(kpi_row, palette, "Runtime")

        self.kpi_spectra.grid(row=0, column=0, sticky="ew", padx=(0, 10))
        self.kpi_edges.grid(row=0, column=1, sticky="ew", padx=10)
        self.kpi_nodes.grid(row=0, column=2, sticky="ew", padx=10)
        self.kpi_runtime.grid(row=0, column=3, sticky="ew", padx=(10, 0))

        # Chart + details container
        mid = ctk.CTkFrame(self, fg_color="transparent")
        mid.grid(row=2, column=0, sticky="nsew", padx=18, pady=(12, 12))
        mid.grid_columnconfigure(0, weight=1)
        mid.grid_columnconfigure(1, weight=1)

        # ModifiedCosine score distribution chart card
        chart_card = ctk.CTkFrame(
            mid,
            fg_color=palette["card2_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        chart_card.grid(row=0, column=0, sticky="nsew", padx=(0, 10))
        chart_card.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(chart_card, text="ModifiedCosine score distribution", font=f(13, "bold"), text_color=palette["text"]).grid(
            row=0, column=0, sticky="w", padx=14, pady=(12, 2)
        )
        ctk.CTkLabel(chart_card, text="Counts of ID-matched spectrum pairs above score cutoffs.", font=f(11), text_color=palette["muted"]).grid(
            row=1, column=0, sticky="w", padx=14, pady=(0, 10)
        )

        self._chart_host = ctk.CTkFrame(chart_card, fg_color="transparent")
        self._chart_host.grid(row=2, column=0, sticky="nsew", padx=10, pady=(0, 14))
        self._chart_canvas: Optional[FigureCanvasTkAgg] = None
        self._chart_fig: Optional[Figure] = None

        # Details table card
        details_card = ctk.CTkFrame(
            mid,
            fg_color=palette["card2_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        details_card.grid(row=0, column=1, sticky="nsew", padx=(10, 0))
        details_card.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(details_card, text="Details", font=f(13, "bold"), text_color=palette["text"]).grid(
            row=0, column=0, sticky="w", padx=14, pady=(12, 8)
        )
        self.details = SummaryCard(details_card, palette, title="")
        self.details.configure(fg_color="transparent", border_width=0)
        self.details.grid(row=1, column=0, sticky="nsew", padx=0, pady=(0, 0))

        # Export row
        export = ctk.CTkFrame(
            self,
            fg_color=palette["card2_bg"],
            corner_radius=18,
            border_width=1,
            border_color=palette["stroke"],
        )
        export.grid(row=3, column=0, sticky="ew", padx=18, pady=(0, 16))
        export.grid_columnconfigure(1, weight=1)

        ctk.CTkLabel(export, text="Export folder", font=f(11, "bold"), text_color=palette["muted"]).grid(
            row=0, column=0, sticky="w", padx=14, pady=(12, 6)
        )
        self.lbl_export_dir = ctk.CTkLabel(export, text="—", font=f(11), text_color=palette["text"])
        self.lbl_export_dir.grid(row=0, column=1, sticky="w", padx=(0, 10), pady=(12, 6))

        self.btn_open_dir = ctk.CTkButton(
            export,
            text="Open folder",
            height=34,
            corner_radius=12,
            fg_color=palette["primary"],
            hover_color=palette["primary_hover"],
            font=f(11, "bold"),
            command=lambda: open_in_file_manager(self._export_dir or ""),
        )
        self.btn_open_dir.grid(row=0, column=2, sticky="e", padx=14, pady=(10, 6))
        self.btn_open_dir.configure(state="disabled")
        self._export_dir: Optional[str] = None

        # initial chart
        self.update_score_distribution_chart({"≥0.1": 0, "≥0.2": 0, "≥0.3": 0, "≥0.5": 0, "≥0.7": 0})

    def set_export_dir(self, d: Optional[str]):
        self._export_dir = d
        if d:
            self.lbl_export_dir.configure(text=d)
            self.btn_open_dir.configure(state="normal")
        else:
            self.lbl_export_dir.configure(text="—")
            self.btn_open_dir.configure(state="disabled")

    def set_kpis(self, spectra: str, edges: str, nodes: str, runtime: str):
        self.kpi_spectra.set_value(spectra)
        self.kpi_edges.set_value(edges)
        self.kpi_nodes.set_value(nodes)
        self.kpi_runtime.set_value(runtime)

    def set_details(self, summary_dict: Dict[str, str]):
        self.details.clear()
        for k, v in summary_dict.items():
            self.details.add(k, v)

    def update_score_distribution_chart(self, counts: Dict[str, int]):
        for w in self._chart_host.winfo_children():
            w.destroy()
        self._chart_canvas = None
        self._chart_fig = None

        labels = ["≥0.1", "≥0.2", "≥0.3", "≥0.5", "≥0.7"]
        vals = [int(counts.get(label, 0)) for label in labels]

        fig = Figure(figsize=(3.8, 1.7), dpi=120)
        ax = fig.add_subplot(111)

        bg = self.palette["card2_bg"]
        fig.patch.set_facecolor(bg)
        ax.set_facecolor(bg)

        ax.bar(labels, vals, color=self.palette["primary"])
        ax.set_ylabel("Pairs", fontsize=9, color=self.palette["muted"])
        ax.tick_params(axis="x", labelsize=9, colors=self.palette["text"])
        ax.tick_params(axis="y", labelsize=9, colors=self.palette["muted"])

        for spine in ax.spines.values():
            spine.set_color(self.palette["stroke"])

        ax.grid(axis="y", alpha=0.2)
        fig.tight_layout(pad=1)

        canvas = FigureCanvasTkAgg(fig, master=self._chart_host)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)

        self._chart_canvas = canvas
        self._chart_fig = fig

    # Backward-compatible alias so old restore calls do not break if present.
    def update_redundancy_chart(self, counts: Dict[int, int]):
        if counts and all(isinstance(k, int) for k in counts.keys()):
            labels = {"≥0.1": 0, "≥0.2": 0, "≥0.3": 0, "≥0.5": 0, "≥0.7": 0}
            self.update_score_distribution_chart(labels)
        else:
            self.update_score_distribution_chart(counts)  # type: ignore[arg-type]


# ============================================================
# 3) Main application: manuscript-friendly UI + three-module algorithms unchanged
# ============================================================
class TCMWorkstation(ctk.CTk):
    def __init__(self):
        super().__init__()

        # --------- State (preserved when rebuilding the UI after theme switching) ---------
        self.theme_mode = "Light"   # Default manuscript screenshot mode: Light
        self.active_tab = "MDF"

        self.mdf_theory_path: Optional[str] = None
        self.mdf_actual_path: Optional[str] = None

        # MDF parameters. These values are kept when switching Light/Dark themes.
        self.mdf_header_row = "auto"       # auto or 4 for classic MS-DIAL exports
        self.mdf_mz_column = "Average Mz"  # use auto if your file uses another m/z column name
        self.mdf_blank_columns = "KB"
        self.mdf_sample_columns = "houpo"
        self.mdf_blank_fold_change = "5.0"
        self.mdf_min_sample_intensity = "0.0"
        self.mdf_boundary_tolerance = "25.0"
        self.mdf_last_export_dir: Optional[str] = None

        # Module 2 inputs:
        # 1) MDF-filtered feature table from Module 1
        # 2) raw MS-DIAL MS2 MGF exported from MS-DIAL 4.0 or 5.0
        self.ref_feature_csv_path: str = ""
        self.ref_raw_mgf_path: str = ""
        self.ref_mgf_path: str = ""  # legacy alias; mirrors ref_raw_mgf_path

        self.net_mgf_path: str = ""
        self.net_csv_path: str = ""

        # Module 4 inputs: MSP library builder and merger
        self.msp_mgf_path: str = ""
        self.msp_csv_path: str = ""
        self.msp_last_export_dir: Optional[str] = None

        # Merge multiple single-herb MSP libraries into one integrated MSP library.
        self.msp_merge_files: List[str] = []
        self.msp_merge_rt_tol = "0.30"
        self.msp_merge_last_export_dir: Optional[str] = None

        # Module 5 inputs: MSP-based prescription annotation
        self.ann_height_table_path: str = ""
        self.ann_mgf_path: str = ""  # optional; if absent, Height table MS/MS spectrum is used
        self.ann_msp_library_path: str = ""
        self.ann_sample_columns: str = "GX, GXB, ZXG"
        self.ann_blank_columns: str = "Blank"
        self.ann_herb_rules_text: str = "GX = TP, AMB\nGXB = TP, AMB, PRPCA\nZXG = AFI, AMB, CR, MO, TP"
        self.ann_ion_mode: str = "positive"
        self.ann_rt_tol: str = "0.50"
        self.ann_mz_ppm: str = "20.0"
        self.ann_frag_tol: str = "0.05"
        self.ann_modcos: str = "0.70"
        self.ann_final_output_level: str = "ms1_all"
        self.ann_filter_final_positive: bool = False
        self.ann_last_export_dir: Optional[str] = None

        self.ref_enable_dif = True
        self.ref_enable_nlf = True
        self.ref_logic = "OR"
        self.ref_tol_dif = "0.01"
        self.ref_tol_nlf = "0.015"
        self.ref_int_pct = 10
        self.ref_dif_text = "153.0185\n167.0210"
        self.ref_nlf_text = "162.0528\n176.0321"

        self.net_cos = 0.70          # ModifiedCosine threshold
        self.net_modcos_tol = "0.01"  # fragment tolerance for ModifiedCosine
        self.net_sim = 0.95          # legacy value kept for backward compatibility; not used in Pure MFTMN

        # last summaries
        self.summary_mdf = {}
        self.summary_ref = {}
        self.summary_net = {}
        self.summary_msp = {}          # single-herb MSP build summary
        self.summary_msp_merge = {}    # merged MSP summary
        self.summary_ann = {}          # prescription annotation summary

        # MDF figures state
        self.mdf_figures: Dict[str, Figure] = {}
        self.mdf_active_fig_key: str = "Fig 1"
        self.mdf_result_view: str = "Figures"

        # mpl canvas widgets
        self._mdf_canvas = None

        # network persistent state (A+C)
        self.net_last_export_dir: Optional[str] = None
        self.net_last_score_counts: Dict[str, int] = {"≥0.1": 0, "≥0.2": 0, "≥0.3": 0, "≥0.5": 0, "≥0.7": 0}
        self.net_last_kpis: Dict[str, str] = {"spectra": "—", "edges": "—", "nodes": "—", "runtime": "—"}
        self.msp_last_kpis: Dict[str, str] = {"csv": "—", "mgf": "—", "matched": "—", "runtime": "—"}
        self.msp_merge_last_kpis: Dict[str, str] = {"files": "—", "raw": "—", "merged": "—", "runtime": "—"}
        self.ann_last_kpis: Dict[str, str] = {"features": "—", "msp": "—", "rows": "—", "runtime": "—"}

        self._build_ui()

    @property
    def P(self):
        return PALETTES[self.theme_mode]

    def _set_ctk_appearance(self):
        ctk.set_appearance_mode(self.theme_mode)

    def _build_ui(self):
        self._set_ctk_appearance()
        self.title("TCM-MFTMN Automated Workstation")
        self.geometry("1320x860")
        self.minsize(1180, 720)
        self.configure(fg_color=self.P["app_bg"])

        # Clear and rebuild (supports theme switching)
        for w in self.winfo_children():
            w.destroy()

        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)

        # Sidebar
        self.sidebar = ctk.CTkFrame(self, width=260, fg_color=self.P["panel_bg"], corner_radius=0)
        self.sidebar.grid(row=0, column=0, sticky="nsew")
        self.sidebar.grid_rowconfigure(20, weight=1)

        brand = ctk.CTkFrame(self.sidebar, fg_color="transparent")
        brand.grid(row=0, column=0, sticky="ew", padx=18, pady=(18, 10))
        ctk.CTkLabel(brand, text="TCM-MFTMN", font=f(20, "bold"), text_color=self.P["text"]).pack(anchor="w")
        ctk.CTkLabel(brand, text="Paper-ready UI (Light/Dark)", font=f(11), text_color=self.P["muted"]).pack(
            anchor="w", pady=(2, 0)
        )

        ctk.CTkLabel(self.sidebar, text="WORKFLOW", font=f(11, "bold"), text_color=self.P["muted"]).grid(
            row=1, column=0, sticky="w", padx=18, pady=(12, 6)
        )

        self.nav_items = {}
        self.nav_items["MDF"] = SidebarItem(self.sidebar, self.P, "1  MDF Filtering", lambda: self.switch_tab("MDF"))
        self.nav_items["MDF"].grid(row=2, column=0, sticky="ew", padx=10)

        self.nav_items["REFINE"] = SidebarItem(
            self.sidebar, self.P, "2  MDF-guided DIF/NLF", lambda: self.switch_tab("REFINE")
        )
        self.nav_items["REFINE"].grid(row=3, column=0, sticky="ew", padx=10)

        self.nav_items["NETWORK"] = SidebarItem(
            self.sidebar, self.P, "3  Targeted Molecular Networking", lambda: self.switch_tab("NETWORK")
        )
        self.nav_items["NETWORK"].grid(row=4, column=0, sticky="ew", padx=10)

        self.nav_items["MSP"] = SidebarItem(
            self.sidebar, self.P, "4  MSP Library Builder", lambda: self.switch_tab("MSP")
        )
        self.nav_items["MSP"].grid(row=5, column=0, sticky="ew", padx=10)

        self.nav_items["ANNOTATE"] = SidebarItem(
            self.sidebar, self.P, "5  Prescription Annotation", lambda: self.switch_tab("ANNOTATE")
        )
        self.nav_items["ANNOTATE"].grid(row=6, column=0, sticky="ew", padx=10)

        # Status block
        self.status_box = ctk.CTkFrame(
            self.sidebar,
            fg_color=self.P["card2_bg"],
            corner_radius=18,
            border_width=1,
            border_color=self.P["stroke"],
        )
        self.status_box.grid(row=21, column=0, sticky="ew", padx=12, pady=12)
        self.status_dot = ctk.CTkLabel(
            self.status_box, text="● READY", font=f(12, "bold"), text_color=self.P["good"]
        )
        self.status_dot.pack(anchor="w", padx=14, pady=(12, 0))
        self.status_txt = ctk.CTkLabel(
            self.status_box,
            text="Optimized for journal figure screenshots.",
            font=f(11),
            text_color=self.P["muted"],
        )
        self.status_txt.pack(anchor="w", padx=14, pady=(6, 12))

        # Main
        self.main = ctk.CTkFrame(self, fg_color="transparent")
        self.main.grid(row=0, column=1, sticky="nsew", padx=16, pady=16)
        self.main.grid_columnconfigure(0, weight=1)
        self.main.grid_rowconfigure(1, weight=1)

        # Top bar
        self.topbar = ctk.CTkFrame(
            self.main,
            fg_color=self.P["panel_bg"],
            corner_radius=18,
            border_width=1,
            border_color=self.P["stroke"],
        )
        self.topbar.grid(row=0, column=0, sticky="ew", pady=(0, 12))
        self.topbar.grid_columnconfigure(0, weight=1)

        self.lbl_title = ctk.CTkLabel(self.topbar, text="", font=f(18, "bold"), text_color=self.P["text"])
        self.lbl_title.grid(row=0, column=0, sticky="w", padx=18, pady=(14, 0))
        self.lbl_desc = ctk.CTkLabel(self.topbar, text="", font=f(12), text_color=self.P["muted"])
        self.lbl_desc.grid(row=1, column=0, sticky="w", padx=18, pady=(6, 14))

        # Theme toggle
        right = ctk.CTkFrame(self.topbar, fg_color="transparent")
        right.grid(row=0, column=1, rowspan=2, sticky="e", padx=14)
        ctk.CTkLabel(right, text="Theme", font=f(11, "bold"), text_color=self.P["muted"]).pack(
            anchor="e", pady=(14, 4)
        )
        self.theme_btn = ctk.CTkSegmentedButton(right, values=["Light", "Dark"], command=self.set_theme)
        self.theme_btn.set(self.theme_mode)
        self.theme_btn.pack(anchor="e", pady=(0, 14))

        # Pages container
        self.pages = ctk.CTkFrame(self.main, fg_color="transparent")
        self.pages.grid(row=1, column=0, sticky="nsew")
        self.pages.grid_columnconfigure(0, weight=1)
        self.pages.grid_rowconfigure(0, weight=1)

        self.frames = {}
        self._build_page_mdf()
        self._build_page_refine()
        self._build_page_network()
        self._build_page_msp()
        self._build_page_annotation()

        self.switch_tab(self.active_tab)
        self._restore_summaries()

        # restore MDF view
        if self.mdf_figures:
            if hasattr(self, "seg_mdf_fig"):
                self.seg_mdf_fig.set(self.mdf_active_fig_key)
            if hasattr(self, "seg_mdf_view"):
                self.seg_mdf_view.set(self.mdf_result_view)
            self._mdf_set_view(self.mdf_result_view)
            self._mdf_render_current_fig()

    def _restore_summaries(self):
        if self.summary_mdf and hasattr(self, "mdf_summary"):
            self.mdf_summary.clear()
            for k, v in self.summary_mdf.items():
                self.mdf_summary.add(k, v)

        if self.summary_ref and hasattr(self, "ref_summary"):
            self.ref_summary.clear()
            for k, v in self.summary_ref.items():
                self.ref_summary.add(k, v)

        if hasattr(self, "net_summary_panel"):
            if self.summary_net:
                self.net_summary_panel.set_details(self.summary_net)
            self.net_summary_panel.set_export_dir(self.net_last_export_dir)
            self.net_summary_panel.update_score_distribution_chart(self.net_last_score_counts)
            self.net_summary_panel.set_kpis(
                self.net_last_kpis.get("spectra", "—"),
                self.net_last_kpis.get("edges", "—"),
                self.net_last_kpis.get("nodes", "—"),
                self.net_last_kpis.get("runtime", "—"),
            )

        if self.summary_msp and hasattr(self, "msp_build_summary"):
            self.msp_build_summary.clear()
            for k, v in self.summary_msp.items():
                self.msp_build_summary.add(k, v)
            if hasattr(self, "btn_msp_build_open_out"):
                self.btn_msp_build_open_out.configure(state="normal" if self.msp_last_export_dir else "disabled")

        if self.summary_msp_merge and hasattr(self, "msp_merge_summary"):
            self.msp_merge_summary.clear()
            for k, v in self.summary_msp_merge.items():
                self.msp_merge_summary.add(k, v)
            if hasattr(self, "btn_msp_merge_open_out"):
                self.btn_msp_merge_open_out.configure(state="normal" if self.msp_merge_last_export_dir else "disabled")

        if self.summary_ann and hasattr(self, "ann_summary"):
            self.ann_summary.clear()
            for k, v in self.summary_ann.items():
                self.ann_summary.add(k, v)
            if hasattr(self, "btn_ann_open_out"):
                self.btn_ann_open_out.configure(state="normal" if self.ann_last_export_dir else "disabled")

    def set_theme(self, mode: str):
        if mode not in ("Light", "Dark"):
            return
        self.theme_mode = mode
        self._build_ui()

    def set_status(self, text: str, level: str = "good"):
        color = self.P["good"] if level == "good" else self.P["warn"] if level == "warn" else self.P["bad"]
        self.status_dot.configure(text=f"● {text}", text_color=color)

    def switch_tab(self, tab: str):
        self.active_tab = tab
        for k, it in self.nav_items.items():
            it.set_active(k == tab)
        for f_ in self.frames.values():
            f_.grid_remove()
        self.frames[tab].grid(row=0, column=0, sticky="nsew")

        if tab == "MDF":
            self.lbl_title.configure(text="MDF Filtering (Closed-region loss space)")
            self.lbl_desc.configure(
                text="MS-DIAL detected table → manual blank/sample filtering → ConvexHull MDF region; export blank-filtered and final CSV."
            )
        elif tab == "REFINE":
            self.lbl_title.configure(text="MDF-guided DIF / NLF Refinement")
            self.lbl_desc.configure(
                text="MDF-filtered features + raw MS-DIAL MS2 MGF → MS-DIAL 4/5-compatible DIF/NLF filtering → network-ready CSV and MGF."
            )
        elif tab == "NETWORK":
            self.lbl_title.configure(text="Targeted Molecular Networking")
            self.lbl_desc.configure(
                text="Pure MFTMN: ModifiedCosine-based MS/MS similarity network; no sample-response redundancy tagging."
            )
        elif tab == "MSP":
            self.lbl_title.configure(text="MSP Library Builder")
            self.lbl_desc.configure(
                text="Build single-herb MSP from MGF + annotated nodes, then merge multiple MSP libraries into an integrated spectral library."
            )
        else:
            self.lbl_title.configure(text="MSP-based Prescription Annotation")
            self.lbl_desc.configure(
                text="Prescription Height table + optional MS/MS MGF + integrated single-herb MSP library → automated annotation and herb-source tracing."
            )

    # ============================================================
    # MDF PAGE
    # ============================================================
    def _build_page_mdf(self):
        page = ctk.CTkFrame(self.pages, fg_color="transparent")
        page.grid_columnconfigure((0, 1), weight=1)
        page.grid_rowconfigure(2, weight=1)  # Results panel gets most of the vertical space
        self.frames["MDF"] = page

        # ------------------------- Inputs -------------------------
        inputs = Card(
            page,
            self.P,
            "Inputs",
            "Select theoretical MDF window CSV and MS-DIAL detected/alignment CSV.",
        )
        inputs.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, 8))
        inputs.grid_columnconfigure((0, 1), weight=1)

        c1 = ctk.CTkFrame(inputs, fg_color="transparent")
        c1.grid(row=1, column=0, sticky="ew", padx=18, pady=(2, 10))
        c1.grid_columnconfigure(1, weight=1)
        btn1 = ctk.CTkButton(
            c1,
            text="Choose MDF Window CSV",
            height=34,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.mdf_choose_theory,
        )
        btn1.grid(row=0, column=0, sticky="w")

        self.mdf_lbl_theory = ctk.CTkLabel(c1, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.mdf_lbl_theory.grid(row=0, column=1, sticky="w", padx=(12, 0))

        self.mdf_meta_theory = ctk.CTkLabel(c1, text="", font=f(11), text_color=self.P["muted"])
        self.mdf_meta_theory.grid(row=1, column=1, sticky="w", padx=(12, 0), pady=(3, 0))

        c2 = ctk.CTkFrame(inputs, fg_color="transparent")
        c2.grid(row=1, column=1, sticky="ew", padx=18, pady=(2, 10))
        c2.grid_columnconfigure(1, weight=1)
        btn2 = ctk.CTkButton(
            c2,
            text="Choose MS-DIAL Detected CSV",
            height=34,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.mdf_choose_actual,
        )
        btn2.grid(row=0, column=0, sticky="w")

        self.mdf_lbl_actual = ctk.CTkLabel(c2, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.mdf_lbl_actual.grid(row=0, column=1, sticky="w", padx=(12, 0))

        self.mdf_meta_actual = ctk.CTkLabel(c2, text="", font=f(11), text_color=self.P["muted"])
        self.mdf_meta_actual.grid(row=1, column=1, sticky="w", padx=(12, 0), pady=(3, 0))

        # ------------------------- Compact Parameters + Run -------------------------
        params = Card(
            page,
            self.P,
            "Parameters",
            "Manual blank/sample columns are recommended; multiple columns can be separated by comma, semicolon, or newline.",
        )
        params.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(0, 8))
        for i in range(4):
            params.grid_columnconfigure(i, weight=1)

        def add_entry(row: int, col: int, label: str, default: str, width: int = 150):
            box = ctk.CTkFrame(params, fg_color="transparent")
            box.grid(row=row, column=col, sticky="ew", padx=14, pady=(2, 6))
            box.grid_columnconfigure(0, weight=1)
            ctk.CTkLabel(box, text=label, font=f(10, "bold"), text_color=self.P["muted"]).grid(
                row=0, column=0, sticky="w", pady=(0, 2)
            )
            ent = ctk.CTkEntry(box, width=width, height=30)
            ent.insert(0, default)
            ent.grid(row=1, column=0, sticky="ew")
            return ent

        self.ent_mdf_header_row = add_entry(1, 0, "Header row", self.mdf_header_row)
        self.ent_mdf_mz_col = add_entry(1, 1, "m/z column", self.mdf_mz_column)
        self.ent_mdf_blank_cols = add_entry(1, 2, "Blank columns", self.mdf_blank_columns)
        self.ent_mdf_sample_cols = add_entry(1, 3, "Sample columns", self.mdf_sample_columns)
        self.ent_mdf_blank_fold = add_entry(2, 0, "Blank fold change", self.mdf_blank_fold_change)
        self.ent_mdf_min_int = add_entry(2, 1, "Min sample intensity", self.mdf_min_sample_intensity)
        self.ent_mdf_tol = add_entry(2, 2, "MDF boundary tolerance", self.mdf_boundary_tolerance)

        run_box = ctk.CTkFrame(params, fg_color="transparent")
        run_box.grid(row=2, column=3, sticky="ew", padx=14, pady=(2, 6))
        run_box.grid_columnconfigure(0, weight=1)
        ctk.CTkLabel(run_box, text="Run", font=f(10, "bold"), text_color=self.P["muted"]).grid(
            row=0, column=0, sticky="w", pady=(0, 2)
        )
        self.btn_mdf_run = ctk.CTkButton(
            run_box,
            text="Run MDF with Blank Filtering",
            height=30,
            corner_radius=11,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(11, "bold"),
            command=self.mdf_run,
        )
        self.btn_mdf_run.grid(row=1, column=0, sticky="ew")

        hint = ctk.CTkLabel(
            params,
            text="Header row: auto or pandas zero-based row index, e.g. 4 for many MS-DIAL exports. Typical m/z column: Average Mz.",
            font=f(10),
            text_color=self.P["muted"],
            justify="left",
        )
        hint.grid(row=3, column=0, columnspan=4, sticky="w", padx=14, pady=(0, 10))

        # ------------------------- Results -------------------------
        result = Card(page, self.P, "Results (MDF)", "Switch between Figures and Summary; use Expand for full-size view.")
        result.grid(row=2, column=0, columnspan=2, sticky="nsew")
        result.grid_columnconfigure(0, weight=1)
        result.grid_rowconfigure(2, weight=1)

        controls = ctk.CTkFrame(result, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", padx=18, pady=(2, 6))
        controls.grid_columnconfigure(2, weight=1)

        self.seg_mdf_view = ctk.CTkSegmentedButton(controls, values=["Figures", "Summary"], command=self._mdf_set_view)
        self.seg_mdf_view.set(self.mdf_result_view)
        self.seg_mdf_view.grid(row=0, column=0, sticky="w")

        self.seg_mdf_fig = ctk.CTkSegmentedButton(
            controls, values=["Fig 1", "Fig 2", "Fig 3", "Fig 4"], command=self._mdf_set_active_fig
        )
        self.seg_mdf_fig.set(self.mdf_active_fig_key)
        self.seg_mdf_fig.grid(row=0, column=1, sticky="w", padx=(12, 0))

        btns = ctk.CTkFrame(controls, fg_color="transparent")
        btns.grid(row=0, column=3, sticky="e")
        self.btn_mdf_expand = ctk.CTkButton(
            btns,
            text="Expand",
            height=32,
            corner_radius=12,
            fg_color=self.P["primary_soft"],
            hover_color=self.P["primary_hover"],
            text_color=self.P["text"],
            font=f(12, "bold"),
            command=self._mdf_expand_current,
        )
        self.btn_mdf_expand.pack(side="left", padx=(0, 10))

        self.btn_mdf_savepng = ctk.CTkButton(
            btns,
            text="Save current PNG",
            height=32,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self._mdf_save_current_png,
        )
        self.btn_mdf_savepng.pack(side="left")

        self.mdf_view_fig = ctk.CTkFrame(result, fg_color="transparent")
        self.mdf_view_fig.grid(row=2, column=0, sticky="nsew", padx=18, pady=(0, 14))
        self.mdf_view_fig.grid_columnconfigure(0, weight=1)
        self.mdf_view_fig.grid_rowconfigure(0, weight=1)

        self.mdf_view_sum = ctk.CTkFrame(result, fg_color="transparent")
        self.mdf_view_sum.grid(row=2, column=0, sticky="nsew", padx=18, pady=(0, 14))
        self.mdf_view_sum.grid_columnconfigure(0, weight=1)
        self.mdf_view_sum.grid_rowconfigure(0, weight=1)

        self.mdf_canvas_host = ctk.CTkFrame(
            self.mdf_view_fig,
            fg_color=self.P["card2_bg"],
            corner_radius=16,
            border_width=1,
            border_color=self.P["stroke"],
        )
        self.mdf_canvas_host.grid(row=0, column=0, sticky="nsew")
        self.mdf_canvas_host.grid_columnconfigure(0, weight=1)
        self.mdf_canvas_host.grid_rowconfigure(0, weight=1)

        self.mdf_fig_hint = ctk.CTkLabel(
            self.mdf_canvas_host,
            text="No MDF figures yet.\nTip: Run MDF first, then switch Fig1–Fig4 here; use Expand for full-size screenshots.",
            font=f(11),
            text_color=self.P["muted"],
            justify="left",
        )
        self.mdf_fig_hint.grid(row=0, column=0, sticky="n", pady=16)

        self.mdf_summary = SummaryCard(self.mdf_view_sum, self.P, "Run Summary (MDF)")
        self.mdf_summary.grid(row=0, column=0, sticky="nsew")

        self._mdf_set_view(self.mdf_result_view)

    def _mdf_set_view(self, view: str):
        self.mdf_result_view = view
        if view == "Summary":
            self.mdf_view_fig.grid_remove()
            self.mdf_view_sum.grid()
        else:
            self.mdf_view_sum.grid_remove()
            self.mdf_view_fig.grid()

    def _mdf_set_active_fig(self, key: str):
        self.mdf_active_fig_key = key
        self._mdf_render_current_fig()

    def _mdf_clear_canvas(self):
        if self._mdf_canvas is not None:
            try:
                self._mdf_canvas.get_tk_widget().destroy()
            except:
                pass
        self._mdf_canvas = None

    def _mdf_render_current_fig(self):
        if not hasattr(self, "mdf_canvas_host"):
            return

        if self.mdf_figures:
            try:
                self.mdf_fig_hint.grid_remove()
            except:
                pass

        fig = self.mdf_figures.get(self.mdf_active_fig_key)
        if fig is None:
            self._mdf_clear_canvas()
            try:
                self.mdf_fig_hint.grid()
            except:
                pass
            return

        self._mdf_clear_canvas()
        self._mdf_canvas = FigureCanvasTkAgg(fig, master=self.mdf_canvas_host)
        w = self._mdf_canvas.get_tk_widget()
        w.grid(row=0, column=0, sticky="nsew", padx=8, pady=8)
        self._mdf_canvas.draw_idle()

    def _mdf_save_current_png(self):
        fig = self.mdf_figures.get(self.mdf_active_fig_key)
        if fig is None:
            messagebox.showwarning("Warning", "No MDF figure available yet.")
            return

        p = filedialog.asksaveasfilename(
            defaultextension=".png",
            initialfile=f"mdf_{self.mdf_active_fig_key.replace(' ', '').lower()}.png",
        )
        if not p:
            return
        try:
            fig.savefig(p, dpi=300, bbox_inches="tight")
            messagebox.showinfo("Saved", f"PNG saved:\n{p}")
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def _mdf_expand_current(self):
        fig = self.mdf_figures.get(self.mdf_active_fig_key)
        if fig is None:
            messagebox.showwarning("Warning", "No MDF figure available yet.")
            return

        win = ctk.CTkToplevel(self)
        win.title(f"MDF {self.mdf_active_fig_key} (Expanded)")
        win.geometry("1100x750")
        win.minsize(900, 650)
        win.configure(fg_color=self.P["app_bg"])

        win.grid_columnconfigure(0, weight=1)
        win.grid_rowconfigure(1, weight=1)

        top = ctk.CTkFrame(
            win, fg_color=self.P["panel_bg"], corner_radius=16, border_width=1, border_color=self.P["stroke"]
        )
        top.grid(row=0, column=0, sticky="ew", padx=14, pady=14)
        top.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(top, text=f"{self.mdf_active_fig_key} (Expanded)", font=f(15, "bold"), text_color=self.P["text"]).grid(
            row=0, column=0, sticky="w", padx=14, pady=(12, 0)
        )
        ctk.CTkLabel(top, text="Use this window for high-quality screenshots (journal figure).", font=f(11), text_color=self.P["muted"]).grid(
            row=1, column=0, sticky="w", padx=14, pady=(4, 12)
        )

        btn_save = ctk.CTkButton(
            top,
            text="Save PNG (300 dpi)",
            height=34,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=lambda: self._mdf_save_specific_fig_png(fig),
        )
        btn_save.grid(row=0, column=1, rowspan=2, sticky="e", padx=14, pady=14)

        host = ctk.CTkFrame(
            win, fg_color=self.P["card2_bg"], corner_radius=18, border_width=1, border_color=self.P["stroke"]
        )
        host.grid(row=1, column=0, sticky="nsew", padx=14, pady=(0, 14))
        host.grid_columnconfigure(0, weight=1)
        host.grid_rowconfigure(0, weight=1)

        canvas = FigureCanvasTkAgg(fig, master=host)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew", padx=10, pady=10)
        canvas.draw_idle()

        win.focus()

    def _mdf_save_specific_fig_png(self, fig: Figure):
        p = filedialog.asksaveasfilename(
            defaultextension=".png",
            initialfile=f"mdf_{self.mdf_active_fig_key.replace(' ', '').lower()}_expanded.png",
        )
        if not p:
            return
        try:
            fig.savefig(p, dpi=300, bbox_inches="tight")
            messagebox.showinfo("Saved", f"PNG saved:\n{p}")
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def _mdf_popup_fig4_with_save(self):
        fig = self.mdf_figures.get("Fig 4")
        if fig is None:
            return

        win = ctk.CTkToplevel(self)
        win.title("MDF Fig4 (Final) - Popup")
        win.geometry("980x680")
        win.minsize(840, 600)
        win.configure(fg_color=self.P["app_bg"])

        win.grid_columnconfigure(0, weight=1)
        win.grid_rowconfigure(1, weight=1)

        top = ctk.CTkFrame(
            win, fg_color=self.P["panel_bg"], corner_radius=16, border_width=1, border_color=self.P["stroke"]
        )
        top.grid(row=0, column=0, sticky="ew", padx=14, pady=14)
        top.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(top, text="Figure 4 (Final MDF filtering result)", font=f(15, "bold"), text_color=self.P["text"]).grid(
            row=0, column=0, sticky="w", padx=14, pady=(12, 0)
        )
        ctk.CTkLabel(top, text="Save PNG here; the same figure is also embedded in the Results panel.", font=f(11), text_color=self.P["muted"]).grid(
            row=1, column=0, sticky="w", padx=14, pady=(4, 12)
        )

        btn_save = ctk.CTkButton(
            top,
            text="Save Fig4 PNG (300 dpi)",
            height=34,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=lambda: self._mdf_save_specific_named_fig("Fig 4", fig),
        )
        btn_save.grid(row=0, column=1, rowspan=2, sticky="e", padx=14, pady=14)

        host = ctk.CTkFrame(
            win, fg_color=self.P["card2_bg"], corner_radius=18, border_width=1, border_color=self.P["stroke"]
        )
        host.grid(row=1, column=0, sticky="nsew", padx=14, pady=(0, 14))
        host.grid_columnconfigure(0, weight=1)
        host.grid_rowconfigure(0, weight=1)

        canvas = FigureCanvasTkAgg(fig, master=host)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew", padx=10, pady=10)
        canvas.draw_idle()

        win.focus()

    def _mdf_save_specific_named_fig(self, name: str, fig: Figure):
        p = filedialog.asksaveasfilename(defaultextension=".png", initialfile=f"mdf_{name.replace(' ', '').lower()}.png")
        if not p:
            return
        try:
            fig.savefig(p, dpi=300, bbox_inches="tight")
            messagebox.showinfo("Saved", f"PNG saved:\n{p}")
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def mdf_choose_theory(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv")])
        if p:
            self.mdf_theory_path = p
            meta = file_meta(p)
            self.mdf_lbl_theory.configure(text=meta["name"], text_color=self.P["text"])
            self.mdf_meta_theory.configure(text=f"Size: {meta['size']}    Modified: {meta['mtime']}")
            self.set_status("WINDOW READY", "good")

    def mdf_choose_actual(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv")])
        if p:
            self.mdf_actual_path = p
            meta = file_meta(p)
            self.mdf_lbl_actual.configure(text=meta["name"], text_color=self.P["text"])
            self.mdf_meta_actual.configure(text=f"Size: {meta['size']}    Modified: {meta['mtime']}")
            self.set_status("DETECTED READY", "good")

    def mdf_run(self):
        if not self.mdf_theory_path or not self.mdf_actual_path:
            messagebox.showwarning("Warning", "Please select both CSV files first.")
            self.set_status("MISSING INPUT", "warn")
            return

        try:
            self.set_status("RUNNING MDF", "good")

            # Save GUI parameter values so they survive theme switching.
            self.mdf_header_row = self.ent_mdf_header_row.get().strip() or "auto"
            self.mdf_mz_column = self.ent_mdf_mz_col.get().strip() or "Average Mz"
            self.mdf_blank_columns = self.ent_mdf_blank_cols.get().strip()
            self.mdf_sample_columns = self.ent_mdf_sample_cols.get().strip()
            self.mdf_blank_fold_change = self.ent_mdf_blank_fold.get().strip() or "5.0"
            self.mdf_min_sample_intensity = self.ent_mdf_min_int.get().strip() or "0.0"
            self.mdf_boundary_tolerance = self.ent_mdf_tol.get().strip() or "25.0"

            blank_cols = split_user_columns(self.mdf_blank_columns)
            sample_cols = split_user_columns(self.mdf_sample_columns)
            blank_fold = float(self.mdf_blank_fold_change)
            min_int = float(self.mdf_min_sample_intensity)
            tol = float(self.mdf_boundary_tolerance)

            export_dir = filedialog.askdirectory(title="Choose output folder for MDF results")
            if not export_dir:
                self.set_status("MDF CANCELLED", "warn")
                return
            self.mdf_last_export_dir = export_dir

            result = run_mdf_pipeline(
                mdf_window_file=self.mdf_theory_path,
                detected_ions_file=self.mdf_actual_path,
                header_row=self.mdf_header_row,
                mz_column=self.mdf_mz_column,
                blank_columns=blank_cols,
                sample_columns=sample_cols,
                blank_fold_change=blank_fold,
                min_sample_intensity=min_int,
                mdf_boundary_tolerance=tol,
            )

            blank_filtered = result["df_blank_filtered"]
            filtered = result["filtered"]
            summary = result["summary"]
            self.mdf_figures = result["figures"]

            blank_path = os.path.join(export_dir, "blank_filtered_Detected_Ions.csv")
            filtered_path = os.path.join(export_dir, "filtered.csv")
            blank_filtered.to_csv(blank_path, index=False, encoding="utf-8-sig")
            filtered.to_csv(filtered_path, index=False, encoding="utf-8-sig")

            original_count = int(summary["Original detected ions"])
            blank_filtered_count = int(summary["After blank filtering"])
            mdf_filtered_count = int(summary["After MDF filtering"])

            self.summary_mdf = {
                "Input (MDF Window CSV)": os.path.basename(self.mdf_theory_path),
                "Input (MS-DIAL CSV)": os.path.basename(self.mdf_actual_path),
                "Header row used": str(summary["Used header row"]),
                "m/z column used": str(summary["Used m/z column"]),
                "Blank columns": "; ".join(blank_cols),
                "Sample columns": "; ".join(sample_cols),
                "Blank fold change": f"{blank_fold:g}",
                "MDF tolerance": f"{tol:g}",
                "Original detected ions": str(original_count),
                "After blank filtering": str(blank_filtered_count),
                "After MDF filtering": str(mdf_filtered_count),
                "Blank retention (%)": f"{summary['Blank retention (%)']:.2f}%",
                "MDF retention after blank (%)": f"{summary['MDF retention after blank (%)']:.2f}%",
                "Overall retention (%)": f"{summary['Overall retention (%)']:.2f}%",
                "Export folder": export_dir,
                "Blank-filtered CSV": os.path.basename(blank_path),
                "Final filtered CSV": os.path.basename(filtered_path),
                "Figures": "Embedded (Fig1–Fig4) + Popup(Fig4)",
            }
            self.mdf_summary.clear()
            for k, v in self.summary_mdf.items():
                self.mdf_summary.add(k, v)

            self.mdf_result_view = "Figures"
            self.seg_mdf_view.set("Figures")
            self._mdf_set_view("Figures")

            self.mdf_active_fig_key = "Fig 1"
            self.seg_mdf_fig.set("Fig 1")
            self._mdf_render_current_fig()

            self._mdf_popup_fig4_with_save()

            messagebox.showinfo(
                "MDF filtering done",
                f"Original detected ions: {original_count}\n"
                f"After blank filtering: {blank_filtered_count}\n"
                f"After MDF filtering: {mdf_filtered_count}\n\n"
                f"Saved files:\n{blank_path}\n{filtered_path}",
            )
            self.set_status("MDF DONE", "good")

        except Exception as e:
            messagebox.showerror("Error", str(e))
            self.set_status("MDF ERROR", "bad")

    # ============================================================
    # REFINE PAGE
    # ============================================================
    def _build_page_refine(self):
        page = ctk.CTkFrame(self.pages, fg_color="transparent")
        page.grid_columnconfigure(0, weight=1)
        page.grid_rowconfigure(0, weight=1)
        page.grid_rowconfigure(1, weight=0)
        self.frames["REFINE"] = page

        scroll = ctk.CTkScrollableFrame(page, fg_color="transparent")
        scroll.grid(row=0, column=0, sticky="nsew")
        scroll.grid_columnconfigure((0, 1), weight=1)
        scroll.grid_rowconfigure(4, weight=1)

        inputs = Card(
            scroll,
            self.P,
            "Inputs",
            "Use MDF-filtered feature CSV from Module 1 + raw MS-DIAL MS2 MGF. MGF parser supports MS-DIAL 4.0 and 5.0.",
        )
        inputs.grid(row=0, column=0, columnspan=2, sticky="nsew", pady=(0, 12))
        inputs.grid_columnconfigure(1, weight=1)

        btn_feature = ctk.CTkButton(
            inputs,
            text="Choose MDF-filtered Feature CSV",
            height=38,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.ref_choose_feature_csv,
        )
        btn_feature.grid(row=1, column=0, sticky="w", padx=18, pady=(6, 6))

        self.ref_lbl_feature = ctk.CTkLabel(inputs, text="No feature CSV selected", font=f(11), text_color=self.P["muted"])
        self.ref_lbl_feature.grid(row=1, column=1, sticky="w", padx=(12, 0), pady=(6, 6))

        btn_mgf = ctk.CTkButton(
            inputs,
            text="Choose Raw MS-DIAL MS2 MGF",
            height=38,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.ref_choose_raw_mgf,
        )
        btn_mgf.grid(row=2, column=0, sticky="w", padx=18, pady=(0, 8))

        self.ref_lbl_mgf = ctk.CTkLabel(inputs, text="No raw MGF selected", font=f(11), text_color=self.P["muted"])
        self.ref_lbl_mgf.grid(row=2, column=1, sticky="w", padx=(12, 0), pady=(0, 8))

        self.ref_meta = ctk.CTkLabel(inputs, text="", font=f(11), text_color=self.P["muted"])
        self.ref_meta.grid(row=3, column=1, sticky="w", padx=(12, 0), pady=(0, 14))

        strat = Card(scroll, self.P, "Strategy", "Enable DIF/NLF and choose category-level OR/AND logic.")
        strat.grid(row=1, column=0, sticky="nsew", padx=(0, 8), pady=(0, 12))

        self.var_ref_dif = tk.BooleanVar(value=self.ref_enable_dif)
        self.var_ref_nlf = tk.BooleanVar(value=self.ref_enable_nlf)

        self.cb_ref_dif = ctk.CTkCheckBox(
            strat, text="Enable DIF", variable=self.var_ref_dif, command=self._ref_toggle_boxes
        )
        self.cb_ref_dif.grid(row=1, column=0, sticky="w", padx=18, pady=(2, 8))

        self.cb_ref_nlf = ctk.CTkCheckBox(
            strat, text="Enable NLF", variable=self.var_ref_nlf, command=self._ref_toggle_boxes
        )
        self.cb_ref_nlf.grid(row=2, column=0, sticky="w", padx=18, pady=(0, 10))

        self.seg_ref_logic = ctk.CTkSegmentedButton(strat, values=["OR", "AND"])
        self.seg_ref_logic.set(self.ref_logic)
        self.seg_ref_logic.grid(row=3, column=0, sticky="ew", padx=18, pady=(0, 8))

        ctk.CTkLabel(
            strat,
            text="OR: DIF or NLF hit passes. AND: enabled categories must both hit.",
            font=f(11),
            text_color=self.P["muted"],
            justify="left",
        ).grid(row=4, column=0, sticky="w", padx=18, pady=(0, 14))

        params = Card(scroll, self.P, "Parameters", "Tolerances (Da) and base-peak-relative intensity threshold (%).")
        params.grid(row=1, column=1, sticky="nsew", padx=(8, 0), pady=(0, 12))
        params.grid_columnconfigure(1, weight=1)

        ctk.CTkLabel(params, text="DIF tolerance (Da)", font=f(11, "bold"), text_color=self.P["muted"]).grid(
            row=1, column=0, sticky="w", padx=18, pady=(6, 6)
        )
        self.ent_tol_dif = ctk.CTkEntry(params, width=120)
        self.ent_tol_dif.insert(0, self.ref_tol_dif)
        self.ent_tol_dif.grid(row=1, column=1, sticky="w", padx=18, pady=(6, 6))

        ctk.CTkLabel(params, text="NLF tolerance (Da)", font=f(11, "bold"), text_color=self.P["muted"]).grid(
            row=2, column=0, sticky="w", padx=18, pady=(0, 6)
        )
        self.ent_tol_nlf = ctk.CTkEntry(params, width=120)
        self.ent_tol_nlf.insert(0, self.ref_tol_nlf)
        self.ent_tol_nlf.grid(row=2, column=1, sticky="w", padx=18, pady=(0, 6))

        ctk.CTkLabel(params, text="Intensity threshold", font=f(11, "bold"), text_color=self.P["muted"]).grid(
            row=3, column=0, sticky="w", padx=18, pady=(10, 0)
        )
        self.sld_ref_int = ctk.CTkSlider(params, from_=0, to=100, width=240, command=self._ref_int_label_update)
        self.sld_ref_int.set(self.ref_int_pct)
        self.sld_ref_int.grid(row=4, column=0, columnspan=2, sticky="ew", padx=18, pady=(6, 2))
        self.lbl_ref_int = ctk.CTkLabel(
            params, text=f"{int(self.ref_int_pct)}%", font=f(12, "bold"), text_color=self.P["text"]
        )
        self.lbl_ref_int.grid(row=5, column=0, sticky="w", padx=18, pady=(0, 14))

        dif_card = Card(
            scroll,
            self.P,
            "DIF list (m/z)",
            "One value per line. Also supports labels such as C9H5O3: 161.0239.",
        )
        dif_card.grid(row=2, column=0, sticky="nsew", padx=(0, 8), pady=(0, 12))
        dif_card.grid_rowconfigure(1, weight=1)
        self.txt_ref_dif = ctk.CTkTextbox(dif_card, corner_radius=12)
        self.txt_ref_dif.grid(row=1, column=0, sticky="nsew", padx=18, pady=(6, 14))
        self.txt_ref_dif.insert("0.0", self.ref_dif_text)

        nlf_card = Card(
            scroll,
            self.P,
            "NLF list (Da)",
            "One value per line. Also supports labels such as C6H10O5: 162.0528.",
        )
        nlf_card.grid(row=2, column=1, sticky="nsew", padx=(8, 0), pady=(0, 12))
        nlf_card.grid_rowconfigure(1, weight=1)
        self.txt_ref_nlf = ctk.CTkTextbox(nlf_card, corner_radius=12)
        self.txt_ref_nlf.grid(row=1, column=0, sticky="nsew", padx=18, pady=(6, 14))
        self.txt_ref_nlf.insert("0.0", self.ref_nlf_text)

        self.ref_summary = SummaryCard(scroll, self.P, "Run Summary (MDF-guided Refinement)")
        self.ref_summary.grid(row=3, column=0, columnspan=2, sticky="nsew", pady=(0, 16))

        if self.ref_feature_csv_path:
            self.ref_lbl_feature.configure(text=os.path.basename(self.ref_feature_csv_path), text_color=self.P["text"])
        if self.ref_raw_mgf_path:
            self.ref_lbl_mgf.configure(text=os.path.basename(self.ref_raw_mgf_path), text_color=self.P["text"])
        self._ref_meta_refresh()

        self._ref_toggle_boxes()

        self.ref_runbar = ctk.CTkFrame(
            page,
            fg_color=self.P["panel_bg"],
            corner_radius=18,
            border_width=1,
            border_color=self.P["stroke"],
        )
        self.ref_runbar.grid(row=1, column=0, sticky="ew", pady=(12, 0))
        self.ref_runbar.grid_columnconfigure(0, weight=1)
        self.ref_runbar.grid_columnconfigure(1, weight=0)

        left = ctk.CTkFrame(self.ref_runbar, fg_color="transparent")
        left.grid(row=0, column=0, sticky="ew", padx=16, pady=12)
        left.grid_columnconfigure(0, weight=1)

        self.ref_runbar_status = ctk.CTkLabel(
            left,
            text="Ready: Select MDF-filtered feature CSV and raw MS-DIAL MS2 MGF.",
            font=f(11),
            text_color=self.P["muted"],
        )
        self.ref_runbar_status.grid(row=0, column=0, sticky="w")

        self.ref_runbar_prog = ctk.CTkProgressBar(left)
        self.ref_runbar_prog.grid(row=1, column=0, sticky="ew", pady=(8, 0))
        self.ref_runbar_prog.set(0)

        right = ctk.CTkFrame(self.ref_runbar, fg_color="transparent")
        right.grid(row=0, column=1, sticky="e", padx=16, pady=12)

        self.btn_ref_runbar = ctk.CTkButton(
            right,
            text="Run MDF-guided DIF/NLF Refinement",
            height=46,
            corner_radius=14,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(13, "bold"),
            command=self.ref_run,
        )
        self.btn_ref_runbar.pack()

        self._ref_update_runbar_state()

    def _ref_int_label_update(self, v):
        self.lbl_ref_int.configure(text=f"{int(float(v))}%")

    def _ref_toggle_boxes(self):
        if hasattr(self, "var_ref_dif"):
            self.ref_enable_dif = self.var_ref_dif.get()
        if hasattr(self, "var_ref_nlf"):
            self.ref_enable_nlf = self.var_ref_nlf.get()

        state_dif = "normal" if self.var_ref_dif.get() else "disabled"
        state_nlf = "normal" if self.var_ref_nlf.get() else "disabled"
        self.txt_ref_dif.configure(state=state_dif)
        self.txt_ref_nlf.configure(state=state_nlf)

    def _ref_meta_refresh(self):
        parts = []
        if self.ref_feature_csv_path:
            m = file_meta(self.ref_feature_csv_path)
            parts.append(f"Feature CSV: {m['size']} (mod {m['mtime']})")
        if self.ref_raw_mgf_path:
            m = file_meta(self.ref_raw_mgf_path)
            parts.append(f"Raw MGF: {m['size']} (mod {m['mtime']})")
        if hasattr(self, "ref_meta"):
            self.ref_meta.configure(text="    |    ".join(parts))

    def _ref_update_runbar_state(self):
        ready = bool(self.ref_feature_csv_path and self.ref_raw_mgf_path)
        if hasattr(self, "btn_ref_runbar"):
            self.btn_ref_runbar.configure(state="normal" if ready else "disabled")
        if hasattr(self, "ref_runbar_status"):
            if ready:
                self.ref_runbar_status.configure(
                    text=(
                        f"Ready: {os.path.basename(self.ref_feature_csv_path)} + "
                        f"{os.path.basename(self.ref_raw_mgf_path)} → click Run."
                    ),
                    text_color=self.P["muted"],
                )
            else:
                self.ref_runbar_status.configure(
                    text="Ready: Select MDF-filtered feature CSV and raw MS-DIAL MS2 MGF.",
                    text_color=self.P["muted"],
                )

    def ref_choose_feature_csv(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv")])
        if p:
            self.ref_feature_csv_path = os.path.abspath(p)
            self.ref_lbl_feature.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._ref_meta_refresh()
            self.set_status("FEATURE CSV READY", "good")
            self._ref_update_runbar_state()

    def ref_choose_raw_mgf(self):
        p = filedialog.askopenfilename(filetypes=[("MGF Files", "*.mgf")])
        if p:
            self.ref_raw_mgf_path = os.path.abspath(p)
            self.ref_mgf_path = self.ref_raw_mgf_path  # legacy alias
            self.ref_lbl_mgf.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._ref_meta_refresh()
            self.set_status("RAW MGF READY", "good")
            self._ref_update_runbar_state()

    # Backward-compatible alias for older callbacks
    def ref_choose_mgf(self):
        self.ref_choose_raw_mgf()

    def ref_run(self):
        if not self.ref_feature_csv_path or not self.ref_raw_mgf_path:
            messagebox.showwarning("Warning", "Please select both MDF-filtered feature CSV and raw MS-DIAL MS2 MGF first.")
            self.set_status("MISSING INPUT", "warn")
            self._ref_update_runbar_state()
            return

        try:
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.03)
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Preparing MDF-guided refinement...")

            use_dif = self.var_ref_dif.get()
            use_nlf = self.var_ref_nlf.get()
            logic = self.seg_ref_logic.get()
            self.ref_logic = logic

            if not use_dif and not use_nlf:
                messagebox.showerror("Parameter error", "Please enable at least one of DIF or NLF.")
                return

            dif_raw = self.txt_ref_dif.get("1.0", "end").strip()
            nlf_raw = self.txt_ref_nlf.get("1.0", "end").strip()

            difs = parse_target_values(dif_raw) if use_dif else []
            nlfs = parse_target_values(nlf_raw) if use_nlf else []

            if use_dif and not difs:
                messagebox.showerror("Parameter error", "DIF enabled but no valid diagnostic ion m/z values were found.")
                return
            if use_nlf and not nlfs:
                messagebox.showerror("Parameter error", "NLF enabled but no valid neutral loss values were found.")
                return

            t_dif = float(self.ent_tol_dif.get())
            t_nlf = float(self.ent_tol_nlf.get())
            int_pct = float(self.sld_ref_int.get())

            self.ref_enable_dif = use_dif
            self.ref_enable_nlf = use_nlf
            self.ref_tol_dif = self.ent_tol_dif.get()
            self.ref_tol_nlf = self.ent_tol_nlf.get()
            self.ref_int_pct = int(self.sld_ref_int.get())
            self.ref_dif_text = dif_raw
            self.ref_nlf_text = nlf_raw

            target_dir = filedialog.askdirectory(title="Choose output folder for MDF-guided DIF/NLF results")
            if not target_dir:
                self.set_status("REFINE CANCELLED", "warn")
                return
            target_dir = os.path.abspath(target_dir)

            self.set_status("RUNNING REFINE", "good")

            # ------------------------------------------------------------
            # Step 1. Read MDF-filtered feature table IDs
            # ------------------------------------------------------------
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Step 1/5: Reading MDF-filtered feature IDs...")
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.08)
            self.update_idletasks()

            alignment_ids, id_col, mdf_feature_count = read_alignment_ids_from_feature_table(self.ref_feature_csv_path)
            if not alignment_ids:
                raise ValueError("No valid Alignment ID values were found in the MDF-filtered feature CSV.")

            # ------------------------------------------------------------
            # Step 2. Filter raw MGF by MDF Alignment IDs
            # ------------------------------------------------------------
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Step 2/5: Filtering raw MS-DIAL MS2 MGF by MDF IDs...")
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.25)
            self.update_idletasks()

            mdf_filtered_mgf = os.path.join(target_dir, "MDF_filtered_MS2_spectra.mgf")
            mgf_mdf_stats = filter_mgf_by_ids(
                input_mgf_file=self.ref_raw_mgf_path,
                output_mgf_file=mdf_filtered_mgf,
                keep_ids=alignment_ids,
            )

            # ------------------------------------------------------------
            # Step 3. DIF/NLF filtering of MDF-filtered spectra
            # ------------------------------------------------------------
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Step 3/5: Running DIF/NLF filtering...")
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.48)
            self.update_idletasks()

            scans_csv = os.path.join(target_dir, "DIF_NLF_filtered_scans.csv")
            report_csv = os.path.join(target_dir, "DIF_NLF_filter_report.csv")

            passed_scan_ids, report_df = run_dif_nlf_filter_on_mgf(
                input_mgf_file=mdf_filtered_mgf,
                output_scans_file=scans_csv,
                output_report_file=report_csv,
                diagnostic_ions=difs,
                neutral_losses=nlfs,
                use_dif=use_dif,
                use_nlf=use_nlf,
                logic=logic,
                diagnostic_tolerance=t_dif,
                neutral_loss_tolerance=t_nlf,
                abundance_threshold_pct=int_pct,
            )

            # ------------------------------------------------------------
            # Step 4. Back-filter feature table
            # ------------------------------------------------------------
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Step 4/5: Back-filtering MDF feature table...")
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.72)
            self.update_idletasks()

            filtered_features_csv = os.path.join(target_dir, "DIF_NLF_filtered_features.csv")
            final_feature_ids = export_dif_nlf_filtered_features(
                mdf_filtered_features_file=self.ref_feature_csv_path,
                report_df=report_df,
                output_features_file=filtered_features_csv,
            )

            # ------------------------------------------------------------
            # Step 5. Generate final targeted-network input MGF
            # ------------------------------------------------------------
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text="Step 5/5: Generating targeted network input MGF...")
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0.9)
            self.update_idletasks()

            targeted_mgf = os.path.join(target_dir, "targeted_network_input.mgf")
            mgf_final_stats = filter_mgf_by_ids(
                input_mgf_file=mdf_filtered_mgf,
                output_mgf_file=targeted_mgf,
                keep_ids=final_feature_ids,
            )

            total_mdf_spectra = int(mgf_mdf_stats.get("kept_spectra", 0))
            passed_count = len(passed_scan_ids)
            final_feature_count = len(final_feature_ids)
            final_mgf_count = int(mgf_final_stats.get("kept_spectra", 0))
            retention = (passed_count / total_mdf_spectra * 100) if total_mdf_spectra else 0.0

            self.summary_ref = {
                "Input (MDF features)": os.path.basename(self.ref_feature_csv_path),
                "Input (raw MS2 MGF)": os.path.basename(self.ref_raw_mgf_path),
                "MGF compatibility": "MS-DIAL 4.0 SCANS + MS-DIAL 5.0 TITLE ID/PEAKID",
                "Alignment ID column": id_col,
                "MDF feature rows": str(mdf_feature_count),
                "MDF Alignment IDs": str(len(alignment_ids)),
                "Raw MGF spectra": str(mgf_mdf_stats.get("total_spectra", 0)),
                "MDF-filtered spectra": str(total_mdf_spectra),
                "Enable DIF / NLF": f"{use_dif} / {use_nlf}",
                "Logic": logic,
                "DIF / NLF targets": f"{len(difs)} / {len(nlfs)}",
                "Tolerance (DIF / NLF)": f"{t_dif:g} / {t_nlf:g}",
                "Intensity threshold": f"{int_pct:g}%",
                "DIF/NLF passed spectra": str(passed_count),
                "Retention after MDF (%)": f"{retention:.2f}%",
                "Final feature rows": str(final_feature_count),
                "Final MGF spectra": str(final_mgf_count),
                "Module 3 MGF": os.path.basename(targeted_mgf),
                "Module 3 CSV": os.path.basename(filtered_features_csv),
                "Export folder": target_dir,
            }
            self.ref_summary.clear()
            for k, v in self.summary_ref.items():
                self.ref_summary.add(k, v)

            # Seamless handoff to Module 3.
            self.net_mgf_path = targeted_mgf
            self.net_csv_path = filtered_features_csv
            # Smooth linkage to Module 4: MSP builder uses the same targeted MGF.
            self.msp_mgf_path = targeted_mgf
            if hasattr(self, "net_lbl_mgf"):
                self.net_lbl_mgf.configure(text=os.path.basename(targeted_mgf), text_color=self.P["text"])
            if hasattr(self, "net_lbl_csv"):
                self.net_lbl_csv.configure(text=os.path.basename(filtered_features_csv), text_color=self.P["text"])
            if hasattr(self, "_net_meta_refresh"):
                self._net_meta_refresh()

            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(1)
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(
                    text=(
                        f"Done. Module 3 ready: {os.path.basename(targeted_mgf)} + "
                        f"{os.path.basename(filtered_features_csv)}"
                    ),
                    text_color=self.P["muted"],
                )

            messagebox.showinfo(
                "MDF-guided refinement done",
                f"MDF-filtered spectra: {total_mdf_spectra}\n"
                f"DIF/NLF passed spectra: {passed_count}\n"
                f"Final feature rows: {final_feature_count}\n"
                f"Final MGF spectra: {final_mgf_count}\n\n"
                f"Module 3 recommended inputs:\n"
                f"MGF: {targeted_mgf}\n"
                f"CSV: {filtered_features_csv}",
            )

            self.set_status("REFINE DONE", "good")

        except Exception as e:
            messagebox.showerror("Error", str(e))
            self.set_status("REFINE ERROR", "bad")
            if hasattr(self, "ref_runbar_status"):
                self.ref_runbar_status.configure(text=f"Error: {str(e)}", text_color=self.P["bad"])
            if hasattr(self, "ref_runbar_prog"):
                self.ref_runbar_prog.set(0)

    # ============================================================
    # NETWORK PAGE
    # ============================================================
    def _build_page_network(self):
        page = ctk.CTkFrame(self.pages, fg_color="transparent")
        page.grid_columnconfigure(0, weight=1)
        page.grid_rowconfigure(0, weight=1)
        page.grid_rowconfigure(1, weight=0)
        self.frames["NETWORK"] = page

        scroll = ctk.CTkScrollableFrame(page, fg_color="transparent")
        scroll.grid(row=0, column=0, sticky="nsew")
        scroll.grid_columnconfigure((0, 1), weight=1)

        inputs = Card(
            scroll,
            self.P,
            "Inputs",
            "Recommended from Module 2: targeted_network_input.mgf + DIF_NLF_filtered_features.csv. CSV requires Alignment ID, Average Rt(min), and Average Mz.",
        )
        inputs.grid(row=0, column=0, columnspan=2, sticky="nsew", pady=(0, 12))
        inputs.grid_columnconfigure(1, weight=1)

        btn_mgf = ctk.CTkButton(
            inputs, text="Choose targeted MGF",
            height=38, corner_radius=12,
            fg_color=self.P["primary"], hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.net_choose_mgf
        )
        btn_mgf.grid(row=1, column=0, sticky="w", padx=18, pady=(6, 6))
        self.net_lbl_mgf = ctk.CTkLabel(inputs, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.net_lbl_mgf.grid(row=1, column=1, sticky="w", padx=(12, 0), pady=(6, 6))

        btn_csv = ctk.CTkButton(
            inputs, text="Choose network CSV",
            height=38, corner_radius=12,
            fg_color=self.P["primary"], hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.net_choose_csv
        )
        btn_csv.grid(row=2, column=0, sticky="w", padx=18, pady=(0, 8))
        self.net_lbl_csv = ctk.CTkLabel(inputs, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.net_lbl_csv.grid(row=2, column=1, sticky="w", padx=(12, 0), pady=(0, 8))

        self.net_meta = ctk.CTkLabel(inputs, text="", font=f(11), text_color=self.P["muted"])
        self.net_meta.grid(row=3, column=1, sticky="w", padx=(12, 0), pady=(0, 14))

        c_cos = Card(scroll, self.P, "ModifiedCosine threshold", "Edge kept if ModifiedCosine score ≥ threshold.")
        c_cos.grid(row=1, column=0, sticky="nsew", padx=(0, 8), pady=(0, 12))
        c_cos.grid_columnconfigure(0, weight=1)

        self.sld_cos = ctk.CTkSlider(c_cos, from_=0, to=1, command=self._net_cos_update)
        self.sld_cos.set(self.net_cos)
        self.sld_cos.grid(row=1, column=0, sticky="ew", padx=18, pady=(10, 6))
        self.lbl_cos = ctk.CTkLabel(
            c_cos,
            text=f"ModifiedCosine threshold: {self.net_cos:.2f}",
            font=f(12, "bold"),
            text_color=self.P["text"]
        )
        self.lbl_cos.grid(row=2, column=0, sticky="w", padx=18, pady=(0, 14))

        c_tol = Card(
            scroll,
            self.P,
            "ModifiedCosine tolerance",
            "Fragment m/z tolerance for ModifiedCosine. Default 0.01 Da.",
        )
        c_tol.grid(row=1, column=1, sticky="nsew", padx=(8, 0), pady=(0, 12))
        c_tol.grid_columnconfigure(0, weight=1)

        tol_box = ctk.CTkFrame(c_tol, fg_color="transparent")
        tol_box.grid(row=1, column=0, sticky="ew", padx=18, pady=(10, 14))
        tol_box.grid_columnconfigure(0, weight=1)

        self.ent_net_tol = ctk.CTkEntry(tol_box, height=34)
        self.ent_net_tol.insert(0, str(self.net_modcos_tol))
        self.ent_net_tol.grid(row=0, column=0, sticky="ew")

        ctk.CTkLabel(
            tol_box,
            text="Pure MFTMN does not use sample-response similarity, equal fragment number, or redundancy level.",
            font=f(11),
            text_color=self.P["muted"],
            justify="left",
        ).grid(row=1, column=0, sticky="w", pady=(8, 0))

        self.net_summary_panel = NetworkSummaryPanel(scroll, self.P)
        self.net_summary_panel.grid(row=2, column=0, columnspan=2, sticky="nsew", pady=(0, 14))

        if self.net_mgf_path:
            self.net_lbl_mgf.configure(text=os.path.basename(self.net_mgf_path), text_color=self.P["text"])
        if self.net_csv_path:
            self.net_lbl_csv.configure(text=os.path.basename(self.net_csv_path), text_color=self.P["text"])
        self._net_meta_refresh()

        if self.summary_net:
            self.net_summary_panel.set_details(self.summary_net)
        self.net_summary_panel.set_export_dir(self.net_last_export_dir)
        self.net_summary_panel.update_score_distribution_chart(self.net_last_score_counts)
        self.net_summary_panel.set_kpis(
            self.net_last_kpis.get("spectra", "—"),
            self.net_last_kpis.get("edges", "—"),
            self.net_last_kpis.get("nodes", "—"),
            self.net_last_kpis.get("runtime", "—"),
        )

        footer = ctk.CTkFrame(
            page,
            fg_color=self.P["panel_bg"],
            corner_radius=18,
            border_width=1,
            border_color=self.P["stroke"],
        )
        footer.grid(row=1, column=0, sticky="ew", pady=(12, 0))
        footer.grid_columnconfigure(0, weight=1)

        top = ctk.CTkFrame(footer, fg_color="transparent")
        top.grid(row=0, column=0, sticky="ew", padx=18, pady=(12, 8))
        top.grid_columnconfigure(0, weight=1)

        ctk.CTkLabel(top, text="Run & Export", font=f(13, "bold"), text_color=self.P["text"]).grid(
            row=0, column=0, sticky="w"
        )
        self.net_footer_hint = ctk.CTkLabel(
            top,
            text="Build Pure MFTMN and export edges, nodes, summary and score distribution.",
            font=f(11),
            text_color=self.P["muted"]
        )
        self.net_footer_hint.grid(row=1, column=0, sticky="w", pady=(4, 0))

        self.btn_net_run = ctk.CTkButton(
            footer,
            text="Build Pure MFTMN (ModifiedCosine)",
            height=52,
            corner_radius=14,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(14, "bold"),
            command=self.net_run
        )
        self.btn_net_run.grid(row=1, column=0, sticky="ew", padx=18, pady=(0, 10))

        prog = ctk.CTkFrame(footer, fg_color="transparent")
        prog.grid(row=2, column=0, sticky="ew", padx=18, pady=(0, 14))
        prog.grid_columnconfigure(0, weight=1)

        self.net_bar = ctk.CTkProgressBar(prog)
        self.net_bar.grid(row=0, column=0, sticky="ew")
        self.net_bar.set(0)

        self.net_prog_txt = ctk.CTkLabel(prog, text="", font=f(11), text_color=self.P["muted"])
        self.net_prog_txt.grid(row=1, column=0, sticky="w", pady=(4, 0))

        self.btn_net_open_out = ctk.CTkButton(
            prog,
            text="Open output folder",
            height=34,
            corner_radius=12,
            fg_color=self.P["primary_soft"],
            hover_color=self.P["primary_soft"],
            text_color=self.P["text"],
            font=f(11, "bold"),
            command=lambda: open_in_file_manager(self.net_last_export_dir or ""),
        )
        self.btn_net_open_out.grid(row=1, column=1, sticky="e", padx=(12, 0), pady=(2, 0))
        self.btn_net_open_out.configure(state="disabled" if not self.net_last_export_dir else "normal")

    def _net_cos_update(self, v):
        self.net_cos = float(v)
        self.lbl_cos.configure(text=f"ModifiedCosine threshold: {self.net_cos:.2f}")

    def _net_sim_update(self, v):
        """Legacy callback kept for compatibility; Pure MFTMN does not use sample similarity."""
        self.net_sim = float(v)

    def _net_meta_refresh(self):
        parts = []
        if self.net_mgf_path:
            m = file_meta(self.net_mgf_path)
            parts.append(f"MGF: {m['size']} (mod {m['mtime']})")
        if self.net_csv_path:
            m = file_meta(self.net_csv_path)
            parts.append(f"CSV: {m['size']} (mod {m['mtime']})")
        self.net_meta.configure(text="    |    ".join(parts))

    def net_choose_mgf(self):
        p = filedialog.askopenfilename(filetypes=[("MGF Files", "*.mgf")])
        if p:
            self.net_mgf_path = os.path.abspath(p)
            self.net_lbl_mgf.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._net_meta_refresh()
            self.set_status("MGF READY", "good")

    def net_choose_csv(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv")])
        if p:
            self.net_csv_path = os.path.abspath(p)
            self.net_lbl_csv.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._net_meta_refresh()
            self.set_status("CSV READY", "good")

    def net_run(self):
        if not self.net_mgf_path or not self.net_csv_path:
            messagebox.showwarning("Warning", "Please select both MGF and CSV first.")
            self.set_status("MISSING INPUT", "warn")
            return

        target_dir = filedialog.askdirectory(title="Select output folder for Pure MFTMN")
        if not target_dir:
            return
        target_dir = os.path.abspath(target_dir)

        try:
            t0 = time.time()

            self.set_status("RUNNING NETWORK", "good")
            self.net_bar.set(0)
            self.net_prog_txt.configure(text="Loading spectra and network peak table...")
            self.btn_net_open_out.configure(state="disabled")

            # Save tolerance parameter so it survives theme switching.
            if hasattr(self, "ent_net_tol"):
                self.net_modcos_tol = self.ent_net_tol.get().strip() or "0.01"

            modcos_threshold = float(self.net_cos)
            modcos_tolerance = float(self.net_modcos_tol)

            specs, sids, peak_counts, precursor_mz_list = extract_spectra_for_modified_cosine(self.net_mgf_path)
            n = len(specs)

            df = read_feature_csv_safely(self.net_csv_path)
            df.columns = [str(c).strip() for c in df.columns]

            required_cols = ["Alignment ID", "Average Rt(min)", "Average Mz"]
            missing_cols = [col for col in required_cols if col not in df.columns]
            if missing_cols:
                raise ValueError(
                    f"CSV is missing required columns: {missing_cols}\n"
                    f"Pure MFTMN requires only: Alignment ID, Average Rt(min), Average Mz.\n"
                    f"It does not require MS/MS spectrum or sample-response columns."
                )

            df["Alignment ID"] = normalize_alignment_id_series(df["Alignment ID"])
            df["Average Rt(min)"] = pd.to_numeric(df["Average Rt(min)"], errors="coerce").fillna(0)
            df["Average Mz"] = pd.to_numeric(df["Average Mz"], errors="coerce").fillna(0)

            db = {}
            for _, r in df.iterrows():
                align_id = str(r["Alignment ID"]).strip()
                if not align_id:
                    continue
                db[align_id] = {
                    "rt": float(r["Average Rt(min)"]),
                    "mz": float(r["Average Mz"]),
                }

            self.net_bar.set(0.08)
            self.net_prog_txt.configure(text=f"Pairwise ModifiedCosine scoring... spectra: {n}")
            self.update_idletasks()

            engine = ModifiedCosine(tolerance=modcos_tolerance)

            edge_rows: List[Dict[str, Any]] = []
            score_rows: List[Dict[str, Any]] = []
            all_scores: List[float] = []

            total_pairs = 0
            id_matched_pairs = 0
            modcos_pass_pairs = 0

            for i in range(n):
                if n > 0:
                    self.net_bar.set(0.08 + 0.82 * (i / max(n, 1)))
                    self.update_idletasks()

                for j in range(i + 1, n):
                    total_pairs += 1

                    id1 = str(sids[i]).strip()
                    id2 = str(sids[j]).strip()

                    if id1 not in db or id2 not in db:
                        continue

                    id_matched_pairs += 1

                    score_result = engine.pair(specs[i], specs[j])
                    modcos_score = get_modified_cosine_score(score_result)
                    modcos_matches = get_modified_cosine_matches(score_result)

                    all_scores.append(modcos_score)

                    mz1 = db[id1]["mz"]
                    mz2 = db[id2]["mz"]
                    rt1 = db[id1]["rt"]
                    rt2 = db[id2]["rt"]

                    mz_diff = abs(mz1 - mz2)
                    rt_diff = abs(rt1 - rt2)

                    score_rows.append({
                        "ID1": id1,
                        "ID2": id2,
                        "Modified Cosine Value": modcos_score,
                        "Modified Cosine Matches": modcos_matches,
                        "MZ Diff": mz_diff,
                        "Retention Time Diff": rt_diff,
                    })

                    # Pure MFTMN: only MS/MS ModifiedCosine determines edges.
                    if modcos_score < modcos_threshold:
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

            self.net_prog_txt.configure(text="Exporting Pure MFTMN edges, nodes, summary and score distribution...")
            self.update_idletasks()

            edge_file_path = os.path.join(target_dir, "network_edges.csv")
            node_file_path = os.path.join(target_dir, "network_nodes.csv")
            summary_file_path = os.path.join(target_dir, "network_summary.csv")
            score_file_path = os.path.join(target_dir, "modcos_score_distribution.csv")

            edge_df = pd.DataFrame(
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
            edge_df.to_csv(edge_file_path, index=False, encoding="utf-8-sig")

            score_df = pd.DataFrame(
                score_rows,
                columns=[
                    "ID1",
                    "ID2",
                    "Modified Cosine Value",
                    "Modified Cosine Matches",
                    "MZ Diff",
                    "Retention Time Diff",
                ]
            )
            score_df.to_csv(score_file_path, index=False, encoding="utf-8-sig")

            involved_ids: Set[str] = set()
            if not edge_df.empty:
                involved_ids = set(edge_df["ID1"].astype(str)) | set(edge_df["ID2"].astype(str))

            degree_map: Dict[str, int] = {}
            if not edge_df.empty:
                for _, row in edge_df.iterrows():
                    id1 = str(row["ID1"]).strip()
                    id2 = str(row["ID2"]).strip()
                    degree_map[id1] = degree_map.get(id1, 0) + 1
                    degree_map[id2] = degree_map.get(id2, 0) + 1

            node_df = df.copy()
            node_df["In_network"] = node_df["Alignment ID"].astype(str).isin(involved_ids)
            node_df["Network_degree"] = (
                node_df["Alignment ID"]
                .astype(str)
                .map(degree_map)
                .fillna(0)
                .astype(int)
            )
            node_df.to_csv(node_file_path, index=False, encoding="utf-8-sig")

            score_counts = score_distribution_counts(all_scores)

            if all_scores:
                score_array = np.array(all_scores, dtype=float)
                score_min = float(score_array.min())
                score_max = float(score_array.max())
                score_mean = float(score_array.mean())
                score_median = float(np.median(score_array))
            else:
                score_min = score_max = score_mean = score_median = ""

            summary_rows = [
                ["Network type", "Pure MFTMN / ModifiedCosine"],
                ["MGF input file", self.net_mgf_path],
                ["CSV input file", self.net_csv_path],
                ["MGF spectra count", n],
                ["CSV feature count", len(df)],
                ["Total theoretical spectrum pairs", total_pairs],
                ["Pairs with IDs found in CSV", id_matched_pairs],
                ["Pairs passing ModifiedCosine threshold", modcos_pass_pairs],
                ["Final network edge count", len(edge_df)],
                ["Connected node count", len(involved_ids)],
                ["Total node table count", len(node_df)],
                ["ModifiedCosine threshold", modcos_threshold],
                ["ModifiedCosine tolerance", modcos_tolerance],
                ["ModifiedCosine score min", score_min],
                ["ModifiedCosine score max", score_max],
                ["ModifiedCosine score mean", score_mean],
                ["ModifiedCosine score median", score_median],
                ["ModifiedCosine pairs >= 0.1", score_counts["≥0.1"]],
                ["ModifiedCosine pairs >= 0.2", score_counts["≥0.2"]],
                ["ModifiedCosine pairs >= 0.3", score_counts["≥0.3"]],
                ["ModifiedCosine pairs >= 0.5", score_counts["≥0.5"]],
                ["ModifiedCosine pairs >= 0.7", score_counts["≥0.7"]],
                ["Sample-response similarity used", "No"],
                ["Equal fragment number used", "No"],
                ["Redundancy level used", "No"],
            ]

            with open(summary_file_path, "w", newline="", encoding="utf-8-sig") as fw:
                writer = csv.writer(fw)
                writer.writerow(["Item", "Value"])
                writer.writerows(summary_rows)

            self.net_bar.set(1)

            runtime_s = time.time() - t0
            runtime_txt = f"{runtime_s:.1f}s"

            self.summary_net = {
                "Network type": "Pure MFTMN / ModifiedCosine",
                "Input (MGF)": os.path.basename(self.net_mgf_path),
                "Input (CSV)": os.path.basename(self.net_csv_path),
                "ModifiedCosine threshold": f"{modcos_threshold:.2f}",
                "ModifiedCosine tolerance": f"{modcos_tolerance:g}",
                "Spectra loaded": str(n),
                "CSV features": str(len(df)),
                "Total spectrum pairs": str(total_pairs),
                "ID-matched pairs": str(id_matched_pairs),
                "Pairs passing threshold": str(modcos_pass_pairs),
                "Edges exported": str(len(edge_df)),
                "Connected nodes": str(len(involved_ids)),
                "Total nodes exported": str(len(node_df)),
                "Score mean / median": (
                    f"{score_mean:.4f} / {score_median:.4f}" if all_scores else "—"
                ),
                "Export": "network_edges.csv; network_nodes.csv; network_summary.csv; modcos_score_distribution.csv",
            }

            self.net_last_export_dir = target_dir
            # Smooth linkage to Module 4: use the same targeted MGF for MSP export.
            self.msp_mgf_path = self.net_mgf_path
            self.net_last_score_counts = score_counts
            self.net_last_kpis = {
                "spectra": str(n),
                "edges": str(len(edge_df)),
                "nodes": str(len(node_df)),
                "runtime": runtime_txt,
            }

            if hasattr(self, "net_summary_panel"):
                self.net_summary_panel.set_details(self.summary_net)
                self.net_summary_panel.set_export_dir(self.net_last_export_dir)
                self.net_summary_panel.update_score_distribution_chart(self.net_last_score_counts)
                self.net_summary_panel.set_kpis(
                    self.net_last_kpis["spectra"],
                    self.net_last_kpis["edges"],
                    self.net_last_kpis["nodes"],
                    self.net_last_kpis["runtime"],
                )

            self.net_prog_txt.configure(
                text=f"Done. Edges: {len(edge_df)}  Total nodes: {len(node_df)}  Runtime: {runtime_txt}"
            )
            self.btn_net_open_out.configure(state="normal")
            self.set_status("NETWORK DONE", "good")

            messagebox.showinfo(
                "Pure MFTMN done",
                f"Exported to:\n{target_dir}\n\n"
                f"Edges: {len(edge_df)}\n"
                f"Total nodes: {len(node_df)}\n"
                f"Score distribution: {os.path.basename(score_file_path)}"
            )

        except Exception as e:
            messagebox.showerror(
                "Error",
                f"{str(e)}\n\n"
                "Pure MFTMN requires CSV columns: Alignment ID, Average Rt(min), Average Mz.\n"
                "It does not require MS/MS spectrum or sample-response columns."
            )
            self.set_status("NETWORK ERROR", "bad")




    # ============================================================
    # MSP LIBRARY PAGE
    # ============================================================
    def _build_page_msp(self):
        page = ctk.CTkFrame(self.pages, fg_color="transparent")
        page.grid_columnconfigure(0, weight=1)
        page.grid_rowconfigure(0, weight=1)
        self.frames["MSP"] = page

        # Smooth linkage: if Module 2/3 already selected targeted MGF, reuse it as the recommended MGF.
        if not self.msp_mgf_path and self.net_mgf_path:
            self.msp_mgf_path = self.net_mgf_path

        scroll = ctk.CTkScrollableFrame(page, fg_color="transparent")
        scroll.grid(row=0, column=0, sticky="nsew")
        scroll.grid_columnconfigure((0, 1), weight=1)

        # ========================================================
        # LEFT: Build single-herb MSP from MGF + annotated CSV
        # ========================================================
        build_card = Card(
            scroll,
            self.P,
            "Build single-herb MSP",
            "MGF + annotated node CSV → annotated_spectral_library.msp. Fragment peaks are kept as in the MGF.",
        )
        build_card.grid(row=0, column=0, sticky="nsew", padx=(0, 8), pady=(0, 12))
        build_card.grid_columnconfigure(0, weight=1)

        build_inputs = ctk.CTkFrame(build_card, fg_color="transparent")
        build_inputs.grid(row=1, column=0, sticky="ew", padx=18, pady=(4, 8))
        build_inputs.grid_columnconfigure(1, weight=1)

        btn_mgf = ctk.CTkButton(
            build_inputs,
            text="Choose targeted MGF",
            height=36,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.msp_choose_mgf,
        )
        btn_mgf.grid(row=0, column=0, sticky="w", pady=(0, 8))
        self.msp_lbl_mgf = ctk.CTkLabel(build_inputs, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.msp_lbl_mgf.grid(row=0, column=1, sticky="w", padx=(12, 0), pady=(0, 8))

        btn_csv = ctk.CTkButton(
            build_inputs,
            text="Choose annotated nodes CSV",
            height=36,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.msp_choose_csv,
        )
        btn_csv.grid(row=1, column=0, sticky="w", pady=(0, 8))
        self.msp_lbl_csv = ctk.CTkLabel(build_inputs, text="No file selected", font=f(11), text_color=self.P["muted"])
        self.msp_lbl_csv.grid(row=1, column=1, sticky="w", padx=(12, 0), pady=(0, 8))

        self.msp_meta = ctk.CTkLabel(build_inputs, text="", font=f(11), text_color=self.P["muted"])
        self.msp_meta.grid(row=2, column=0, columnspan=2, sticky="w", pady=(0, 4))

        ctk.CTkLabel(
            build_card,
            text="Matching: CSV Alignment ID = MGF TITLE PEAKID / PEAKID / SCANS. No m/z or RT fallback matching.",
            font=f(10),
            text_color=self.P["muted"],
            wraplength=560,
            justify="left",
        ).grid(row=2, column=0, sticky="w", padx=18, pady=(0, 10))

        self.btn_msp_build_run = ctk.CTkButton(
            build_card,
            text="Build Single-herb MSP",
            height=44,
            corner_radius=14,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(13, "bold"),
            command=self.msp_run_build,
        )
        self.btn_msp_build_run.grid(row=3, column=0, sticky="ew", padx=18, pady=(0, 10))

        build_prog = ctk.CTkFrame(build_card, fg_color="transparent")
        build_prog.grid(row=4, column=0, sticky="ew", padx=18, pady=(0, 10))
        build_prog.grid_columnconfigure(0, weight=1)
        self.msp_build_bar = ctk.CTkProgressBar(build_prog)
        self.msp_build_bar.grid(row=0, column=0, sticky="ew")
        self.msp_build_bar.set(0)
        self.msp_build_prog_txt = ctk.CTkLabel(build_prog, text="", font=f(11), text_color=self.P["muted"])
        self.msp_build_prog_txt.grid(row=1, column=0, sticky="w", pady=(4, 0))
        self.btn_msp_build_open_out = ctk.CTkButton(
            build_prog,
            text="Open output folder",
            height=32,
            corner_radius=12,
            fg_color=self.P["primary_soft"],
            hover_color=self.P["primary_soft"],
            text_color=self.P["text"],
            font=f(11, "bold"),
            command=lambda: open_in_file_manager(self.msp_last_export_dir or ""),
        )
        self.btn_msp_build_open_out.grid(row=1, column=1, sticky="e", padx=(12, 0), pady=(2, 0))
        self.btn_msp_build_open_out.configure(state="normal" if self.msp_last_export_dir else "disabled")

        self.msp_build_summary = SummaryCard(build_card, self.P, "Build Summary")
        self.msp_build_summary.grid(row=5, column=0, sticky="ew", padx=18, pady=(0, 18))
        if self.summary_msp:
            self.msp_build_summary.clear()
            for k, v in self.summary_msp.items():
                self.msp_build_summary.add(k, v)

        # ========================================================
        # RIGHT: Merge multiple MSP libraries
        # ========================================================
        merge_card = Card(
            scroll,
            self.P,
            "Merge MSP libraries",
            "Upload multiple single-herb MSP files → integrated_merged_spectral_library.msp.",
        )
        merge_card.grid(row=0, column=1, sticky="nsew", padx=(8, 0), pady=(0, 12))
        merge_card.grid_columnconfigure(0, weight=1)

        merge_inputs = ctk.CTkFrame(merge_card, fg_color="transparent")
        merge_inputs.grid(row=1, column=0, sticky="ew", padx=18, pady=(4, 8))
        merge_inputs.grid_columnconfigure(1, weight=1)

        btn_files = ctk.CTkButton(
            merge_inputs,
            text="Choose MSP files",
            height=36,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(12, "bold"),
            command=self.msp_choose_merge_files,
        )
        btn_files.grid(row=0, column=0, sticky="w", pady=(0, 8))

        btn_folder = ctk.CTkButton(
            merge_inputs,
            text="Choose MSP folder",
            height=36,
            corner_radius=12,
            fg_color=self.P["primary_soft"],
            hover_color=self.P["primary_soft"],
            text_color=self.P["text"],
            font=f(12, "bold"),
            command=self.msp_choose_merge_folder,
        )
        btn_folder.grid(row=0, column=1, sticky="w", padx=(12, 0), pady=(0, 8))

        btn_clear = ctk.CTkButton(
            merge_inputs,
            text="Clear",
            height=32,
            width=76,
            corner_radius=12,
            fg_color=self.P["card2_bg"],
            hover_color=self.P["primary_soft"],
            text_color=self.P["muted"],
            font=f(11, "bold"),
            command=self.msp_clear_merge_files,
        )
        btn_clear.grid(row=0, column=2, sticky="e", padx=(12, 0), pady=(0, 8))

        self.msp_merge_lbl_files = ctk.CTkLabel(
            merge_inputs,
            text="No MSP files selected",
            font=f(11),
            text_color=self.P["muted"],
            justify="left",
            wraplength=560,
        )
        self.msp_merge_lbl_files.grid(row=1, column=0, columnspan=3, sticky="w", pady=(0, 8))

        rt_box = ctk.CTkFrame(merge_card, fg_color="transparent")
        rt_box.grid(row=2, column=0, sticky="ew", padx=18, pady=(0, 8))
        rt_box.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(rt_box, text="RT merge tolerance (min)", font=f(11, "bold"), text_color=self.P["muted"]).grid(
            row=0, column=0, sticky="w", padx=(0, 12)
        )
        self.ent_msp_merge_rt_tol = ctk.CTkEntry(rt_box, height=32, width=120)
        self.ent_msp_merge_rt_tol.insert(0, self.msp_merge_rt_tol)
        self.ent_msp_merge_rt_tol.grid(row=0, column=1, sticky="ew")

        ctk.CTkLabel(
            merge_card,
            text="Merge rule: Name + Formula + RT cluster. Precursor_type is not used for merging; it is kept only for traceability.",
            font=f(10),
            text_color=self.P["muted"],
            wraplength=560,
            justify="left",
        ).grid(row=3, column=0, sticky="w", padx=18, pady=(0, 10))

        self.btn_msp_merge_run = ctk.CTkButton(
            merge_card,
            text="Merge MSP Libraries",
            height=44,
            corner_radius=14,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(13, "bold"),
            command=self.msp_run_merge,
        )
        self.btn_msp_merge_run.grid(row=4, column=0, sticky="ew", padx=18, pady=(0, 10))

        merge_prog = ctk.CTkFrame(merge_card, fg_color="transparent")
        merge_prog.grid(row=5, column=0, sticky="ew", padx=18, pady=(0, 10))
        merge_prog.grid_columnconfigure(0, weight=1)
        self.msp_merge_bar = ctk.CTkProgressBar(merge_prog)
        self.msp_merge_bar.grid(row=0, column=0, sticky="ew")
        self.msp_merge_bar.set(0)
        self.msp_merge_prog_txt = ctk.CTkLabel(merge_prog, text="", font=f(11), text_color=self.P["muted"])
        self.msp_merge_prog_txt.grid(row=1, column=0, sticky="w", pady=(4, 0))
        self.btn_msp_merge_open_out = ctk.CTkButton(
            merge_prog,
            text="Open output folder",
            height=32,
            corner_radius=12,
            fg_color=self.P["primary_soft"],
            hover_color=self.P["primary_soft"],
            text_color=self.P["text"],
            font=f(11, "bold"),
            command=lambda: open_in_file_manager(self.msp_merge_last_export_dir or ""),
        )
        self.btn_msp_merge_open_out.grid(row=1, column=1, sticky="e", padx=(12, 0), pady=(2, 0))
        self.btn_msp_merge_open_out.configure(state="normal" if self.msp_merge_last_export_dir else "disabled")

        self.msp_merge_summary = SummaryCard(merge_card, self.P, "Merge Summary")
        self.msp_merge_summary.grid(row=6, column=0, sticky="ew", padx=18, pady=(0, 18))
        if self.summary_msp_merge:
            self.msp_merge_summary.clear()
            for k, v in self.summary_msp_merge.items():
                self.msp_merge_summary.add(k, v)

        if self.msp_mgf_path:
            self.msp_lbl_mgf.configure(text=os.path.basename(self.msp_mgf_path), text_color=self.P["text"])
        if self.msp_csv_path:
            self.msp_lbl_csv.configure(text=os.path.basename(self.msp_csv_path), text_color=self.P["text"])
        self._msp_meta_refresh()
        self._msp_merge_meta_refresh()

    def _msp_meta_refresh(self):
        if not hasattr(self, "msp_meta"):
            return
        parts = []
        if self.msp_mgf_path:
            m = file_meta(self.msp_mgf_path)
            parts.append(f"MGF: {m['size']} (mod {m['mtime']})")
        if self.msp_csv_path:
            m = file_meta(self.msp_csv_path)
            parts.append(f"CSV: {m['size']} (mod {m['mtime']})")
        self.msp_meta.configure(text="    |    ".join(parts))

    def _msp_merge_meta_refresh(self):
        if not hasattr(self, "msp_merge_lbl_files"):
            return
        if not self.msp_merge_files:
            self.msp_merge_lbl_files.configure(text="No MSP files selected", text_color=self.P["muted"])
            return
        names = [os.path.basename(p) for p in self.msp_merge_files]
        preview = "; ".join(names[:5])
        if len(names) > 5:
            preview += f"; ... (+{len(names)-5} more)"
        self.msp_merge_lbl_files.configure(text=f"{len(names)} MSP file(s): {preview}", text_color=self.P["text"])

    def msp_choose_mgf(self):
        p = filedialog.askopenfilename(filetypes=[("MGF Files", "*.mgf")])
        if p:
            self.msp_mgf_path = os.path.abspath(p)
            self.msp_lbl_mgf.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._msp_meta_refresh()
            self.set_status("MSP MGF READY", "good")

    def msp_choose_csv(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv")])
        if p:
            self.msp_csv_path = os.path.abspath(p)
            self.msp_lbl_csv.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._msp_meta_refresh()
            self.set_status("MSP CSV READY", "good")

    def msp_choose_merge_files(self):
        paths = filedialog.askopenfilenames(filetypes=[("MSP Files", "*.msp"), ("All files", "*.*")])
        if paths:
            for p in paths:
                ap = os.path.abspath(p)
                if ap not in self.msp_merge_files:
                    self.msp_merge_files.append(ap)
            self._msp_merge_meta_refresh()
            self.set_status("MERGE MSP READY", "good")

    def msp_choose_merge_folder(self):
        folder = filedialog.askdirectory(title="Select folder containing MSP files")
        if folder:
            files = sorted(str(p) for p in Path(folder).glob("*.msp"))
            if not files:
                messagebox.showwarning("No MSP files", "No .msp files were found in the selected folder.")
                return
            for p in files:
                ap = os.path.abspath(p)
                if ap not in self.msp_merge_files:
                    self.msp_merge_files.append(ap)
            self._msp_merge_meta_refresh()
            self.set_status("MERGE MSP READY", "good")

    def msp_clear_merge_files(self):
        self.msp_merge_files = []
        self._msp_merge_meta_refresh()
        self.set_status("MERGE MSP CLEARED", "warn")

    def msp_run_build(self):
        if not self.msp_mgf_path or not self.msp_csv_path:
            messagebox.showwarning("Warning", "Please select both targeted MGF and annotated nodes CSV first.")
            self.set_status("MISSING MSP INPUT", "warn")
            return

        target_dir = filedialog.askdirectory(title="Select output folder for single-herb MSP library")
        if not target_dir:
            return
        target_dir = os.path.abspath(target_dir)

        try:
            t0 = time.time()
            self.set_status("BUILDING MSP", "good")
            self.msp_build_bar.set(0)
            self.msp_build_prog_txt.configure(text="Reading annotated nodes and MGF spectra...")
            self.btn_msp_build_open_out.configure(state="disabled")
            self.update_idletasks()

            result = run_msp_build_pipeline(
                mgf_file=self.msp_mgf_path,
                annotated_nodes_csv=self.msp_csv_path,
                output_dir=target_dir,
            )

            self.msp_build_bar.set(1)
            runtime_s = time.time() - t0
            runtime_txt = f"{runtime_s:.1f}s"

            matched = int(result["matched_count"])
            csv_rows = int(result["csv_rows"])
            match_rate = (matched / csv_rows * 100) if csv_rows else 0.0

            self.summary_msp = {
                "Input (MGF)": os.path.basename(self.msp_mgf_path),
                "Input (Annotated CSV)": os.path.basename(self.msp_csv_path),
                "CSV annotated rows": str(result["csv_rows"]),
                "MGF spectra blocks": str(result["mgf_blocks"]),
                "Recognized MGF IDs": str(result["recognized_mgf_ids"]),
                "MSP records written": str(result["matched_count"]),
                "Unmatched CSV rows": str(result["unmatched_count"]),
                "Match rate": f"{match_rate:.2f}%",
                "Duplicate CSV Alignment IDs": str(result["duplicate_csv_ids"]),
                "Duplicate MGF IDs": str(result["duplicate_mgf_ids"]),
                "Fragment handling": "Original MGF peaks retained",
                "Export": "annotated_spectral_library.msp; msp_build_report.csv",
            }

            self.msp_last_export_dir = target_dir
            self.msp_last_kpis = {
                "csv": str(result["csv_rows"]),
                "mgf": str(result["mgf_blocks"]),
                "matched": str(result["matched_count"]),
                "runtime": runtime_txt,
            }

            self.msp_build_summary.clear()
            for k, v in self.summary_msp.items():
                self.msp_build_summary.add(k, v)

            # Friendly linkage: add the newly built single-herb MSP into the merge list.
            built_msp = os.path.abspath(result["msp_output"])
            if built_msp not in self.msp_merge_files:
                self.msp_merge_files.append(built_msp)
            self._msp_merge_meta_refresh()

            self.msp_build_prog_txt.configure(
                text=f"Done. MSP records: {result['matched_count']} / {result['csv_rows']}  Runtime: {runtime_txt}"
            )
            self.btn_msp_build_open_out.configure(state="normal")
            self.set_status("MSP DONE", "good")

            if matched == 0:
                messagebox.showwarning(
                    "MSP library built with 0 records",
                    "No MSP records were generated.\n\n"
                    "Please check whether CSV Alignment ID matches MGF TITLE PEAKID / PEAKID / SCANS.\n"
                    f"Report: {result['report_output']}"
                )
            else:
                messagebox.showinfo(
                    "Single-herb MSP built",
                    f"Exported to:\n{target_dir}\n\n"
                    f"MSP records: {result['matched_count']}\n"
                    f"Unmatched CSV rows: {result['unmatched_count']}\n"
                    f"MSP: {os.path.basename(result['msp_output'])}\n"
                    f"Report: {os.path.basename(result['report_output'])}"
                )

        except Exception as e:
            messagebox.showerror(
                "Error",
                f"{str(e)}\n\n"
                "Single-herb MSP builder requires annotated nodes CSV columns:\n"
                + ", ".join(MSP_REQUIRED_COLUMNS)
                + "\n\nMatching rule: CSV Alignment ID == MGF TITLE PEAKID; if PEAKID is absent, SCANS is used."
            )
            self.set_status("MSP ERROR", "bad")
            if hasattr(self, "msp_build_prog_txt"):
                self.msp_build_prog_txt.configure(text=f"Error: {str(e)}", text_color=self.P["bad"])
            if hasattr(self, "msp_build_bar"):
                self.msp_build_bar.set(0)

    # Backward-compatible alias for any old button binding.
    def msp_run(self):
        self.msp_run_build()

    def msp_run_merge(self):
        if not self.msp_merge_files:
            messagebox.showwarning("Warning", "Please choose one or more MSP files to merge first.")
            self.set_status("MISSING MERGE MSP", "warn")
            return

        target_dir = filedialog.askdirectory(title="Select output folder for merged MSP library")
        if not target_dir:
            return
        target_dir = os.path.abspath(target_dir)

        try:
            t0 = time.time()
            self.set_status("MERGING MSP", "good")
            self.msp_merge_bar.set(0)
            self.msp_merge_prog_txt.configure(text="Parsing MSP files and grouping records...")
            self.btn_msp_merge_open_out.configure(state="disabled")
            self.update_idletasks()

            self.msp_merge_rt_tol = self.ent_msp_merge_rt_tol.get().strip() if hasattr(self, "ent_msp_merge_rt_tol") else "0.30"
            rt_tol = float(self.msp_merge_rt_tol or "0.30")

            self.msp_merge_bar.set(0.30)
            self.update_idletasks()

            result = run_msp_merge_pipeline(
                input_msp_files=self.msp_merge_files,
                output_dir=target_dir,
                rt_tol=rt_tol,
            )

            self.msp_merge_bar.set(1)
            runtime_s = time.time() - t0
            runtime_txt = f"{runtime_s:.1f}s"

            self.summary_msp_merge = {
                "Input MSP files": str(result["input_file_count"]),
                "Raw MSP records": str(result["raw_record_count"]),
                "Usable records": str(result["usable_record_count"]),
                "Name + Formula groups": str(result["name_formula_group_count"]),
                "Final merged records": str(result["merged_output_record_count"]),
                "Merged clusters": str(result["merged_cluster_count"]),
                "Single-record clusters": str(result["single_cluster_count"]),
                "Formula-conflict names": str(result["formula_conflict_name_count"]),
                "RT tolerance": f"±{result['rt_merge_tol_min']} min",
                "Merge rule": "Name + Formula + RT cluster",
                "Export": "integrated_merged_spectral_library.msp; merge_report.csv; name_formula_conflicts.csv; merge_summary.txt",
            }
            self.msp_merge_last_export_dir = target_dir
            # Friendly linkage: the merged MSP is the recommended library for Module 5.
            if result.get("output_msp"):
                self.ann_msp_library_path = os.path.abspath(result["output_msp"])
                if hasattr(self, "ann_lbl_msp"):
                    self.ann_lbl_msp.configure(text=os.path.basename(self.ann_msp_library_path), text_color=self.P["text"])
                    self._ann_meta_refresh()
            self.msp_merge_last_kpis = {
                "files": str(result["input_file_count"]),
                "raw": str(result["raw_record_count"]),
                "merged": str(result["merged_output_record_count"]),
                "runtime": runtime_txt,
            }

            self.msp_merge_summary.clear()
            for k, v in self.summary_msp_merge.items():
                self.msp_merge_summary.add(k, v)

            self.msp_merge_prog_txt.configure(
                text=f"Done. Final merged records: {result['merged_output_record_count']}  Runtime: {runtime_txt}"
            )
            self.btn_msp_merge_open_out.configure(state="normal")
            self.set_status("MSP MERGE DONE", "good")

            messagebox.showinfo(
                "MSP merge done",
                f"Exported to:\n{target_dir}\n\n"
                f"Input MSP files: {result['input_file_count']}\n"
                f"Raw records: {result['raw_record_count']}\n"
                f"Final merged records: {result['merged_output_record_count']}\n"
                f"MSP: {os.path.basename(result['output_msp'])}\n"
                f"Report: {os.path.basename(result['output_report'])}"
            )

        except Exception as e:
            messagebox.showerror(
                "Error",
                f"{str(e)}\n\n"
                "Merge rule: Name + Formula + RT cluster. Precursor_type is not used for merge grouping."
            )
            self.set_status("MSP MERGE ERROR", "bad")
            if hasattr(self, "msp_merge_prog_txt"):
                self.msp_merge_prog_txt.configure(text=f"Error: {str(e)}", text_color=self.P["bad"])
            if hasattr(self, "msp_merge_bar"):
                self.msp_merge_bar.set(0)


    # ============================================================
    # PRESCRIPTION ANNOTATION PAGE / MODULE 5
    # ============================================================
    def _build_page_annotation(self):
        page = ctk.CTkScrollableFrame(self.pages, fg_color="transparent")
        page.grid_columnconfigure(0, weight=1)
        self.frames["ANNOTATE"] = page

        # ------------------------- Inputs -------------------------
        inputs = Card(
            page,
            self.P,
            "Inputs",
            "Use prescription Height table, optional prescription MGF, and the integrated MSP library generated in Module 4.",
        )
        inputs.grid(row=0, column=0, sticky="ew", pady=(0, 12))
        inputs.grid_columnconfigure((0, 1, 2), weight=1)

        def input_box(parent, col, title, button_text, label_attr, command, current_path):
            box = ctk.CTkFrame(parent, fg_color="transparent")
            box.grid(row=1, column=col, sticky="ew", padx=18, pady=(4, 12))
            box.grid_columnconfigure(1, weight=1)
            ctk.CTkLabel(box, text=title, font=f(11, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 4))
            btn = ctk.CTkButton(
                box,
                text=button_text,
                height=34,
                corner_radius=12,
                fg_color=self.P["primary"],
                hover_color=self.P["primary_hover"],
                font=f(11, "bold"),
                command=command,
            )
            btn.grid(row=1, column=0, sticky="w")
            lbl = ctk.CTkLabel(
                box,
                text=os.path.basename(current_path) if current_path else "No file selected",
                font=f(11),
                text_color=self.P["text"] if current_path else self.P["muted"],
            )
            lbl.grid(row=1, column=1, sticky="w", padx=(10, 0))
            setattr(self, label_attr, lbl)

        input_box(inputs, 0, "Prescription Height table", "Choose Height CSV", "ann_lbl_height", self.ann_choose_height, self.ann_height_table_path)
        input_box(inputs, 1, "Prescription MS/MS MGF", "Choose MGF", "ann_lbl_mgf", self.ann_choose_mgf, self.ann_mgf_path)
        input_box(inputs, 2, "Integrated MSP library", "Choose MSP", "ann_lbl_msp", self.ann_choose_msp, self.ann_msp_library_path)

        self.ann_meta = ctk.CTkLabel(inputs, text="", font=f(11), text_color=self.P["muted"])
        self.ann_meta.grid(row=2, column=0, columnspan=3, sticky="w", padx=18, pady=(0, 12))
        self._ann_meta_refresh()

        # ------------------------- Rules and columns -------------------------
        rules = Card(
            page,
            self.P,
            "Formula rules and Height columns",
            "Manually define prescription sample columns, blank columns, and herb-source composition rules.",
        )
        rules.grid(row=1, column=0, sticky="ew", pady=(0, 12))
        rules.grid_columnconfigure(0, weight=1)
        rules.grid_columnconfigure(1, weight=1)

        left = ctk.CTkFrame(rules, fg_color="transparent")
        left.grid(row=1, column=0, sticky="nsew", padx=18, pady=(4, 14))
        left.grid_columnconfigure(0, weight=1)
        ctk.CTkLabel(left, text="Sample columns", font=f(11, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, sticky="w", pady=(0, 4))
        self.ent_ann_samples = ctk.CTkEntry(left, height=32)
        self.ent_ann_samples.insert(0, self.ann_sample_columns)
        self.ent_ann_samples.grid(row=1, column=0, sticky="ew", pady=(0, 10))
        ctk.CTkLabel(left, text="Blank columns", font=f(11, "bold"), text_color=self.P["muted"]).grid(row=2, column=0, sticky="w", pady=(0, 4))
        self.ent_ann_blanks = ctk.CTkEntry(left, height=32)
        self.ent_ann_blanks.insert(0, self.ann_blank_columns)
        self.ent_ann_blanks.grid(row=3, column=0, sticky="ew", pady=(0, 6))
        ctk.CTkLabel(
            left,
            text="Example: sample columns = GX, GXB, ZXG; blank columns = Blank or Blank1, Blank2.",
            font=f(10),
            text_color=self.P["muted"],
            wraplength=420,
            justify="left",
        ).grid(row=4, column=0, sticky="w")

        right = ctk.CTkFrame(rules, fg_color="transparent")
        right.grid(row=1, column=1, sticky="nsew", padx=18, pady=(4, 14))
        right.grid_columnconfigure(0, weight=1)
        ctk.CTkLabel(right, text="Formula herb-source rules", font=f(11, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, sticky="w", pady=(0, 4))
        self.txt_ann_rules = ctk.CTkTextbox(right, height=118, corner_radius=12, border_width=1, border_color=self.P["stroke"])
        self.txt_ann_rules.insert("1.0", self.ann_herb_rules_text)
        self.txt_ann_rules.grid(row=1, column=0, sticky="ew")
        ctk.CTkLabel(
            right,
            text="Format: GX = TP, AMB. These rules constrain which herb sources are allowed for each prescription sample.",
            font=f(10),
            text_color=self.P["muted"],
            wraplength=520,
            justify="left",
        ).grid(row=2, column=0, sticky="w", pady=(6, 0))

        # ------------------------- Parameters -------------------------
        params = Card(
            page,
            self.P,
            "Matching parameters",
            "RT-first matching, formula-derived theoretical m/z, and MS/MS cosine scores for manual confirmation.",
        )
        params.grid(row=2, column=0, sticky="ew", pady=(0, 12))
        for i in range(5):
            params.grid_columnconfigure(i, weight=1)

        def param_entry(col: int, label: str, value: str):
            box = ctk.CTkFrame(params, fg_color="transparent")
            box.grid(row=1, column=col, sticky="ew", padx=14, pady=(4, 10))
            box.grid_columnconfigure(0, weight=1)
            ctk.CTkLabel(box, text=label, font=f(10, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, sticky="w", pady=(0, 3))
            ent = ctk.CTkEntry(box, height=30)
            ent.insert(0, value)
            ent.grid(row=1, column=0, sticky="ew")
            return ent

        ion_box = ctk.CTkFrame(params, fg_color="transparent")
        ion_box.grid(row=1, column=0, sticky="ew", padx=14, pady=(4, 10))
        ctk.CTkLabel(ion_box, text="Ion mode", font=f(10, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, sticky="w", pady=(0, 3))
        self.seg_ann_ion = ctk.CTkSegmentedButton(ion_box, values=["positive", "negative", "both"])
        self.seg_ann_ion.set(self.ann_ion_mode)
        self.seg_ann_ion.grid(row=1, column=0, sticky="ew")

        self.ent_ann_rt = param_entry(1, "RT tolerance (min)", self.ann_rt_tol)
        self.ent_ann_ppm = param_entry(2, "MS1 tolerance (ppm)", self.ann_mz_ppm)
        self.ent_ann_frag = param_entry(3, "MS/MS fragment tol (Da)", self.ann_frag_tol)
        self.ent_ann_modcos = param_entry(4, "ModifiedCosine threshold", self.ann_modcos)

        bottom = ctk.CTkFrame(params, fg_color="transparent")
        bottom.grid(row=2, column=0, columnspan=5, sticky="ew", padx=14, pady=(0, 12))
        bottom.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(bottom, text="Final output", font=f(10, "bold"), text_color=self.P["muted"]).grid(row=0, column=0, sticky="w", padx=(0, 10))
        self.seg_ann_output = ctk.CTkSegmentedButton(bottom, values=["ms1_all", "msms_pass"])
        self.seg_ann_output.set(self.ann_final_output_level)
        self.seg_ann_output.grid(row=0, column=1, sticky="w")
        self.chk_ann_positive = ctk.CTkCheckBox(
            bottom,
            text="Require final_prescription not empty",
            font=f(11),
            text_color=self.P["muted"],
            checkbox_width=20,
            checkbox_height=20,
        )
        if self.ann_filter_final_positive:
            self.chk_ann_positive.select()
        self.chk_ann_positive.grid(row=0, column=2, sticky="e", padx=(18, 0))

        # ------------------------- Run -------------------------
        run = Card(page, self.P, "Run", "Export final annotation table, all candidate matches, and run report.")
        run.grid(row=3, column=0, sticky="ew", pady=(0, 12))
        run.grid_columnconfigure(0, weight=1)
        self.btn_ann_run = ctk.CTkButton(
            run,
            text="Run Prescription Annotation",
            height=42,
            corner_radius=14,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(13, "bold"),
            command=self.ann_run,
        )
        self.btn_ann_run.grid(row=1, column=0, sticky="ew", padx=18, pady=(4, 10))
        self.ann_bar = ctk.CTkProgressBar(run, height=12, corner_radius=8)
        self.ann_bar.set(0)
        self.ann_bar.grid(row=2, column=0, sticky="ew", padx=18, pady=(0, 8))
        self.ann_prog_txt = ctk.CTkLabel(run, text="Ready.", font=f(11), text_color=self.P["muted"])
        self.ann_prog_txt.grid(row=3, column=0, sticky="w", padx=18, pady=(0, 12))

        # ------------------------- Results -------------------------
        results = Card(page, self.P, "Results / Summary", "Key annotation statistics and output files.")
        results.grid(row=4, column=0, sticky="ew", pady=(0, 18))
        results.grid_columnconfigure(0, weight=1)
        self.ann_summary = SummaryCard(results, self.P, title="Prescription Annotation Summary")
        self.ann_summary.grid(row=1, column=0, sticky="ew", padx=18, pady=(4, 12))
        export = ctk.CTkFrame(results, fg_color="transparent")
        export.grid(row=2, column=0, sticky="ew", padx=18, pady=(0, 14))
        export.grid_columnconfigure(0, weight=1)
        self.btn_ann_open_out = ctk.CTkButton(
            export,
            text="Open output folder",
            height=36,
            corner_radius=12,
            fg_color=self.P["primary"],
            hover_color=self.P["primary_hover"],
            font=f(11, "bold"),
            command=lambda: open_in_file_manager(self.ann_last_export_dir or ""),
        )
        self.btn_ann_open_out.grid(row=0, column=1, sticky="e")
        self.btn_ann_open_out.configure(state="normal" if self.ann_last_export_dir else "disabled")

    def _ann_meta_refresh(self):
        if not hasattr(self, "ann_meta"):
            return
        parts = []
        for label, path in [("Height", self.ann_height_table_path), ("MGF", self.ann_mgf_path), ("MSP", self.ann_msp_library_path)]:
            if path:
                try:
                    m = file_meta(path)
                    parts.append(f"{label}: {m['name']} ({m['size']})")
                except Exception:
                    parts.append(f"{label}: {os.path.basename(path)}")
        self.ann_meta.configure(text="    |    ".join(parts) if parts else "No annotation input files selected.")

    def ann_choose_height(self):
        p = filedialog.askopenfilename(filetypes=[("CSV Files", "*.csv"), ("All files", "*.*")])
        if p:
            self.ann_height_table_path = os.path.abspath(p)
            self.ann_lbl_height.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._ann_meta_refresh()
            self.set_status("HEIGHT READY", "good")

    def ann_choose_mgf(self):
        p = filedialog.askopenfilename(filetypes=[("MGF Files", "*.mgf"), ("All files", "*.*")])
        if p:
            self.ann_mgf_path = os.path.abspath(p)
            self.ann_lbl_mgf.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._ann_meta_refresh()
            self.set_status("ANNOTATION MGF READY", "good")

    def ann_choose_msp(self):
        p = filedialog.askopenfilename(filetypes=[("MSP Files", "*.msp"), ("All files", "*.*")])
        if p:
            self.ann_msp_library_path = os.path.abspath(p)
            self.ann_lbl_msp.configure(text=os.path.basename(p), text_color=self.P["text"])
            self._ann_meta_refresh()
            self.set_status("MSP LIBRARY READY", "good")

    def ann_run(self):
        if not self.ann_height_table_path or not self.ann_msp_library_path:
            messagebox.showwarning("Warning", "Please select prescription Height CSV and integrated MSP library first.\n\nMGF is optional.")
            self.set_status("MISSING ANNOTATION INPUT", "warn")
            return

        target_dir = filedialog.askdirectory(title="Select output folder for prescription annotation results")
        if not target_dir:
            return
        target_dir = os.path.abspath(target_dir)

        try:
            t0 = time.time()
            self.set_status("ANNOTATING PRESCRIPTION", "good")
            self.ann_bar.set(0)
            self.ann_prog_txt.configure(text="Reading Height table, MGF and integrated MSP library...", text_color=self.P["muted"])
            self.btn_ann_open_out.configure(state="disabled")
            self.update_idletasks()

            self.ann_sample_columns = self.ent_ann_samples.get().strip()
            self.ann_blank_columns = self.ent_ann_blanks.get().strip()
            self.ann_herb_rules_text = self.txt_ann_rules.get("1.0", "end").strip()
            self.ann_ion_mode = self.seg_ann_ion.get()
            self.ann_rt_tol = self.ent_ann_rt.get().strip()
            self.ann_mz_ppm = self.ent_ann_ppm.get().strip()
            self.ann_frag_tol = self.ent_ann_frag.get().strip()
            self.ann_modcos = self.ent_ann_modcos.get().strip()
            self.ann_final_output_level = self.seg_ann_output.get()
            self.ann_filter_final_positive = bool(self.chk_ann_positive.get())

            sample_cols = split_user_columns(self.ann_sample_columns)
            blank_cols = split_user_columns(self.ann_blank_columns)
            self.ann_bar.set(0.20)
            self.update_idletasks()

            result = run_prescription_annotation_pipeline(
                height_table_file=self.ann_height_table_path,
                experimental_mgf_file=self.ann_mgf_path,
                msp_library_file=self.ann_msp_library_path,
                output_dir=target_dir,
                sample_columns=sample_cols,
                blank_columns=blank_cols,
                herb_rules_text=self.ann_herb_rules_text,
                ion_mode=self.ann_ion_mode,
                rt_tol_min=float(self.ann_rt_tol),
                mz_tol_ppm=float(self.ann_mz_ppm),
                fragment_tol_da=float(self.ann_frag_tol),
                modified_cosine_threshold=float(self.ann_modcos),
                final_output_level=self.ann_final_output_level,
                filter_final_by_prescription_positive=self.ann_filter_final_positive,
            )
            self.ann_bar.set(1)
            runtime_txt = f"{time.time() - t0:.1f}s"
            summary = result["summary"]
            paths = result["paths"]

            self.summary_ann = {
                "Input Height table": os.path.basename(self.ann_height_table_path),
                "Input MGF": os.path.basename(self.ann_mgf_path) if self.ann_mgf_path else "Not selected; Height MS/MS spectrum fallback",
                "Input MSP library": os.path.basename(self.ann_msp_library_path),
                "Height features": str(summary.get("feature_count", "")),
                "MGF spectra": str(summary.get("mgf_spectrum_count", 0)),
                "MSP records valid": str(summary.get("msp_records_valid_formula_rt_msms", "")),
                "MSP after herb prefilter": str(summary.get("msp_records_after_herb_prefilter", "")),
                "RT candidate pairs": str(summary.get("rt_candidate_pairs", "")),
                "MS1 candidate pairs": str(summary.get("ms1_candidate_pairs", "")),
                "MS/MS pass pairs": str(summary.get("msms_pass_pairs", "")),
                "Final output rows": str(summary.get("final_output_rows", "")),
                "Final output features": str(summary.get("final_output_features", "")),
                "Active prescriptions": str(summary.get("active_prescriptions", "")),
                "Ion mode": self.ann_ion_mode,
                "RT / MS1 / MS2 thresholds": f"±{self.ann_rt_tol} min / ±{self.ann_mz_ppm} ppm / {self.ann_frag_tol} Da",
                "Export": "prescription_annotation_results.csv/xlsx; all_candidate_matches.csv; annotation_run_report.txt",
            }
            self.ann_last_export_dir = target_dir
            self.ann_last_kpis = {
                "features": str(summary.get("feature_count", "—")),
                "msp": str(summary.get("msp_records_valid_formula_rt_msms", "—")),
                "rows": str(summary.get("final_output_rows", "—")),
                "runtime": runtime_txt,
            }

            self.ann_summary.clear()
            for k, v in self.summary_ann.items():
                self.ann_summary.add(k, v)

            self.ann_prog_txt.configure(text=f"Done. Final rows: {summary.get('final_output_rows', 0)}  Runtime: {runtime_txt}")
            self.btn_ann_open_out.configure(state="normal")
            self.set_status("ANNOTATION DONE", "good")

            messagebox.showinfo(
                "Prescription annotation done",
                f"Exported to:\n{target_dir}\n\n"
                f"Final rows: {summary.get('final_output_rows', 0)}\n"
                f"Final features: {summary.get('final_output_features', 0)}\n"
                f"CSV: {os.path.basename(paths.get('final_csv', ''))}\n"
                f"Report: {os.path.basename(paths.get('report_txt', ''))}"
            )

        except Exception as e:
            messagebox.showerror(
                "Error",
                f"{str(e)}\n\n"
                "Module 5 requires: Height CSV with Alignment ID / Average Rt(min) / Average Mz / MS/MS spectrum; "
                "manual sample/blank columns; herb-source rules; and an integrated MSP library from Module 4."
            )
            self.set_status("ANNOTATION ERROR", "bad")
            if hasattr(self, "ann_prog_txt"):
                self.ann_prog_txt.configure(text=f"Error: {str(e)}", text_color=self.P["bad"])
            if hasattr(self, "ann_bar"):
                self.ann_bar.set(0)


# ============================================================
# ✅ One-click EXE builder (calls PyInstaller)
# ============================================================
def build_exe(onefile: bool = False):
    """
    Build exe to ./dist using PyInstaller.
    - default: onedir (more stable for heavy scientific stack)
    - onefile: single exe (bigger, slower start)
    """
    # basic sanity
    try:
        import PyInstaller  # noqa: F401
    except Exception:
        raise RuntimeError("PyInstaller not installed. Run: pip install pyinstaller")

    script_path = os.path.abspath(__file__)
    app_name = "TCMWorkstation"

    cmd = [
        sys.executable, "-m", "PyInstaller",
        "--noconfirm",
        "--clean",
        "--windowed",
        "--name", app_name,
    ]
    cmd.append("--onefile" if onefile else "--onedir")

    # Collect packages with data/binaries for robust packaging
    # (You can remove some if you want smaller build, but this is the highest success rate.)
    collect_pkgs = ["customtkinter", "matplotlib", "scipy", "shapely", "sklearn", "matchms"]
    for pkg in collect_pkgs:
        cmd += ["--collect-all", pkg]

    # Extra hidden imports that sometimes bite on Windows
    hidden = [
        "sklearn.utils._cython_blas",
        "sklearn.neighbors.typedefs",
        "sklearn.tree._utils",
        "scipy.special._ufuncs",
        "scipy.linalg.cython_lapack",
    ]
    for h in hidden:
        cmd += ["--hidden-import", h]

    cmd.append(script_path)

    print("\n[PyInstaller CMD]\n" + " ".join(cmd) + "\n")
    subprocess.run(cmd, check=True)

    dist_path = os.path.join(os.path.dirname(script_path), "dist")
    print(f"[DONE] EXE generated in: {dist_path}")


def main():
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument("--build-exe", action="store_true", help="Build Windows exe via PyInstaller")
    parser.add_argument("--onefile", action="store_true", help="Build as onefile exe (otherwise onedir)")
    args, _ = parser.parse_known_args()

    if args.build_exe:
        build_exe(onefile=args.onefile)
        return

    app = TCMWorkstation()
    app.mainloop()


if __name__ == "__main__":
    mp.freeze_support()  # ✅ critical for PyInstaller on Windows
    main()
