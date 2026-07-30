#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Mass Defect Filtering of LC-MS Features

This script performs blank filtering followed by mass defect filtering
(MDF) of LC-MS features exported from MS-DIAL.

Workflow
--------
1. Read the theoretical mass defect window from MDF_Window.csv.
2. Read the original MS-DIAL alignment table from Detected_Ions.csv.
3. Remove background-related features using a sample-to-blank intensity
   ratio threshold.
4. Construct a convex-hull polygon from the theoretical mass defect
   distribution.
5. Retain experimental features located within or close to the theoretical
   MDF polygon.
6. Export the blank-filtered and MDF-filtered feature tables.

Input files
-----------
1. MDF_Window.csv
   A theoretical MDF reference table containing an m/z column.

2. Detected_Ions.csv
   An original MS-DIAL alignment table. The first four rows contain sample
   metadata, and the fifth row contains the actual column headers.

Output files
------------
1. blank_filtered_Detected_Ions.csv
   Intermediate feature table after blank filtering.

2. MDF_filtered_features.csv
   Final feature table after blank filtering and MDF filtering.

Filtering criteria
------------------
1. Blank filtering:
   sample intensity >= blank intensity × 5.

2. MDF filtering:
   the feature is retained when its distance from the theoretical convex-hull
   polygon is <= 25 mDa or when it is located inside the polygon.
"""

# Import required libraries
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull
from shapely.geometry import Point, Polygon


# ============================================================
# 0. Parameter settings
# ============================================================

# Theoretical MDF window file
MDF_WINDOW_FILE = "MDF_Window.csv"

# Original peak table or alignment result exported from MS-DIAL
DETECTED_IONS_FILE = "Detected_Ions.csv"

# The first four rows of the original MS-DIAL export contain:
# Class, File type, Injection order, and Batch ID.
# The fifth row contains the actual column headers; therefore, header=4.
MSDIAL_HEADER_ROW = 4

# Column containing the experimentally detected m/z values
MZ_COLUMN = "Average Mz"

# Blank sample columns
# For one blank sample, use one column name, for example: ["blank"].
# For multiple blank replicates, list all corresponding columns,
# for example: ["blank1", "blank2", "blank3"].
BLANK_COLUMNS = ["KB"]

# Sample columns
# For one sample column, use one column name, for example: ["AFI"].
# For multiple sample replicates, list all corresponding columns,
# for example: ["AFI1", "AFI2", "AFI3"].
SAMPLE_COLUMNS = ["xiebai"]

# Sample-to-blank fold-change threshold
# A feature is retained when:
# sample intensity >= blank intensity × BLANK_FOLD_CHANGE.
BLANK_FOLD_CHANGE = 5.0

# Minimum sample intensity when the blank intensity is zero
# A value of 0 means that a feature is retained when sample intensity > 0.
MIN_SAMPLE_INTENSITY = 0.0

# Boundary tolerance of the MDF convex-hull polygon, expressed in mDa
MDF_BOUNDARY_TOLERANCE = 25.0


# ============================================================
# 1. Read the original MS-DIAL Detected_Ions.csv file
# ============================================================

def read_msdial_detected_ions(file_path):
    """
    Read the original Detected_Ions.csv file exported from MS-DIAL.

    The original MS-DIAL export contains:
    Row 1: Class
    Row 2: File type
    Row 3: Injection order
    Row 4: Batch ID
    Row 5: Actual column headers

    This function:
    1. Reads the fifth row as the actual header.
    2. Uses Average Mz as the experimental m/z column.
    3. Creates a standardized internal column named m/z.

    Parameters
    ----------
    file_path : str
        Path to the original MS-DIAL alignment table.

    Returns
    -------
    pandas.DataFrame
        MS-DIAL feature table containing a standardized m/z column.
    """

    df = pd.read_csv(
        file_path,
        header=MSDIAL_HEADER_ROW,
        encoding="utf-8-sig",
        dtype=str,
        low_memory=False
    )

    # Remove leading and trailing whitespace from column names
    df.columns = [str(col).strip() for col in df.columns]

    if MZ_COLUMN not in df.columns:
        raise ValueError(
            f"The required m/z column was not found: {MZ_COLUMN}\n"
            f"Columns detected in the input file: {list(df.columns)}"
        )

    # Copy Average Mz into the standardized internal m/z column
    df["m/z"] = pd.to_numeric(df[MZ_COLUMN], errors="coerce")

    # Remove rows without valid m/z values
    df = df.dropna(subset=["m/z"]).copy()

    return df


# ============================================================
# 2. Blank filtering
# ============================================================

def blank_filter(df):
    """
    Remove background-related features using blank sample intensities.

    Retention criteria
    ------------------
    1. When blank_mean > 0:
       sample_mean >= blank_mean × BLANK_FOLD_CHANGE.

    2. When blank_mean = 0:
       sample_mean > MIN_SAMPLE_INTENSITY.

    Parameters
    ----------
    df : pandas.DataFrame
        Original MS-DIAL feature table.

    Returns
    -------
    pandas.DataFrame
        Feature table after blank filtering.
    """

    df = df.copy()

    # Verify that all specified blank columns are present
    for col in BLANK_COLUMNS:
        if col not in df.columns:
            raise ValueError(
                f"The specified blank column was not found: {col}\n"
                "Please ensure that BLANK_COLUMNS matches the column names "
                "in the MS-DIAL alignment table."
            )

    # Verify that all specified sample columns are present
    for col in SAMPLE_COLUMNS:
        if col not in df.columns:
            raise ValueError(
                f"The specified sample column was not found: {col}\n"
                "Please ensure that SAMPLE_COLUMNS matches the column names "
                "in the MS-DIAL alignment table."
            )

    # Convert blank and sample intensity columns to numeric values
    for col in BLANK_COLUMNS + SAMPLE_COLUMNS:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)

    # Calculate the mean intensity of blank replicates
    # When only one blank column is provided, its value is used directly.
    df["blank_mean"] = df[BLANK_COLUMNS].mean(axis=1)

    # Calculate the mean intensity of sample replicates
    # When only one sample column is provided, its value is used directly.
    df["sample_mean"] = df[SAMPLE_COLUMNS].mean(axis=1)

    blank = df["blank_mean"].to_numpy(dtype=float)
    sample = df["sample_mean"].to_numpy(dtype=float)

    # Calculate the sample-to-blank intensity ratio
    ratio = np.zeros_like(sample, dtype=float)

    positive_blank_mask = blank > 0
    ratio[positive_blank_mask] = (
        sample[positive_blank_mask] / blank[positive_blank_mask]
    )

    zero_blank_mask = blank == 0
    ratio[zero_blank_mask] = np.where(
        sample[zero_blank_mask] > MIN_SAMPLE_INTENSITY,
        np.inf,
        0
    )

    df["sample_blank_ratio"] = ratio

    # Apply the blank-filtering criteria
    blank_keep_mask = (
        ((blank > 0) & (sample >= blank * BLANK_FOLD_CHANGE)) |
        ((blank == 0) & (sample > MIN_SAMPLE_INTENSITY))
    )

    df["blank_filter_passed"] = blank_keep_mask

    filtered_df = df[blank_keep_mask].copy()

    return filtered_df


# ============================================================
# 3. Read the theoretical MDF window
# ============================================================

df = pd.read_csv(MDF_WINDOW_FILE)

# Verify that the theoretical MDF window contains an m/z column
if "m/z" not in df.columns:
    raise ValueError(
        "The required 'm/z' column was not found in MDF_Window.csv. "
        "Please check the theoretical MDF window file."
    )

df["m/z"] = pd.to_numeric(df["m/z"], errors="coerce")
df = df.dropna(subset=["m/z"]).copy()

# Calculate the integer mass and mass-defect components
df["Da"] = df["m/z"].astype(int)
df["mDa"] = (df["m/z"] - df["Da"]) * 1000


# ============================================================
# 4. Plot 1: Theoretical mass-defect distribution
# ============================================================

plt.scatter(
    df["Da"],
    df["mDa"],
    c="blue",
    label="Theoretical features"
)

plt.xlabel("Nominal mass (Da)")
plt.ylabel("Mass defect (mDa)")
plt.title("Theoretical Mass-Defect Distribution")
plt.legend()
plt.show()


# ============================================================
# 5. Construct the theoretical MDF convex-hull polygon
# ============================================================

hull = ConvexHull(df[["Da", "mDa"]])

# Plot 2: Theoretical convex-hull polygon
plt.plot(
    df["Da"],
    df["mDa"],
    "o"
)

for simplex in hull.simplices:
    plt.plot(
        df["Da"].iloc[simplex],
        df["mDa"].iloc[simplex],
        "k-"
    )

plt.xlabel("Nominal mass (Da)")
plt.ylabel("Mass defect (mDa)")
plt.title("Convex Hull of the Theoretical MDF Window")
plt.show()

# Obtain the vertices of the convex-hull polygon
polygon_vertices = hull.vertices.tolist()

# Append the first vertex to close the polygon
polygon_vertices.append(polygon_vertices[0])

polygon = df.iloc[polygon_vertices]

# Convert the polygon coordinates into a Shapely Polygon object
polygon_coords = np.array(polygon[["Da", "mDa"]])
polygon_shapely = Polygon(polygon_coords)


# ============================================================
# 6. Read the original MS-DIAL Detected_Ions.csv file
# ============================================================

df2_raw = read_msdial_detected_ions(DETECTED_IONS_FILE)

print(f"Original detected features: {len(df2_raw)}")


# ============================================================
# 7. Perform blank filtering
# ============================================================

df2 = blank_filter(df2_raw)

print(f"Features retained after blank filtering: {len(df2)}")

# Save the intermediate blank-filtered feature table
df2.to_csv(
    "blank_filtered_Detected_Ions.csv",
    index=False,
    encoding="utf-8-sig"
)


# ============================================================
# 8. Calculate nominal mass and mass defect for experimental features
# ============================================================

df2["Da"] = df2["m/z"].astype(int)
df2["mDa"] = (df2["m/z"] - df2["Da"]) * 1000


# ============================================================
# 9. Plot 3: Blank-filtered experimental features
# ============================================================

plt.scatter(
    df2["Da"],
    df2["mDa"],
    c="green",
    label="Blank-filtered experimental features"
)

plt.xlabel("Nominal mass (Da)")
plt.ylabel("Mass defect (mDa)")
plt.title("Mass-Defect Distribution after Blank Filtering")
plt.legend()
plt.show()


# ============================================================
# 10. Perform mass defect filtering
# ============================================================

actual_coords = np.array(df2[["Da", "mDa"]])
actual_points = [Point(xy) for xy in actual_coords]

# Calculate the distance of each experimental feature from the
# theoretical MDF convex-hull polygon
distances = [
    polygon_shapely.distance(point)
    for point in actual_points
]

# Retain an experimental feature when:
# 1. Its distance from the MDF polygon is <= 25 mDa, or
# 2. It is located inside the MDF polygon.
mask = np.array([
    (distance <= MDF_BOUNDARY_TOLERANCE)
    or polygon_shapely.contains(point)
    for distance, point in zip(distances, actual_points)
])

# Retain the experimental features that pass the MDF criteria
filtered = df2[mask].copy()

# Add MDF-filtering traceability information
filtered["MDF_distance"] = np.array(distances)[mask]
filtered["MDF_filter_passed"] = True

# Export the final MDF-filtered feature table
filtered.to_csv(
    "MDF_filtered_features.csv",
    index=False,
    encoding="utf-8-sig"
)

print(f"Features retained after MDF filtering: {len(filtered)}")
print("Output file: MDF_filtered_features.csv")


# ============================================================
# 11. Plot 4: MDF-filtered experimental features
# ============================================================

plt.plot(
    df2["Da"],
    df2["mDa"],
    "o",
    label="Blank-filtered experimental features"
)

plt.plot(
    filtered["Da"],
    filtered["mDa"],
    "ro",
    label="MDF-filtered experimental features"
)

plt.plot(
    polygon["Da"],
    polygon["mDa"],
    "k-",
    label="Theoretical MDF boundary"
)

plt.xlabel("Nominal mass (Da)")
plt.ylabel("Mass defect (mDa)")
plt.title("Experimental Features Retained by MDF")
plt.legend()
plt.show()


# ============================================================
# 12. Print summary statistics
# ============================================================

original_count = len(df2_raw)
blank_filtered_count = len(df2)
mdf_filtered_count = len(filtered)

print("\nMDF filtering summary")
print("---------------------")
print(f"Original detected features: {original_count}")
print(f"Features retained after blank filtering: {blank_filtered_count}")
print(f"Features retained after MDF filtering: {mdf_filtered_count}")

if original_count > 0:
    print(
        "Blank-filtering retention rate: "
        f"{blank_filtered_count / original_count * 100:.2f}%"
    )

if blank_filtered_count > 0:
    print(
        "MDF retention rate after blank filtering: "
        f"{mdf_filtered_count / blank_filtered_count * 100:.2f}%"
    )

if original_count > 0:
    print(
        "Overall retention rate: "
        f"{mdf_filtered_count / original_count * 100:.2f}%"
    )