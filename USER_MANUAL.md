# TCM-MFTMN User Manual

## 1. Purpose of this manual

This manual guides users through the complete TCM-MFTMN workflow, beginning with MS-DIAL data preprocessing and proceeding through:

1. blank filtering and mass defect filtering (MDF) of single-herb LC–MS features;
2. diagnostic ion filtering (DIF) and neutral loss filtering (NLF);
3. targeted molecular-network construction;
4. preparation of annotated network-node tables;
5. generation of single-herb MSP spectral libraries;
6. merging of multiple single-herb MSP libraries;
7. automated annotation of TCM prescriptions; and
8. single-herb source tracing.

The workflow can be run either through the standalone Python scripts or through the graphical workstation, `tcm_mftmn_automated_workstation.py`.

---

# Part I. Preparation before analysis

## 2. Recommended data organization

It is recommended to organize single-herb and prescription data in separate directories:

```text
project/
├── single_herbs/
│   ├── Herb_A/
│   ├── Herb_B/
│   └── Herb_C/
├── prescription/
├── integrated_library/
└── results/
```

Each single herb should be processed independently through the first four analytical modules and used to generate its own MSP library. Prescription samples are not used to build the single-herb MSP libraries. Instead, they are annotated in the final stage using the merged in-house single-herb MSP database.

Positive- and negative-ion data can be processed separately. Their resulting MSP libraries may be selected or integrated during the subsequent merging step according to the study design.

---

## 3. MS-DIAL data preprocessing

### 3.1 Importing raw data

Import the vendor-format raw files directly into MS-DIAL, or first convert them into a format supported by MS-DIAL. The following practices are recommended:

- create separate MS-DIAL projects for positive- and negative-ion data;
- use the same LC–MS method for single-herb samples, prescription samples, blanks, and quality-control samples;
- assign a clear and unique file name to every sample;
- correctly label Sample, Blank, and QC file types in MS-DIAL; and
- retain the MS/MS spectra acquired by data-dependent acquisition (DDA).

### 3.2 Peak detection and alignment

Complete the following steps in MS-DIAL:

1. peak detection;
2. deconvolution;
3. alignment;
4. peak-height table generation; and
5. MS/MS spectrum export.

MS1, MS2, and retention-time tolerances should be selected according to the mass resolution, mass accuracy, chromatographic stability, and data quality of the analytical platform. For high-resolution Orbitrap data, the following settings may be used as an example:

```text
MS1 tolerance: 0.01 Da
MS2 tolerance: 0.025 Da
Minimum peak height: 1 × 10^6
```

These values are not universal defaults. The settings used for a specific study should be selected and documented according to the actual dataset.

### 3.3 Blank filtering in MS-DIAL

The MDF module performs background filtering using the specified sample and blank response columns. The default relationship implemented in the script is:

```text
sample_mean ≥ blank_mean × 5
```

To avoid untraceable duplicate filtering, it is recommended to retain the complete MS-DIAL Alignment Height table containing both sample and blank response columns and allow the MDF module to perform the blank filtering.

When blank filtering has already been applied in MS-DIAL, this should be documented in the analytical record, and the user should confirm that repeated filtering does not remove genuine low-abundance features.

### 3.4 Exporting the Height table

Export the Height table from the MS-DIAL alignment results. A typical file structure compatible with the current code is:

```text
Row 1: Class
Row 2: File type
Row 3: Injection order
Row 4: Batch ID
Row 5: Actual column names
```

The actual header row should contain at least:

```text
Alignment ID
Average Rt(min)
Average Mz
MS/MS spectrum
```

The columns located after `MS/MS spectrum` contain the peak-height responses of the samples, blanks, or QC files.

For single-herb MSP-library construction, name the file:

```text
Detected_Ions.csv
```

For automated prescription annotation, name the file:

```text
prescription_height_table.csv
```

Both files are MS-DIAL Alignment Height tables; they are used at different stages of the workflow.

### 3.5 Exporting the complete MGF file

Export the complete MS/MS spectra corresponding to the aligned features from MS-DIAL.

For the single-herb stage, the recommended file name is:

```text
MSDIAL_raw_MS2_spectra.mgf
```

For the prescription stage, the recommended file name is:

```text
prescription_experimental_msms.mgf
```

Each MGF record should contain a traceable spectrum identifier, for example:

```text
BEGIN IONS
TITLE=Unknown|ID=17216915.457|RT=15.812||PEAKID=17216|ISOTOPE=M+0
PEPMASS=433.3318
RTINMINUTES=15.812
253.1956 1000
271.2062 650
END IONS
```

For formal analysis, the prescription MGF file should be treated as a required input. Although the current code can attempt to parse the `MS/MS spectrum` column in the Height table when the MGF file is unavailable, this fallback is intended mainly for compatibility and troubleshooting and should not replace a complete, traceable MGF file in a reproducible MS/MS analysis.

---

# Part II. Python environment

## 4. Installing Python

Python 3.10 is recommended for the complete workflow.

### Conda method

```bash
conda create -n tcm-mftmn python=3.10 -y
conda activate tcm-mftmn
pip install -r requirements.txt
```

### Direct installation with `pip`

Create a virtual environment:

```bash
python -m venv .venv
```

On Windows:

```bash
.venv\Scripts\activate
```

On Linux or macOS:

```bash
source .venv/bin/activate
```

Install the dependencies:

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## 5. Dependency overview

| Package | Purpose |
|---|---|
| `numpy` | Numerical calculations and spectral arrays |
| `pandas` | CSV input, table processing, and filtering |
| `matplotlib` | MDF plots and workstation visualization |
| `scipy` | ConvexHull calculation |
| `shapely` | Point-in-polygon and boundary-distance calculations |
| `matchms` | Modified Cosine spectral similarity |
| `scikit-learn` | Dependency support and executable-packaging compatibility |
| `customtkinter` | Graphical workstation |
| `openpyxl` | Excel output |
| `pyinstaller` | Optional Windows executable generation |

The standalone MSP-generation and MSP-merging scripts rely mainly on the Python standard library, but running all modules in the same validated environment is recommended.

---

# Part III. Construction of the in-house single-herb MSP database

## 6. Module 1: MDF Filtering

### 6.1 Function

The MDF module first removes background-related features using the sample and blank response columns. It then constructs a two-dimensional convex hull from the theoretical mass-defect window and retains experimental features located inside the polygon or within the specified mDa distance from its boundary.

### 6.2 Input files

#### `MDF_Window.csv`

The theoretical MDF reference table must contain at least one column:

```text
m/z
```

This file should contain the exact masses of theoretical ions or known reference compounds representative of the target chemical class. At least three valid m/z values are required to construct the two-dimensional convex hull.

#### `Detected_Ions.csv`

The single-herb Alignment Height table exported from MS-DIAL.

### 6.3 Parameters to check before running

Check the following settings in `mdf_filter.py`:

```python
MDF_WINDOW_FILE = "MDF_Window.csv"
DETECTED_IONS_FILE = "Detected_Ions.csv"
MSDIAL_HEADER_ROW = 4
MZ_COLUMN = "Average Mz"
BLANK_COLUMNS = ["KB"]
SAMPLE_COLUMNS = ["xiebai"]
BLANK_FOLD_CHANGE = 5.0
MIN_SAMPLE_INTENSITY = 0.0
MDF_BOUNDARY_TOLERANCE = 25.0
```

The following settings must be adapted to the input data:

- `BLANK_COLUMNS`: the actual blank-column names;
- `SAMPLE_COLUMNS`: the actual single-herb sample-column names; and
- when necessary, the header-row index and m/z column name.

Multiple samples or blanks can be specified as follows:

```python
BLANK_COLUMNS = ["Blank1", "Blank2", "Blank3"]
SAMPLE_COLUMNS = ["HerbA_1", "HerbA_2", "HerbA_3"]
```

### 6.4 Running the module

```bash
python mdf_filter.py
```

### 6.5 Output files

```text
blank_filtered_Detected_Ions.csv
MDF_filtered_features.csv
```

- `blank_filtered_Detected_Ions.csv`: intermediate feature table after blank filtering;
- `MDF_filtered_features.csv`: final MDF-filtered feature table and the input for Module 2.

The script also displays the theoretical mass-defect distribution, the convex hull, the blank-filtering result, and the MDF result.

### 6.6 Result check

Review the terminal output for:

- the number of original features;
- the number of features remaining after blank filtering;
- the number of features remaining after MDF; and
- the overall retention rate.

When no features remain after MDF, check:

1. whether `MDF_Window.csv` represents the target chemical class;
2. whether the theoretical m/z values correspond to the correct ion form;
3. whether `MDF_BOUNDARY_TOLERANCE` is appropriate; and
4. whether the sample and blank columns were assigned correctly.

---

## 7. Module 2: DIF/NLF Filtering

### 7.1 Function

This module performs the following linked operations:

```text
MDF_filtered_features.csv
        ↓ Alignment ID
MSDIAL_raw_MS2_spectra.mgf
        ↓
MDF_filtered_MS2_spectra.mgf
        ↓ DIF OR NLF
DIF_NLF_filter_report.csv
        ↓
DIF_NLF_filtered_features.csv
targeted_network_input.mgf
```

### 7.2 Inputs

```text
MDF_filtered_features.csv
MSDIAL_raw_MS2_spectra.mgf
```

### 7.3 Diagnostic-ion and neutral-loss settings

Edit the diagnostic-ion list in `dif_nlf_filter.py`:

```python
DIAGNOSTIC_IONS = {
    "Formula_or_label": exact_mz,
}
```

Edit the neutral-loss list as follows:

```python
NEUTRAL_LOSSES = {
    "Loss_name": exact_mass,
}
```

The diagnostic ions and glycosidic neutral losses included in the current script are study-specific examples. Users analysing other chemical classes should establish appropriate diagnostic-ion and neutral-loss lists for their own targets.

### 7.4 Filtering parameters

The corresponding settings are defined in the script:

```python
DIAGNOSTIC_TOLERANCE = <user-defined>
NEUTRAL_LOSS_TOLERANCE = <user-defined>
ABUNDANCE_THRESHOLD_PCT = <user-defined>
```

The current logical relationship is:

```text
DIF hit OR NLF hit
```

A spectrum is therefore retained when it matches at least one diagnostic ion or at least one target neutral loss.

### 7.5 Running the module

```bash
python dif_nlf_filter.py
```

### 7.6 Outputs and downstream connection

```text
MDF_filtered_MS2_spectra.mgf
DIF_NLF_filtered_scans.csv
DIF_NLF_filter_report.csv
DIF_NLF_filtered_features.csv
targeted_network_input.mgf
```

The subsequent molecular-networking module requires:

```text
targeted_network_input.mgf
DIF_NLF_filtered_features.csv
```

`DIF_NLF_filter_report.csv` records the diagnostic-ion and neutral-loss matches for each spectrum and should be retained for traceability.

### 7.7 Spectrum-ID compatibility

MS-DIAL 4.x commonly records a spectrum identifier as:

```text
SCANS=17216
```

MS-DIAL 5.x commonly embeds it in the `TITLE` line:

```text
TITLE=...|ID=...|PEAKID=17216|...
```

When `MDF_filtered_features.csv` contains features but `MDF_filtered_MS2_spectra.mgf` contains no spectra, verify that the `Alignment ID` values in the CSV file correspond to the identifiers used in the MGF records.

---

## 8. Module 3: Targeted Molecular Networking

### 8.1 Inputs

```text
targeted_network_input.mgf
DIF_NLF_filtered_features.csv
```

The CSV file must contain:

```text
Alignment ID
Average Rt(min)
Average Mz
```

### 8.2 Molecular-networking parameters

Set the following parameters in `targeted_molecular_network.py` or in the graphical workstation:

```python
MODCOS_THRESHOLD = <user-defined>
MODCOS_TOLERANCE = <user-defined>
```

- `MODCOS_THRESHOLD`: minimum Modified Cosine similarity required to create a network edge;
- `MODCOS_TOLERANCE`: fragment-mass tolerance used for MS/MS peak matching.

The program calculates pairwise spectral similarities for successfully matched spectra and creates an edge when the user-defined criterion is satisfied.

### 8.3 Running the module

```bash
python targeted_molecular_network.py
```

### 8.4 Output files

```text
MFTMN_Pure_network_edges_*.csv
MFTMN_Pure_network_nodes.csv
MFTMN_Pure_network_summary.csv
MFTMN_Pure_ModCos_score_distribution.csv
```

- edge table: used to construct the network in Cytoscape;
- node table: contains all input features, the in-network indicator, and node degree;
- summary table: records the input and network statistics;
- score-distribution table: contains the Modified Cosine scores for all successfully matched spectrum pairs.

### 8.5 Cytoscape import

Import the edge table as a network and assign:

```text
Source = ID1
Target = ID2
```

Then import the node table and use:

```text
Alignment ID
```

as the key for matching node attributes.

Isolated nodes remain in the node table but are not represented by connected edges in the edge table.

---

## 9. Preparation of annotated network nodes

### 9.1 Manual intermediate step

`MFTMN_Pure_network_nodes.csv` is not the final annotation table used for MSP generation. The network nodes should be manually reviewed using available evidence, including:

- reference standards;
- accurate mass;
- retention time;
- characteristic MS/MS fragments;
- diagnostic ions;
- neutral losses;
- molecular-network neighbourhood; and
- the known chemical background of the single herb.

Save the reviewed table as:

```text
targeted_network_annotated_nodes.csv
```

### 9.2 Required columns

```text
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
```

Example header:

```csv
Alignment ID,RetentionTime,Precursor_type,PrecursorMZ,Formula,Name,Evidence_level,LogP,Structural_Type,candidate_herb_source_code,candidate_herb_source_latin
```

### 9.3 Identifier correspondence

For MS-DIAL 5.0 MGF files, the MSP-generation script preferentially uses:

```text
CSV Alignment ID = MGF TITLE PEAKID
```

Example:

```text
Alignment ID = 17216
TITLE ... PEAKID=17216
```

Do not confuse `PEAKID` with the general `ID` field in the `TITLE` line, which may contain a decimal or composite identifier.

---

## 10. Module 4A: Generation of a single-herb MSP library

### 10.1 Inputs

```text
targeted_network_input.mgf
targeted_network_annotated_nodes.csv
```

### 10.2 Running the module

```bash
python msp_library_builder.py
```

### 10.3 Outputs

```text
annotated_spectral_library.msp
msp_build_report.csv
```

Common status values in the report include:

```text
MATCHED
UNMATCHED_BY_ID
UNMATCHED_EMPTY_ALIGNMENT_ID
```

Only annotated nodes whose identifiers are successfully matched to MGF records are written to the MSP library.

### 10.4 MSP record content

Each MSP record may contain:

```text
Name
Formula
PrecursorMZ
Precursor_type
RetentionTime
Evidence_level
LogP
Structural_Type
candidate_herb_source_code
candidate_herb_source_latin
Num Peaks
fragment m/z and intensity
```

`Alignment ID` and `PEAKID` are used only for internal matching and are not written to the final MSP record by default.

### 10.5 Repeating the procedure for each herb

After processing each herb, rename its output file using the herb code, for example:

```text
TP_annotated_spectral_library.msp
AMB_annotated_spectral_library.msp
PRPCA_annotated_spectral_library.msp
```

This prevents files from different herbs from being overwritten under the generic name `annotated_spectral_library.msp`.

---

## 11. Module 4B: Merging multiple single-herb MSP libraries

### 11.1 Input mode 1: explicitly listing files

Set the input files in `msp_library_merger.py`:

```python
"INPUT_MSP_FILES": [
    "TP_annotated_spectral_library.msp",
    "AMB_annotated_spectral_library.msp",
    "PRPCA_annotated_spectral_library.msp",
],
```

### 11.2 Input mode 2: reading all MSP files in a directory

```python
"INPUT_MSP_FILES": [],
"INPUT_MSP_DIR": "single_herb_msp",
"INPUT_FILE_PATTERN": "*.msp",
```

### 11.3 Merging logic

Potential duplicate records are identified according to:

```text
normalized Name + canonical Formula + RT cluster
```

Set the retention-time clustering tolerance in the script:

```python
"RT_MERGE_TOL_MIN": <user-defined>
```

`Precursor_type` is not used as a duplicate-grouping criterion.

Within a duplicate group, fragment peaks are not combined by union or intersection. Instead, one measured MS/MS spectrum is selected as the representative record according to the following priority:

1. largest number of effective fragment peaks;
2. highest summed intensity of effective fragment peaks;
3. largest number of original fragment peaks;
4. highest summed intensity of original fragment peaks; and
5. retention time closest to the median retention time of the cluster.

The definition of an effective fragment is controlled by:

```python
"BEST_SPECTRUM_MIN_MZ": <user-defined>
"BEST_SPECTRUM_MIN_REL_INTENSITY_PERCENT": <user-defined>
```

### 11.4 Running the module

```bash
python msp_library_merger.py
```

### 11.5 Outputs

```text
merged_msp_output/
├── integrated_merged_spectral_library.msp
├── merge_report.csv
├── name_formula_conflicts.csv
└── merge_summary.txt
```

### 11.6 Reviewing conflicts

`name_formula_conflicts.csv` lists cases in which the same normalized compound name is associated with more than one molecular formula. Records with different molecular formulas are not merged automatically and should be reviewed for:

- synonyms;
- structural isomers;
- formula-entry errors;
- salt or solvate forms; and
- incorrect structural annotations.

---

# Part IV. Automated prescription annotation and single-herb source tracing

## 12. Inputs for prescription annotation

Prepare the following three input files:

```text
prescription_height_table.csv
prescription_experimental_msms.mgf
integrated_merged_spectral_library.msp
```

The default MSP-library file name in the prescription-annotation script is:

```text
integrated_single_herb_msp_library.msp
```

The default output from the MSP-merging script is:

```text
merged_msp_output/integrated_merged_spectral_library.msp
```

Use either of the following approaches.

### Recommended: update the path in the configuration

```python
"MSP_LIBRARY_FILE": "merged_msp_output/integrated_merged_spectral_library.msp",
```

### Alternative: rename the MSP file

```text
integrated_merged_spectral_library.msp
        ↓
integrated_single_herb_msp_library.msp
```

---

## 13. Configuring prescription composition and sample columns

### 13.1 Prescription–herb rules

Define the herb composition of each prescription in the configuration section:

```python
"FORMULA_HERB_SOURCE_RULES": {
    "GX":  ["TP", "AMB"],
    "GXB": ["TP", "AMB", "PRPCA"],
    "ZXG": ["AFI", "AMB", "CR", "MO", "TP"],
},
```

Each prescription name should match the corresponding sample-response column in the Height table.

### 13.2 Sample and blank columns

```python
"MANUAL_SAMPLE_COLUMNS": ["GX", "GXB", "ZXG"],
"MANUAL_BLANK_COLUMNS": ["Blank"],
```

These names must exactly match the response-column names located after `MS/MS spectrum` in the Height table.

For multiple blank replicates:

```python
"MANUAL_BLANK_COLUMNS": ["Blank1", "Blank2", "Blank3"],
```

The program calculates the mean blank response.

### 13.3 Herb-name mapping

`HERB_NAME_TO_CODE` converts Latin names or full herb names in the MSP library into standardized herb codes. When a new herb is added, update:

- the prescription-composition rules;
- the herb code; and
- the corresponding Latin-name mapping.

---

## 14. Annotation logic

The automated prescription-annotation procedure follows this sequence:

```text
MSP herb-source prefiltering
        ↓
RT candidate filtering
        ↓
Formula-based theoretical adduct m/z calculation
        ↓
ppm mass-error filtering
        ↓
direct cosine and modified cosine calculation
        ↓
sample response above blank
        ↓
intersection between prescription composition and candidate herb sources
        ↓
final_prescription
```

### 14.1 Matching parameters

Set the following parameters in `prescription_mgf_msp_direct_annotation.py` or in the graphical workstation:

```python
"RT_TOL_MIN": <user-defined>
"MZ_TOL_PPM": <user-defined>
"FRAGMENT_TOL_DA": <user-defined>
"MODIFIED_COSINE_THRESHOLD": <user-defined>
```

- `RT_TOL_MIN`: retention-time tolerance between a prescription feature and an MSP record;
- `MZ_TOL_PPM`: allowable mass error between the experimental precursor ion and the theoretical adduct ion;
- `FRAGMENT_TOL_DA`: fragment-mass tolerance for MS/MS peak matching;
- `MODIFIED_COSINE_THRESHOLD`: MS/MS similarity threshold.

### 14.2 Ionization mode

Set:

```python
"ION_MODE": "positive"
```

or:

```python
"ION_MODE": "negative"
```

The theoretical adduct list should be adapted to the mobile-phase additives, ion source, and target chemical classes. Including an excessive number of adduct forms can increase the number of candidates and potential false-positive matches.

### 14.3 Final output level

Default mode:

```python
"FINAL_OUTPUT_LEVEL": "ms1_all"
```

This mode exports all candidates that satisfy the retention-time and theoretical m/z/ppm criteria, with the MS/MS score retained as supporting evidence.

Stringent mode:

```python
"FINAL_OUTPUT_LEVEL": "msms_pass"
```

This mode exports only candidates whose Modified Cosine score reaches the user-defined threshold.

Whether `final_prescription` must be nonempty is controlled by:

```python
"FILTER_FINAL_BY_PRESCRIPTION_POSITIVE": False
```

---

## 15. Running the module and interpreting the outputs

### 15.1 Running the module

```bash
python prescription_mgf_msp_direct_annotation.py
```

### 15.2 Output files

```text
annotation_output/
├── prescription_annotation_results.csv
├── prescription_annotation_results.xlsx
├── all_candidate_matches.csv
└── annotation_run_report.txt
```

### 15.3 Main columns in the final result

```text
Alignment ID
RetentionTime
matched_theoretical_adduct
theoretical_mz
PrecursorMZ
Formula
mz_error_ppm
Name
Evidence_level
LogP
Structural_Type
candidate_herb_source_code
candidate_herb_source_latin
modified_cosine
direct_cosine
experimental_msms_source
matched_fragments
GX_matched_herbs
GXB_matched_herbs
ZXG_matched_herbs
final_prescription
```

One `Alignment ID` may correspond to multiple candidate compounds or theoretical adduct ions. Therefore, the number of output rows can be larger than the number of unique experimental features.

### 15.4 Purpose of each output file

- `prescription_annotation_results.csv`: concise final result table;
- `prescription_annotation_results.xlsx`: Excel version for manual review;
- `all_candidate_matches.csv`: complete candidate and diagnostic table;
- `annotation_run_report.txt`: record of inputs, parameters, filtering counts, and runtime.

---

# Part V. Graphical workstation

## 16. Starting the workstation

```bash
python tcm_mftmn_automated_workstation.py
```

### Workstation modules

```text
1 MDF Filtering
2 MDF-guided DIF/NLF
3 Targeted Molecular Networking
4 MSP Library Builder
5 Prescription Annotation
```

The workstation allows users to select input files and output directories through the graphical interface and transfers key outputs between sequential modules.

## 17. Relationship between the standalone scripts and the GUI

The standalone scripts and the graphical workstation implement the same overall analytical workflow, although their parameter-entry methods and output-directory organization may differ.

For a given project, it is recommended to use one primary execution mode:

- use the standalone scripts when a complete command-line and configuration record is required;
- use the graphical workstation when visual parameter entry and integrated operation are preferred.

When both approaches are used in the same project, verify that the following remain consistent:

- file names;
- correspondence between `Alignment ID` and MGF spectrum identifiers;
- analytical thresholds;
- ionization mode; and
- herb codes and prescription-composition rules.

## 18. Building a Windows executable

Install PyInstaller:

```bash
pip install pyinstaller
```

Recommended directory-based build:

```bash
python tcm_mftmn_automated_workstation.py --build-exe
```

Single-file build:

```bash
python tcm_mftmn_automated_workstation.py --build-exe --onefile
```

The executable is generated in:

```text
dist/
```

For scientific software with multiple compiled dependencies, the directory-based build is generally easier to validate and troubleshoot.
