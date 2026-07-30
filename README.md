# TCM-MFTMN

**Traditional Chinese Medicine–Multidimensional Filtering and Targeted Molecular Networking**

TCM-MFTMN is a reproducible LC–MS/MS data-analysis workflow for the systematic characterization of single herbs and traditional Chinese medicine (TCM) prescriptions. The workflow integrates:

1. mass defect filtering (MDF);
2. diagnostic ion filtering (DIF) and neutral loss filtering (NLF);
3. targeted molecular networking;
4. generation of annotated single-herb MSP spectral libraries;
5. merging and deduplication of multiple single-herb MSP libraries; and
6. automated prescription annotation with single-herb source tracing.

This repository provides seven executable Python programs, an integrated graphical workstation, an in-house single-herb MSP database, a dependency file, and a detailed user manual.

---

## 1. Workflow overview

```mermaid
flowchart TD
    A[MS-DIAL single-herb Height table<br/>Detected_Ions.csv] --> B[MDF]
    A2[MS-DIAL single-herb MS/MS spectra<br/>MSDIAL_raw_MS2_spectra.mgf] --> C[DIF/NLF]
    B --> C
    C --> D[Targeted molecular networking]
    D --> E[Manual or reference-standard verification<br/>targeted_network_annotated_nodes.csv]
    C --> F[targeted_network_input.mgf]
    E --> G[Annotated MSP library generation]
    F --> G
    G --> H[Single-herb MSP libraries]
    H --> I[MSP library merging and deduplication]
    I --> J[Integrated in-house single-herb MSP database]

    K[MS-DIAL prescription Height table<br/>prescription_height_table.csv] --> L[Automated prescription annotation]
    K2[MS-DIAL prescription MS/MS spectra<br/>prescription_experimental_msms.mgf] --> L
    J --> L
    L --> M[Compound annotation and single-herb source tracing]
```

Each single herb is processed independently through MDF, DIF/NLF, targeted molecular networking, node annotation, and MSP generation. The resulting MSP libraries are subsequently merged into an integrated in-house single-herb MSP database. Prescription annotation is then performed using the prescription Height table, the corresponding experimental MGF file, and the integrated MSP database.

---

## 2. Repository contents

```text
TCM-MFTMN/
├── 1.mdf_filter.py
├── 2.dif_nlf_filter.py
├── 3.targeted_molecular_network.py
├── 4.msp_library_builder.py
├── 5.msp_library_merger.py
├── 6.prescription_annotation_and_source_tracing.py
├── 7.tcm_mftmn_workstation.py
├── all_integrated_merged_spectral_library.msp
├── README.md
├── requirements.txt
└── USER_MANUAL.md
```

### File descriptions

| File | Description |
|---|---|
| `1.mdf_filter.py` | Performs blank filtering and MDF of MS-DIAL features |
| `2.dif_nlf_filter.py` | Performs DIF/NLF and generates the filtered feature table and MGF file |
| `3.targeted_molecular_network.py` | Constructs the targeted molecular network using Modified Cosine similarity |
| `4.msp_library_builder.py` | Generates an annotated MSP library for an individual herb |
| `5.msp_library_merger.py` | Merges and deduplicates multiple single-herb MSP libraries |
| `6.prescription_annotation_and_source_tracing.py` | Performs automated prescription annotation and single-herb source tracing |
| `7.tcm_mftmn_workstation.py` | Provides the integrated graphical workstation |
| `all_integrated_merged_spectral_library.msp` | Integrated in-house single-herb MSP database used for prescription annotation |
| `requirements.txt` | Lists the required Python packages and validated package versions |
| `USER_MANUAL.md` | Provides detailed operating instructions |

Large vendor-format LC–MS/MS raw files are not stored in this code repository. They should be deposited in an appropriate research-data repository and linked through the Data Availability statement of the associated publication.

---

## 3. System requirements and installation

### 3.1 Recommended environment

- Operating system: Windows 10 or Windows 11;
- Python: **3.10**;
- execution environment: PyCharm or command line;
- environment management: Conda;
- graphical interface: Tkinter and CustomTkinter.

PyCharm is used to open, run, and debug the programs, whereas Conda is used to create and manage an isolated Python environment.

### 3.2 Recommended package versions

The package versions listed below correspond to the validated environment provided in `requirements.txt`.

| Software or package | Version | Main purpose |
|---|---:|---|
| Python | 3.10 | Runtime environment |
| NumPy | 1.26.4 | Numerical calculation and spectral arrays |
| pandas | 2.1.4 | Tabular-data input, processing, and export |
| Matplotlib | 3.8.2 | MDF visualization and GUI figure embedding |
| SciPy | 1.11.4 | Convex-hull calculation |
| Shapely | 2.0.3 | Point-in-polygon and boundary-distance calculation |
| matchms | 0.24.4 | Modified Cosine spectral similarity |
| scikit-learn | 1.3.2 | Dependency support and workstation compatibility |
| CustomTkinter | 5.2.2 | Graphical user interface |
| openpyxl | 3.1.2 | Excel output |

`tkinter` is part of the standard Python GUI toolkit and normally does not require installation through `pip` on Windows.

### 3.3 Creating the environment

Run the following commands in Anaconda Prompt or a terminal:

```bash
conda create -n tcm-mftmn python=3.10 -y
conda activate tcm-mftmn
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

When running the programs in PyCharm, select the Python interpreter from the newly created Conda environment, for example:

```text
.../anaconda3/envs/tcm-mftmn/python.exe
```

or:

```text
.../miniconda3/envs/tcm-mftmn/python.exe
```

---

## 4. Quick start

All programs are stored in the repository root directory. Open a terminal in the repository directory before running the following commands.

### 4.1 Graphical workstation

```bash
python 7.tcm_mftmn_workstation.py
```

The workstation contains the following modules:

1. MDF Filtering;
2. MDF-guided DIF/NLF;
3. Targeted Molecular Networking;
4. MSP Library Builder and Merger; and
5. Prescription Annotation.

### 4.2 Standalone programs

Run the programs sequentially according to the analytical task:

```bash
python 1.mdf_filter.py
python 2.dif_nlf_filter.py
python 3.targeted_molecular_network.py
python 4.msp_library_builder.py
python 5.msp_library_merger.py
python 6.prescription_annotation_and_source_tracing.py
```

Before running a standalone program, verify the input file names, sample columns, blank columns, ionization mode, herb-source rules, and matching parameters in its configuration section.

---

## 5. Module inputs and outputs

| Module | Main inputs | Main outputs | Downstream use |
|---|---|---|---|
| MDF | `MDF_Window.csv`; `Detected_Ions.csv` | `blank_filtered_Detected_Ions.csv`; `MDF_filtered_features.csv` | DIF/NLF |
| DIF/NLF | `MDF_filtered_features.csv`; `MSDIAL_raw_MS2_spectra.mgf` | `MDF_filtered_MS2_spectra.mgf`; `DIF_NLF_filtered_scans.csv`; `DIF_NLF_filter_report.csv`; `DIF_NLF_filtered_features.csv`; `targeted_network_input.mgf` | Molecular networking and MSP generation |
| Targeted molecular networking | `targeted_network_input.mgf`; `DIF_NLF_filtered_features.csv` | Network edge table, node table, similarity-score distribution, and network summary | Cytoscape visualization and node annotation |
| MSP-library generation | `targeted_network_input.mgf`; `targeted_network_annotated_nodes.csv` | `annotated_spectral_library.msp`; `msp_build_report.csv` | Single-herb MSP library |
| MSP-library merging | Multiple single-herb `.msp` files | Integrated MSP library, merge report, conflict report, and summary | Prescription annotation |
| Prescription annotation | `prescription_height_table.csv`; `prescription_experimental_msms.mgf`; integrated in-house single-herb MSP database | `prescription_annotation_results.csv/.xlsx`; `all_candidate_matches.csv`; `annotation_run_report.txt` | Automated annotation and single-herb source tracing |

For formal analysis, `prescription_experimental_msms.mgf` should be treated as a required input to ensure complete and traceable MS/MS similarity calculations. The `MS/MS spectrum` column in the Height table is retained only as a compatibility fallback.

---

## 6. Integrated in-house single-herb MSP database

The repository includes:

```text
all_integrated_merged_spectral_library.msp
```

This file contains the integrated in-house single-herb MSP database used for automated prescription annotation.

Before running `6.prescription_annotation_and_source_tracing.py`, confirm that the MSP-library path in the configuration section points to this file:

```python
"MSP_LIBRARY_FILE": "all_integrated_merged_spectral_library.msp"
```

Users may also generate a new integrated MSP database with `5.msp_library_merger.py` and replace the file path in the prescription-annotation configuration accordingly.

---

## 7. User manual

Detailed instructions for MS-DIAL preprocessing, parameter configuration, input/output file transfer, required fields, MSP-library construction, automated annotation, and graphical-workstation operation are provided in:

[USER_MANUAL.md](USER_MANUAL.md)
