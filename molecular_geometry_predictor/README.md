# Molecular Geometry Predictor (VSEPR Theory)

**Project Title:** Development of an Interactive Molecular Geometry Predictor Using VSEPR Theory  
**Project Type:** Computational Chemistry + Python + Interactive Scientific Visualization  
**Academic Focus:** Educational Computational Chemistry Platform (BTech CSE — AI & ML)

---

## 1. Project Introduction

Molecular geometry governs key physical, chemical, and biological properties of matter—including polarity, dipole moments, boiling points, reactivity, and receptor binding. This project implements a complete, modular, interactive computational chemistry web platform in Python that predicts molecular geometries using **Valence Shell Electron Pair Repulsion (VSEPR)** theory and visualizes three-dimensional molecular structures using **RDKit** and **py3Dmol (3Dmol.js)**.

Unlike naive heuristic tools that guess shapes from arbitrary formula strings or rely solely on force-field optimization as a substitute for electronic structure rules, this application separates a **curated, validated VSEPR dataset** and **deterministic AXE prediction engine** from **3D conformer visualization**.

---

## 2. Project Objectives

- Predict electron-pair geometry and molecular geometry accurately using **AXE notation** (`AXmEn`).
- Clearly distinguish **electron-domain geometry** from **molecular geometry** when lone pairs are present.
- Report central atom identity, bonded atom count, bonding electron domains, lone pairs, approximate bond angles, and chemical explanations.
- Generate and render interactive 3D molecular structures (rotation, zoom, atom labels, CPK colors, multiple rendering styles) with RDKit and py3Dmol.
- Safely reject ambiguous or unsupported formulas with clear scientific explanations instead of fabricating predictions.
- Provide molecule search, side-by-side comparison, Plotly analytics, and CSV/TXT report downloads.

---

## 3. Features

- **6-Page Interactive Scientific Dashboard** (dark navy/blue theme):
  1. **Home Dashboard**: Project overview, molecular geometry & VSEPR foundations, SVG geometry gallery, searchable summary, and Plotly dataset chart.
  2. **Molecular Geometry Predictor**: Text input, dropdown selector, 12 quick-sample buttons, searchable curated database, 10-point structured prediction output, electron-domain donut chart, inline 3D preview, and CSV/TXT download.
  3. **3D Molecular Visualizer**: RDKit 3D conformers rendered via py3Dmol with Ball & Stick, Stick Only, and Space-Filling (VDW) modes, atom labels, auto-spin, CPK legend, and Cartesian coordinates table.
  4. **VSEPR Theory**: Structured guide covering repulsion hierarchy (`LP-LP > LP-BP > BP-BP`), bonding vs. lone pairs, AXE notation, and full reference table (`AX2` through `AX4E2`).
  5. **Molecule Comparison**: Side-by-side comparison cards, property table, grouped Plotly electron-domain chart, and dual 3D viewers.
  6. **About Project**: Abstract, problem statement, objectives, methodology, tech stack, applications, limitations, and future scope.

---

## 4. Technologies Used

| Technology | Role |
|---|---|
| **Python 3.10+** | Core programming language & modular backend |
| **Streamlit** | Interactive multipage scientific web interface |
| **RDKit** | SMILES parsing, molecular graphs, and 3D conformer generation |
| **py3Dmol / 3Dmol.js** | Interactive WebGL 3D molecular visualization |
| **Plotly** | Interactive charts for electron domains, angles, and comparisons |
| **Pandas** | Structured tabular data handling and CSV export |
| **Pytest** | Automated unit & validation testing |

---

## 5. Supported Example Molecules

| Formula | Name | Central Atom | VSEPR (AXE) | Electron Geometry | Molecular Geometry | Approximate Bond Angles |
|---|---|---|---|---|---|---|
| `CO2` | Carbon Dioxide | C | `AX2` | Linear | Linear | 180° |
| `BF3` | Boron Trifluoride | B | `AX3` | Trigonal Planar | Trigonal Planar | 120° |
| `CH4` | Methane | C | `AX4` | Tetrahedral | Tetrahedral | 109.5° |
| `NH3` | Ammonia | N | `AX3E` | Tetrahedral | Trigonal Pyramidal | ~107° |
| `H2O` | Water | O | `AX2E2` | Tetrahedral | Bent | ~104.5° |
| `PCl5` | Phosphorus Pentachloride | P | `AX5` | Trigonal Bipyramidal | Trigonal Bipyramidal | 90°, 120°, 180° |
| `SF6` | Sulfur Hexafluoride | S | `AX6` | Octahedral | Octahedral | 90°, 180° |
| `SF4` | Sulfur Tetrafluoride | S | `AX4E` | Trigonal Bipyramidal | Seesaw | ~90°, ~120°, ~180° |
| `ClF3` | Chlorine Trifluoride | Cl | `AX3E2` | Trigonal Bipyramidal | T-shaped | ~90°, ~180° |
| `XeF2` | Xenon Difluoride | Xe | `AX2E3` | Trigonal Bipyramidal | Linear | 180° |
| `XeF4` | Xenon Tetrafluoride | Xe | `AX4E2` | Octahedral | Square Planar | 90°, 180° |
| `SO2` | Sulfur Dioxide | S | `AX2E` | Trigonal Planar | Bent | ~119° |

---

## 6. Project Architecture

```text
molecular_geometry_predictor/
│
├── app.py                   # Streamlit multipage UI & session routing
├── database.py              # Curated, validated VSEPR molecular dataset
├── prediction_engine.py     # Decoupled VSEPR prediction & explanation logic
├── visualization.py         # RDKit 3D conformer generation & py3Dmol rendering
├── utils.py                 # Pandas tables, CSV/TXT export, CSS loader, Plotly charts
├── requirements.txt         # Python package dependencies
├── README.md                # Project documentation
│
├── assets/
│   └── style.css            # Dark navy & blue scientific dashboard stylesheet
│
└── tests/
    └── test_predictions.py  # Pytest suite for predictions, edge cases & 3D conformers
```

---

## 7. Installation & Running the Application

### Step 1: Navigate to the project directory
```bash
cd molecular_geometry_predictor
```

### Step 2: Create and activate a virtual environment
**Windows (PowerShell):**
```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**macOS / Linux:**
```bash
python3 -m venv .venv
source .venv/bin/activate
```

### Step 3: Install dependencies
```bash
pip install -r requirements.txt
```

### Step 4: Run automated unit tests
```bash
pytest -v
```

### Step 5: Launch the Streamlit application
```bash
streamlit run app.py
```

Then open the URL printed in your terminal (typically `http://localhost:8501`) in your browser.

---

## 8. Limitations

- **Curated Scope:** Predictions are intentionally restricted to validated single-central-atom molecules in `database.py`, because a molecular formula alone does not uniquely determine atomic connectivity or isomeric identity.
- **VSEPR Model Scope:** VSEPR theory is a qualitative/semi-quantitative valence-domain model and does not capture transition-metal crystal-field effects, Jahn–Teller distortions, or crystal-packing perturbations.
- **3D Conformer Approximations:** RDKit force-field (`UFF`) and VSEPR-templated 3D conformers provide educational visual models and should not be interpreted as exact quantum-mechanical or experimental gas-phase geometries.

---

## 9. Future Improvements

- Support arbitrary **SMILES** and **InChI** inputs for multi-center organic and inorganic molecules with local VSEPR classification per atom.
- Integrate point-group symmetry detection ($C_{2v}$, $D_{3h}$, $T_d$, $O_h$, $D_{4h}$).
- Connect semi-empirical or quantum chemistry backends (e.g., xTB, PySCF) for dipole moment and vibrational analysis.
- Add machine-learning regression models trained on experimental gas-phase bond angles to predict lone-pair compression magnitudes.
