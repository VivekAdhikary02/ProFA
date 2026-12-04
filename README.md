# ProFA

**ProFA** is a Streamlit web server for integrated geometric and physicochemical analysis of protein structures from legacy-format PDB files.

- Live server: https://profastructureanalyzer.streamlit.app/
- Source code: https://github.com/VivekAdhikary02/ProFA
- Licence: MIT (see `LICENSE`)

## Analysis features

- **Validation and parsing**: record-level checks of ATOM and HETATM lines; structure ID, method and resolution from the header; chain table. Only the first model of a multi-model file is analysed.
- **Geometric analysis**: unweighted radius of gyration about the geometric centroid and convex-hull surface area, both over all atoms (protein, hetero groups and water). The convex-hull area is not a solvent-accessible surface area.
- **Cα bond angles**: virtual Cα–Cα–Cα angle (θ = 180° − angle between successive Cα–Cα vectors) at every interior residue of each protein chain, with summary statistics and the ten smallest angles.
- **Cα pairwise distances**: intra-chain Euclidean distance matrices, pooled and per-chain statistics.
- **Sequences**: one-letter sequences of the observed residues of each protein chain; FASTA and per-chain PDB export.
- **Physicochemical properties**: amino acid composition; percentages of nonpolar aliphatic (G, A, P, V, L, I, M), aromatic (F, Y, W), polar uncharged (S, T, C, N, Q), positively charged (K, R, H) and negatively charged (D, E) residues, the R-group classes of Lehninger Principles of Biochemistry (8th edition); molecular weight (sum of per-chain masses); isoelectric point with the Bjellqvist pKa scale used by ExPASy ProtParam (termini of every chain included).
- **HETATM analysis**: all HETATM records, summary by molecule type, optional exclusion of water, whole-structure and chain-wise PDB/CSV export.

## Installation

Requirements: Python 3.11, 3.12 or 3.13. Exact dependency versions are recorded in `uv.lock`.

From a local copy of the source code:

```bash
cd ProFA
uv sync            # or: pip install -e .
```

## Usage

```bash
streamlit run app.py
```

The application opens at `http://localhost:8501`.

1. Upload a `.pdb` file; it is validated and parsed automatically.
2. Choose whether water (HOH) is included in the HETATM analysis.
3. Click **Run Complete Analysis**.
4. Inspect the results and download tables, matrices, sequences and PDB extracts.

A step-by-step tutorial opens in a new tab from the **How to use ProFA** button at the top right, next to the **Dark mode** switch.

## Deploying on Streamlit Community Cloud

Select Python 3.12 in the deployment's **Advanced settings**. The locked `pyarrow` dependency does not provide a wheel for Python 3.14.

## Project structure

```
ProFA/
├── app.py                     # Streamlit application (interface and exports)
├── pyproject.toml             # Project metadata and dependencies
├── uv.lock                    # Locked dependency versions
├── README.md
├── pages/
│   └── Tutorial.py            # Tutorial page (opened from the main page)
└── src/
    ├── pdb_analyzer.py        # PDB parsing, first-model selection, shared Cα selection
    ├── structural_analysis.py # Radius of gyration and convex-hull surface area
    ├── angle_analysis.py      # Cα–Cα–Cα virtual bond angles
    ├── distance_analysis.py   # Intra-chain Cα distance matrices and statistics
    ├── sequence_analysis.py   # Composition, residue classes, molecular weight, pI
    ├── theme.py               # Shared light/dark styles and top-bar controls
    └── utils.py               # Validation and logging utilities
```

## Licence

ProFA is released under the MIT License. See the `LICENSE` file for the full text.

## Contact

For questions about ProFA, please contact the corresponding author, Arnold Emerson Isaac (iarnoldemerson@vit.ac.in).
