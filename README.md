# Protein Structure Analyzer

Protein Structure Analyzer is a Streamlit application for uploading PDB files and performing structural, geometric, sequence, distance, physicochemical, and export analyses.

The application processes PDB data locally, presenting chain-level results, interactive visualizations, and downloadable reports through a single web interface.

## Repository Overview

- Streamlit entry point: `app.py`
- PDB parsing and coordinate extraction: `src/pdb_analyzer.py`
- Structural and geometric calculations: `src/structural_analysis.py`
- Sequence and physicochemical analysis: `src/sequence_analysis.py`
- Bond-angle analysis: `src/angle_analysis.py`
- Chain-wise alpha-carbon pairwise distances: `src/distance_analysis.py`
- CSV, Excel, PDB, FASTA, and report exports: `src/export_utils.py`
- Charts and structure visualizations: `src/visualization.py`
- Validation and logging utilities: `src/utils.py`

## Analysis Features
- **Structure Information**: Basic PDB metadata, chain details, resolution, and experimental methods
- **Geometric Analysis**: Radius of gyration, surface area, and molecular volume calculations
- **Bond Angle Analysis**: Comprehensive bond angle calculations with statistical analysis
- **Sequence Analysis**: Protein sequence extraction and analysis for all chains
- **Chain Distance Analysis**: Alpha-carbon pairwise distance matrices and statistics calculated separately for each protein chain
- **Physicochemical Properties**: Amino acid composition and molecular properties
- **HETATOM Analysis**: Detection and analysis of non-standard atoms and molecules
- **File Upload**: Drag-and-drop PDB file upload with validation
- **Real-time Analysis**: Full-screen loading with progress indicators
- **Data Visualization**: Interactive charts and tables using Plotly
- **Export Options**: Multiple format exports (CSV, Excel, PDB, FASTA)
- **Chain-wise Analysis**: Individual chain analysis and downloads

## Installation

### Requirements
- Python 3.11, 3.12, or 3.13
- Dependencies listed in `pyproject.toml`

### Setup
1. Clone the repository:
```bash
git clone <repository-url>
cd ProteinStructureAnalyzer
```

2. Install dependencies using uv (recommended):
```bash
uv sync
```

Or using pip:
```bash
pip install -e .
```

The application provides chain-wise distance matrices only. Whole-sequence distance matrix calculation and export are not included.

## Deploying on Streamlit Community Cloud

Select Python 3.12 in the deployment's **Advanced settings**. The locked `pyarrow` dependency does not provide a wheel for Python 3.14, and Community Cloud cannot build it from source without CMake. If the app was already deployed with Python 3.14, redeploy it with Python 3.12 selected.

## Usage

### Running the Application
```bash
streamlit run app.py
```

The application will open in your default web browser at `http://localhost:8501`.

### Basic Workflow
1. **Upload PDB File**: Use the file uploader to select a valid PDB format file
2. **File Validation**: The system automatically validates the PDB structure
3. **Configure Analysis**: Choose analysis options (e.g., include/exclude HOH atoms)
4. **Run Analysis**: Click "Run Complete Analysis" to perform comprehensive analysis
5. **View Results**: Explore analysis results in organized sections
6. **Export Data**: Download results in various formats (CSV, Excel, PDB, FASTA)

### Supported File Formats
- **Input**: PDB format files (.pdb)
- **Export**: CSV, Excel, PDB, FASTA formats

## Project Structure

```
ProteinStructureAnalyzer/
├── app.py                 # Main Streamlit application
├── pyproject.toml        # Project dependencies and metadata
├── uv.lock              # Lock file for dependencies
├── .gitignore           # Git ignore rules
├── README.md            # This file
└── src/                 # Source code modules
    ├── pdb_analyzer.py      # PDB file parsing and structure analysis
    ├── structural_analysis.py # Geometric and structural calculations
    ├── sequence_analysis.py   # Protein sequence analysis
    ├── angle_analysis.py      # Bond angle calculations
    ├── distance_analysis.py   # Chain-wise distance matrix calculations
    ├── export_utils.py        # Data export utilities
    ├── visualization.py       # Plotting and visualization functions
    └── utils.py              # Utility functions and logging
```

## Analysis Modules

### PDBAnalyzer (`src/pdb_analyzer.py`)
- PDB file parsing and validation
- Structure metadata extraction
- Chain and residue information processing

### StructuralAnalyzer (`src/structural_analysis.py`)
- Geometric property calculations
- Radius of gyration computation
- Surface area and volume estimation

### SequenceAnalyzer (`src/sequence_analysis.py`)
- Protein sequence extraction
- Amino acid composition analysis
- Physicochemical property calculations

### AngleAnalyzer (`src/angle_analysis.py`)
- Bond angle calculations
- Statistical analysis of angles
- Identification of unusual geometric features

### DistanceAnalyzer (`src/distance_analysis.py`)
- Alpha-carbon distance matrix generation for individual chains
- Pairwise distance calculations
- Chain-wise distance statistics

## Data Export

The application supports multiple export formats:

- **CSV**: Tabular data export for spreadsheet analysis
- **Excel**: Multi-sheet workbooks for complex datasets
- **PDB**: Structure files for individual chains or HETATOM records
- **FASTA**: Protein sequences for bioinformatics analysis

## Contributing

1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Add tests if applicable
5. Submit a pull request

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Contact

For questions, issues, or contributions, please open an issue on the project repository.
