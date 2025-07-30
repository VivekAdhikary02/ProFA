# PDB Structure Analysis Server

## Project Overview
A streamlined Streamlit-based web application for analyzing Protein Data Bank (PDB) files. The server provides focused analytical capabilities with a simplified interface.

## Recent Changes
**Date: 2025-07-30**
- **Matrix Visualization Simplification**: Removed heatmap visualization, implemented simple scrollable table display for chain-wise matrices
- **Complete Sequence Matrix Download Only**: Removed display of whole sequence matrix to prevent errors, kept download functionality
- **Amino Acid Labeling**: Chain-wise matrices show "residue#-amino acid" format (15-ALA, 23-GLY)
- **Whole Sequence Labels**: Complete matrix uses "chain-amino acid" format (A-ALA, B-GLY) for downloads
- **No Display Limits**: Chain-wise matrices show full scrollable content without size restrictions
- **Error Prevention**: Complete sequence matrix display removed due to DataFrame creation issues, download options maintained
- **HOH Atom Filtering**: Added user option to include/exclude HOH (water) atoms from HETATOM analysis
- **Chain-wise HETATOM Export**: Added individual chain HETATOM downloads in PDB format
- **UI/UX Improvements**: Removed custom theme to support system default (light/dark mode), implemented centered full-screen loading animation with protein-like spinner

**Date: 2025-07-25**
- **Alpha Carbon Pairwise Distance Analysis**: New comprehensive distance calculator measuring ALL pairwise Cα-Cα distances within each chain
- **Distance Statistics**: Overall and chain-specific statistical analysis including mean, median, range, and quartiles
- **Simplified Analysis Display**: Removed overly detailed expandable sections in favor of streamlined presentation
- **Enhanced HETATOM Analysis**: Now displays ALL HETATOM records instead of limiting to 50, with comprehensive parsing including coordinates, occupancy, and element information
- **PDB Format Export**: Added PDB export functionality for both individual chains and HETATOM records
- **Enhanced HETATOM Display**: Added summary statistics, molecular grouping, and expandable table view for all HETATOM records
- **Dual Export Options**: Chain sequences and HETATOMs can now be exported in both FASTA/CSV and PDB formats
- **Improved Data Storage**: Original PDB content stored in session state to enable accurate PDB format exports

**Date: 2025-07-22**
- **Major Architecture Simplification**: Removed complex navigation system and sidebar functionality
- **Streamlined Interface**: Centered file upload on landing page, single submit button for all analyses
- **Feature Reduction**: Removed Secondary Structure Analysis, Ramachandran Plot Analysis, Dihedral Angle Analysis, 3D Visualization, and Methodology sections per user requirements
- **Enhanced Bond Angle Analysis**: Added display of all calculated angles with expandable view and download functionality
- **HETATOM Detection**: Added function to detect and analyze HETATOM records in PDB files
- **Chain-wise Sequence Export**: Added individual chain sequence downloads and combined FASTA export

## Current Features (Kept)
1. **File Upload & Validation**: Centered PDB file upload with validation
2. **Basic Structure Information**: Chain count, residue count, atom count, experimental details
3. **Geometric Analysis**: Radius of gyration, surface area, molecular volume
4. **Bond Angle Analysis** (User's Original Method): 
   - Consecutive CA atom bond angles
   - All calculated angles display
   - Table of 10 smallest angles
   - Statistical summaries
5. **Sequence Extraction**: Chain-wise sequence extraction with dual export options
   - FASTA format download (individual chains and combined)
   - PDB format download (individual chains with original structure data)
6. **Alpha Carbon Pairwise Distance Analysis**: 
   - All pairwise Cα-Cα distance calculations within each chain (1-2, 1-3, 1-4... 2-3, 2-4... etc.)
   - Interactive matrix heatmaps with single-color gradients (blue shades)
   - Chain-wise matrices showing X-axis: residue positions, Y-axis: residue positions, distances in cells
   - Whole sequence matrix combining all chains with chain.residue labeling
   - Excel export with conditional color formatting matching web visualization
   - Large matrix smart display (subset shown, full data downloadable)
7. **Physicochemical Properties**: Amino acid composition and properties analysis
8. **Enhanced HETATOM Analysis**: 
   - Display of ALL HETATOM records (no 50-record limit)
   - Comprehensive parsing with coordinates, occupancy, element data
   - Summary statistics and molecular grouping
   - Dual export options: CSV and PDB formats

## Removed Features
- Secondary Structure Analysis (DSSP-based)
- Ramachandran Plot Analysis
- Dihedral Angle Analysis (Phi/Psi)
- 3D Structure Visualization
- Navigation sidebar
- Methodology documentation
- Complex interactive controls

## User Preferences
- **Interface Style**: Simple, streamlined interface without complex navigation
- **Analysis Workflow**: Single submit button to run all analyses
- **File Upload**: Centered on main page, not in sidebar
- **Bond Angle Method**: Keep user's original CA atom bond angle calculator
- **Data Display**: Show all calculated angles with expandable sections
- **Export Options**: Chain-wise sequence downloads in FASTA format

## Technical Architecture
- **Frontend**: Streamlit with academic styling (blue theme #1f4e79, serif fonts)
- **Backend Modules**:
  - `src/pdb_analyzer.py`: PDB file parsing and validation
  - `src/structural_analysis.py`: Geometric analysis (no secondary structure)
  - `src/angle_analysis.py`: Bond angle calculations (user's method)
  - `src/sequence_analysis.py`: Sequence extraction and physicochemical analysis
  - `src/export_utils.py`: Data export functionality
  - `src/utils.py`: Utility functions and logging

## Workflow
1. User uploads PDB file (centered interface)
2. System validates and displays basic structure info
3. User clicks "Run Complete Analysis" button
4. All enabled analyses run automatically:
   - Basic structure information
   - Geometric analysis
   - Bond angle analysis (all angles + smallest 10)
   - Sequence extraction
   - Alpha carbon pairwise distance analysis (all combinations within each chain)
   - Physicochemical properties
   - HETATOM detection (if present)
5. Results displayed in streamlined format with download options
6. Reset button to analyze new structure

## Dependencies
- streamlit
- biopython
- matplotlib
- numpy
- pandas
- plotly
- reportlab
- scipy
- openpyxl

## Development Notes
- Academic styling maintained with professional appearance
- Removed complex UI elements per user request
- All analysis triggered by single button click
- HETATOM detection added for non-standard atoms
- Bond angle analysis enhanced to show all calculated values
- Chain-wise sequence export implemented