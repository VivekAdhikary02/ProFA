import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
from io import StringIO, BytesIO
import io
import tempfile
import os
import logging
from datetime import datetime

# Import custom modules
from src.pdb_analyzer import PDBAnalyzer
from src.structural_analysis import StructuralAnalyzer
from src.sequence_analysis import SequenceAnalyzer
from src.angle_analysis import AngleAnalyzer
from src.distance_analysis import DistanceAnalyzer
from src.sequence_analysis import RESIDUE_CLASSES, RESIDUE_CLASS_LABELS, RESIDUE_CLASS_SHORT_LABELS
from src.theme import is_dark_mode, page_css, top_bar
from src.utils import setup_logging, validate_pdb_file

APP_NAME = "ProFA"
APP_SUBTITLE = "Integrated Geometric and Physicochemical Protein Analysis"
APP_VERSION = "1.3.0"

# Configure logging
setup_logging()
logger = logging.getLogger(__name__)

# Page configuration
st.set_page_config(
    page_title=APP_NAME,
    page_icon="⚗️",
    layout="wide",
    initial_sidebar_state="collapsed"
)

def render_table(df, formats=None, max_height=None):
    """
    Render a results table with centred headers and centred values.
    
    Args:
        df: DataFrame with the values to show (numeric columns stay numeric)
        formats: optional {column: format string} for display, e.g. "{:.2f}"
        max_height: optional height in pixels; the table scrolls beyond it
    """
    display_df = df.copy()
    for column, fmt in (formats or {}).items():
        if column in display_df.columns:
            display_df[column] = display_df[column].map(
                lambda value, fmt=fmt: fmt.format(value) if pd.notna(value) else ""
            )
    table_html = display_df.to_html(index=False, classes="profa-table", border=0, escape=True)
    style = f' style="max-height: {max_height}px; overflow-y: auto;"' if max_height else ""
    st.markdown(f'<div class="profa-table-wrap"{style}>{table_html}</div>', unsafe_allow_html=True)

def first_model_lines(pdb_content):
    """Lines of the first model only (all lines if the file has no MODEL records)"""
    lines = []
    for line in pdb_content.split('\n'):
        if line.startswith('ENDMDL'):
            break
        lines.append(line)
    return lines

def main():
    """Main application function"""
    
    # CSS with Courier New font and custom animations
    st.markdown("""
    <style>
    /* Font styling for all elements */
    * {
        font-family: 'Courier New', monospace !important;
    }
    
    /* Loading overlay for full-screen analysis */
    .loading-overlay {
        position: fixed;
        top: 0;
        left: 0;
        width: 100%;
        height: 100%;
        background: var(--background-color);
        z-index: 9999;
        display: flex;
        flex-direction: column;
        justify-content: center;
        align-items: center;
    }
    
    .protein-animation {
        width: 100px;
        height: 100px;
        border: 4px solid #ccc;
        border-top: 4px solid #007acc;
        border-radius: 50%;
        animation: spin 1.5s linear infinite;
        margin-bottom: 30px;
    }
    
    @keyframes spin {
        0% { transform: rotate(0deg); }
        100% { transform: rotate(360deg); }
    }
    
    .loading-text {
        font-size: 1.2rem;
        margin-bottom: 15px;
        text-align: center;
        font-family: 'Courier New', monospace;
    }
    
    .loading-subtext {
        font-size: 0.9rem;
        text-align: center;
        opacity: 0.7;
        margin-bottom: 10px;
        font-family: 'Courier New', monospace;
    }
    
    .loading-progress {
        width: 300px;
        height: 6px;
        background: #e0e0e0;
        border-radius: 3px;
        overflow: hidden;
        margin-top: 20px;
    }
    
    .loading-progress-bar {
        height: 100%;
        background: #007acc;
        animation: progress 3s ease-in-out infinite;
    }
    
    @keyframes progress {
        0% { width: 0%; }
        50% { width: 70%; }
        100% { width: 100%; }
    }
    
    /* Hide Streamlit status indicators completely */
    div[data-testid="stStatusWidget"] {
        display: none !important;
    }
    
    .stApp > header[data-testid="stHeader"] {
        display: none !important;
    }
    
    .stAppViewContainer > .main > div[data-testid="stStatusWidget"] {
        display: none !important;
    }
    
    [data-testid="stStatusWidget"] {
        display: none !important;
    }
    
    /* Hide any running indicators */
    .element-container:has([data-testid="stStatusWidget"]) {
        display: none !important;
    }
    
    /* Reduced font sizes back to original */
    .stDataFrame {
        font-size: 0.8rem;
        font-family: 'Courier New', monospace;
    }
    
    .stMetric > div {
        font-size: 0.85rem;
        font-family: 'Courier New', monospace;
    }
    
    .stMarkdown {
        font-size: 0.85rem;
        font-family: 'Courier New', monospace;
    }
    
    /* Streamlit element font overrides */
    .stButton > button, .stSelectbox, .stTextInput, .stTextArea, 
    .stMetric, .stMarkdown, .stDataFrame, .stInfo, .stSuccess, 
    .stWarning, .stError, .stExpander, .stDownloadButton {
        font-family: 'Courier New', monospace !important;
    }
    
    /* Result tables: headers and values centred in the same column */
    .profa-table-wrap {
        width: 100%;
        overflow-x: auto;
        margin: 0.25rem 0 1.25rem 0;
        border: 1px solid #dee2e6;
        border-radius: 6px;
    }
    table.profa-table {
        width: 100%;
        border-collapse: collapse;
        font-size: 0.85rem;
        margin: 0;
    }
    table.profa-table th, table.profa-table td {
        text-align: center !important;
        vertical-align: middle;
        padding: 6px 10px;
        border: 1px solid #e9ecef;
        white-space: nowrap;
    }
    table.profa-table th {
        background: #f8f9fa;
        font-weight: bold;
        position: sticky;
        top: 0;
        z-index: 1;
    }
    table.profa-table tbody tr:nth-child(even) td {
        background: #fcfcfd;
    }
    </style>
    """, unsafe_allow_html=True)
    

    
    # Readability styles (same font family and alignment), plus dark mode if on
    dark = is_dark_mode()
    st.markdown(f"<style>{page_css(dark)}</style>", unsafe_allow_html=True)
    
    # Top right: tutorial button (one tutorial tab) and dark-mode switch
    top_bar(dark, page_kind="tool")
    
    # Centered header
    st.markdown("""
    <div style="text-align: center;">
        <h1>ProFA</h1>
        <p><strong>Integrated Geometric and Physicochemical Protein Analysis</strong></p>
    </div>
    """, unsafe_allow_html=True)
    
    # Initialize session state
    if 'pdb_data' not in st.session_state:
        st.session_state.pdb_data = None
    if 'analysis_results' not in st.session_state:
        st.session_state.analysis_results = {}
    if 'structure_id' not in st.session_state:
        st.session_state.structure_id = None
    if 'analysis_complete' not in st.session_state:
        st.session_state.analysis_complete = False
    if 'show_spinner' not in st.session_state:
        st.session_state.show_spinner = False
    
    # Main interface logic
    if not st.session_state.pdb_data:
        file_upload_section()
    else:
        # Show analysis results if file is uploaded and analyzed
        if st.session_state.analysis_complete:
            display_analysis_results()
        else:
            # Show submit button for analysis
            analysis_submission_section()

def file_upload_section():
    """Centered file upload section"""
    
    # Center the upload section
    col1, col2, col3 = st.columns([1, 2, 1])
    
    with col2:
        st.markdown("""
        <div style="text-align: center;">
            <h3>Upload PDB File for Analysis</h3>
        </div>
        """, unsafe_allow_html=True)
        
        uploaded_file = st.file_uploader(
            "Choose a PDB file",
            type=['pdb'],
            help="Upload a valid PDB format file for comprehensive analysis"
        )
        
        if uploaded_file:
            try:
                # Read file content
                file_content = uploaded_file.read().decode('utf-8')
                
                # Validate PDB file
                with st.spinner("Validating PDB file..."):
                    validation_result = validate_pdb_file(file_content)
                
                if validation_result['valid']:
                    st.success("PDB file successfully validated!")
                    
                    # Initialize analyzer
                    analyzer = PDBAnalyzer()
                    
                    # Parse PDB file
                    with st.spinner("Parsing PDB structure..."):
                        pdb_data = analyzer.parse_pdb_content(file_content)
                    
                    if pdb_data:
                        st.session_state.pdb_data = pdb_data
                        st.session_state.structure_id = pdb_data.get('structure_id', 'Unknown')
                        st.session_state.original_pdb_content = file_content  # Store original content for PDB exports
                        st.session_state.file_uploaded = True
                        
                        # Display basic information
                        st.subheader("Structure Information")
                        col1, col2, col3 = st.columns(3)
                        
                        with col1:
                            st.metric("Structure ID", st.session_state.structure_id)
                            st.metric("Resolution (Å)", f"{pdb_data.get('resolution', 'N/A')}")
                        
                        with col2:
                            st.metric("Number of Chains", len(pdb_data.get('chains', [])))
                            st.metric("Total Residues", pdb_data.get('total_residues', 0))
                        
                        with col3:
                            st.metric("Total Atoms", pdb_data.get('total_atoms', 0))
                            st.metric("Experimental Method", pdb_data.get('experimental_method', 'Unknown'))
                        
                        # Display chain information
                        if pdb_data.get('chains'):
                            st.subheader("Chain Information")
                            chain_df = pd.DataFrame([
                                {
                                    'Chain ID': chain['chain_id'],
                                    'Length': chain['length'],
                                    'First Residue': chain['first_residue'],
                                    'Last Residue': chain['last_residue'],
                                    'Chain Type': chain.get('chain_type', 'Protein')
                                }
                                for chain in pdb_data['chains']
                            ])
                            st.dataframe(chain_df, use_container_width=True)
                        
                        # Check for HETATM records
                        hetatm_info = check_hetatoms(file_content)
                        if hetatm_info['has_hetatoms']:
                            st.info(f"HETATM records detected: {hetatm_info['count']} non-standard atoms found")
                            st.session_state.hetatm_data = hetatm_info
                        else:
                            st.info("No HETATM records found - standard protein structure")
                            st.session_state.hetatm_data = None
                        
                        # Log successful upload
                        logger.info(f"Successfully processed PDB file: {st.session_state.structure_id}")
                        st.rerun()
                        
                    else:
                        st.error("Failed to parse PDB file. Please check file format.")
                        
                else:
                    st.error("PDB file validation failed:")
                    for error in validation_result['errors']:
                        st.error(f"• {error}")
                        
            except Exception as e:
                st.error(f"Error processing file: {str(e)}")
                logger.error(f"File processing error: {str(e)}")

def check_hetatoms(pdb_content):
    """Read HETATM records of the first model from the PDB file"""
    hetatm_lines = [line for line in first_model_lines(pdb_content) if line.startswith('HETATM')]
    
    hetatm_info = {
        'has_hetatoms': len(hetatm_lines) > 0,
        'count': len(hetatm_lines),
        'records': [],
        'raw_lines': []  # Original PDB lines, aligned with 'records', used for PDB export
    }
    
    for line in hetatm_lines:
        if len(line) >= 30:
            try:
                record = {
                    'atom_serial': line[6:11].strip(),
                    'atom_name': line[12:16].strip(),
                    'residue_name': line[17:20].strip(),
                    'chain_id': line[21:22].strip(),
                    'residue_number': line[22:26].strip(),
                    'x_coord': line[30:38].strip(),
                    'y_coord': line[38:46].strip(),
                    'z_coord': line[46:54].strip(),
                    'occupancy': line[54:60].strip() if len(line) > 54 else '',
                    'temp_factor': line[60:66].strip() if len(line) > 60 else '',
                    'element': line[76:78].strip() if len(line) > 76 else ''
                }
                hetatm_info['records'].append(record)
                hetatm_info['raw_lines'].append(line)
            except Exception as e:
                logger.warning(f"Error parsing HETATM line: {str(e)}")
                continue
    
    return hetatm_info

def hetatm_pdb_from_lines(lines, description):
    """PDB-format file built from original HETATM lines (exact column layout preserved)"""
    pdb_content = f"HEADER    HETATM RECORDS {description} FROM {st.session_state.structure_id}\n"
    pdb_content += f"REMARK 999 GENERATED BY {APP_NAME} {APP_VERSION} ON {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
    for line in lines:
        pdb_content += line + "\n"
    pdb_content += "END\n"
    return pdb_content

def generate_chain_pdb(chain_data, pdb_content):
    """Generate PDB format content for a specific chain"""
    chain_id = chain_data['chain_id']
    
    # Extract header information
    header_lines = [line for line in pdb_content.split('\n') if line.startswith(('HEADER', 'TITLE', 'COMPND', 'SOURCE', 'REMARK'))]
    
    # Extract ATOM records for the specific chain (first model only)
    atom_lines = [line for line in first_model_lines(pdb_content)
                  if line.startswith('ATOM') and len(line) > 21 and line[21] == chain_id]
    
    # Build PDB content
    pdb_content = f"HEADER    CHAIN {chain_id} FROM {st.session_state.structure_id}\n"
    pdb_content += f"REMARK 999 GENERATED BY {APP_NAME} {APP_VERSION} ON {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
    pdb_content += f"REMARK 999 ORIGINAL CHAIN LENGTH: {chain_data.get('length', 'Unknown')} RESIDUES\n"
    
    # Add original header lines (first 5 to avoid too much clutter)
    for line in header_lines[:5]:
        if line.strip():
            pdb_content += line + "\n"
    
    # Add atom records
    for line in atom_lines:
        pdb_content += line + "\n"
    
    pdb_content += "END\n"
    return pdb_content

def analysis_submission_section():
    """Show analysis submission interface when file is uploaded"""
    
    st.markdown("""
    <div style="text-align: center;">
        <h3>Structure Successfully Loaded</h3>
        <p>Click the button below to perform comprehensive analysis</p>
    </div>
    """, unsafe_allow_html=True)
    
    # Show basic info
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Structure ID", st.session_state.structure_id)
    with col2:
        st.metric("Chains", len(st.session_state.pdb_data.get('chains', [])))
    with col3:
        st.metric("Total Residues", st.session_state.pdb_data.get('total_residues', 0))
    
    # HETATM information
    if hasattr(st.session_state, 'hetatm_data') and st.session_state.hetatm_data:
        st.info(f"HETATM records detected: {st.session_state.hetatm_data['count']} non-standard atoms")
    
    # Analysis options
    st.markdown("""
    <div style="text-align: center;">
        <h3>Analysis Options</h3>
    </div>
    """, unsafe_allow_html=True)
    
    # HOH atom selection option
    include_hoh = st.checkbox(
        "Include HOH (water) atoms in HETATM analysis", 
        value=True,
        help="Uncheck to exclude water molecules from HETATM analysis"
    )
    
    # Store the option in session state
    st.session_state.include_hoh = include_hoh
    
    # Center the submit button
    col1, col2, col3 = st.columns([1, 1, 1])
    with col2:
        if st.button("Run Complete Analysis", type="primary", use_container_width=True):
            run_comprehensive_analysis()

def analyze_physicochemical_properties(sequence_analyzer, pdb_data):
    """Analyze physicochemical properties of all protein chains"""
    try:
        sequences = sequence_analyzer.extract_sequences(pdb_data)
        
        if not sequences:
            return {'error': 'No protein sequences found'}
        
        # Composition and residue classes over all chains; molecular weight and
        # isoelectric point are computed chain by chain (see SequenceAnalyzer)
        return sequence_analyzer.analyze_physicochemical([seq['sequence'] for seq in sequences])
        
    except Exception as e:
        logger.error(f"Physicochemical analysis failed: {str(e)}")
        return {'error': str(e)}

def run_comprehensive_analysis():
    """Run all required analyses with full-screen loading"""
    try:
        # Show full-screen loading overlay
        loading_placeholder = st.empty()
        
        with loading_placeholder.container():
            st.markdown("""
            <div class="loading-overlay">
                <div class="protein-animation"></div>
                <div class="loading-text">Analyzing Protein Structure</div>
                <div class="loading-subtext">Running comprehensive analysis...</div>
                <div class="loading-progress">
                    <div class="loading-progress-bar"></div>
                </div>
            </div>
            """, unsafe_allow_html=True)
        
        results = {}
        
        # Initialize analyzers
        structural_analyzer = StructuralAnalyzer()
        angle_analyzer = AngleAnalyzer()
        sequence_analyzer = SequenceAnalyzer()
        distance_analyzer = DistanceAnalyzer()
        
        # 1. Basic Structure Information
        basic_info = get_basic_structure_info(st.session_state.pdb_data)
        results['basic_info'] = basic_info
        
        # 2. Geometric Analysis
        geom_results = structural_analyzer.analyze_geometry(st.session_state.pdb_data)
        results['geometry'] = geom_results
        
        # 3. Bond Angle Analysis
        bond_results = angle_analyzer.calculate_bond_angles(st.session_state.pdb_data)
        results['bond_angles'] = bond_results
        
        # 4. Sequence Extraction
        sequence_results = sequence_analyzer.extract_sequences(st.session_state.pdb_data)
        results['sequences'] = {'sequences': sequence_results}
        
        # 5. Distance Analysis
        distance_results = distance_analyzer.calculate_ca_distances(st.session_state.pdb_data)
        results['distances'] = distance_results
        
        # 6. Physicochemical Properties
        physichem_results = analyze_physicochemical_properties(sequence_analyzer, st.session_state.pdb_data)
        results['physicochemical'] = physichem_results
        
        # Store results and mark complete
        st.session_state.analysis_results = results
        st.session_state.analysis_complete = True
        
        # Clear loading overlay and show results
        loading_placeholder.empty()
        st.success("Analysis completed successfully!")
        st.rerun()
        
    except Exception as e:
        # Clear loading overlay on error
        if 'loading_placeholder' in locals():
            loading_placeholder.empty()
        st.error(f"Analysis failed: {str(e)}")
        logger.error(f"Comprehensive analysis error: {str(e)}")

def get_basic_structure_info(pdb_data):
    """Extract basic structure information"""
    return {
        'structure_id': pdb_data.get('structure_id', 'Unknown'),
        'resolution': pdb_data.get('resolution') if pdb_data.get('resolution') is not None else 'N/A',
        'experimental_method': pdb_data.get('experimental_method', 'Unknown'),
        'total_chains': len(pdb_data.get('chains', [])),
        'total_residues': pdb_data.get('total_residues', 0),
        'total_atoms': pdb_data.get('total_atoms', 0),
        'model_count': pdb_data.get('model_count', 1),
        'chain_details': pdb_data.get('chains', [])
    }

def display_analysis_results():
    """Display all analysis results in a streamlined format"""
    st.markdown("""
    <h2 style="color: #000000; font-family: 'Times New Roman', serif; text-align: center; margin-bottom: 30px;">
        Analysis Results
    </h2>
    """, unsafe_allow_html=True)
    
    results = st.session_state.analysis_results
    
    # 1. Basic Structure Information
    if 'basic_info' in results:
        display_basic_info(results['basic_info'])
    
    # 2. Geometric Analysis
    if 'geometry' in results:
        display_geometric_analysis(results['geometry'])
    
    # 3. Bond Angle Analysis
    if 'bond_angles' in results:
        display_bond_angle_analysis(results['bond_angles'])
    
    # 4. Sequence Analysis
    if 'sequences' in results:
        display_sequence_analysis(results['sequences'])
    
    # 5. Distance Analysis
    if 'distances' in results:
        display_distance_analysis(results['distances'])
    
    # 6. Physicochemical Properties
    if 'physicochemical' in results:
        display_physicochemical_analysis(results['physicochemical'])
    
    # 7. HETATM Analysis (if present)
    if hasattr(st.session_state, 'hetatm_data') and st.session_state.hetatm_data:
        display_hetatom_analysis()
    
    # Reset button
    st.markdown("---")
    col1, col2, col3 = st.columns([1, 1, 1])
    with col2:
        if st.button("🔄 Analyze New Structure", use_container_width=True):
            # Reset session state
            st.session_state.pdb_data = None
            st.session_state.analysis_results = {}
            st.session_state.analysis_complete = False
            st.session_state.structure_id = None
            for key in ('hetatm_data', 'original_pdb_content', 'include_hoh',
                        'show_chain_hetatom_downloads', 'file_uploaded'):
                if key in st.session_state:
                    del st.session_state[key]
            st.rerun()
    
    st.caption(f"{APP_NAME} version {APP_VERSION}")

def display_basic_info(basic_info):
    """Display basic structure information"""
    st.markdown("""
    <h3 style="color: #000000; font-family: 'Courier New', monospace; border-bottom: 1px solid #000000; padding-bottom: 8px; font-size: 1.3rem; font-weight: bold;">
        Basic Structure Information
    </h3>
    """, unsafe_allow_html=True)
    
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Structure ID", basic_info['structure_id'])
        st.metric("Resolution (Å)", basic_info['resolution'])
    with col2:
        st.metric("Total Chains", basic_info['total_chains'])
        st.metric("Total Residues", f"{basic_info['total_residues']:,}")
    with col3:
        st.metric("Total Atoms", f"{basic_info['total_atoms']:,}")
        st.metric("Method", basic_info['experimental_method'])
    
    if basic_info.get('model_count', 1) > 1:
        st.info(f"The file contains {basic_info['model_count']} models; all results are for model 1.")
    
    # Chain details table
    if basic_info['chain_details']:
        st.subheader("Chain Details")
        chain_df = pd.DataFrame([
            {
                'Chain ID': chain['chain_id'],
                'Length': chain['length'],
                'First Residue': chain['first_residue'],
                'Last Residue': chain['last_residue'],
                'Chain Type': chain.get('chain_type', 'Protein')
            }
            for chain in basic_info['chain_details']
        ])
        render_table(chain_df)

def display_geometric_analysis(geometry):
    """Display geometric analysis results"""
    st.subheader("Geometric Analysis")
    
    if 'error' in geometry:
        st.error(f"Geometric analysis failed: {geometry['error']}")
        return
    
    col1, col2 = st.columns(2)
    with col1:
        st.metric("Radius of Gyration (Å)", f"{geometry['radius_of_gyration']:.2f}")
    with col2:
        st.metric("Convex-Hull Surface Area (Å²)", f"{geometry['surface_area']:,.2f}")
    
    if geometry.get('surface_area_method') != 'convex hull':
        st.caption("A convex hull could not be constructed; the surface area is the atom-count approximation.")

def display_bond_angle_analysis(bond_angles):
    """Display bond angle analysis with all angles and smallest 10"""
    st.subheader("Bond Angle Analysis")
    
    if 'error' in bond_angles:
        st.error(f"Bond angle analysis failed: {bond_angles['error']}")
        return
    
    # Display statistics
    if bond_angles.get('angle_statistics'):
        stats = bond_angles['angle_statistics']
        col1, col2, col3, col4 = st.columns(4)
        
        with col1:
            st.metric("Total Angles", f"{stats['total_angles']:,}")
            st.metric("Mean Angle", f"{stats['mean_angle']:.2f}°")
        with col2:
            st.metric("Median Angle", f"{stats['median_angle']:.2f}°")
            st.metric("Std Deviation", f"{stats['std_angle']:.2f}°")
        with col3:
            st.metric("Min Angle", f"{stats['min_angle']:.2f}°")
            st.metric("Max Angle", f"{stats['max_angle']:.2f}°")
        with col4:
            st.metric("Q25", f"{stats['q25']:.2f}°")
            st.metric("Q75", f"{stats['q75']:.2f}°")
    
    # Display all calculated angles in an expandable section
    if bond_angles.get('all_angles'):
        with st.expander("View All Calculated Bond Angles", expanded=False):
            all_angles_df = pd.DataFrame([
                {
                    'Chain': angle['chain_id'],
                    'Residue ID': angle['residue_center'],
                    'Residue Name': angle['residue_name'],
                    'Bond Angle (°)': round(angle['complementary_angle'], 2),
                    'Raw Angle (°)': round(angle['angle'], 2)
                }
                for angle in bond_angles['all_angles']
            ])
            st.caption("Bond Angle = 180° − Raw Angle, where Raw Angle is the angle between successive Cα–Cα vectors.")
            render_table(all_angles_df, formats={'Bond Angle (°)': "{:.2f}", 'Raw Angle (°)': "{:.2f}"},
                         max_height=420)
            
            # Download button for all angles
            csv_data = all_angles_df.to_csv(index=False)
            st.download_button(
                label="Download All Bond Angles (CSV)",
                data=csv_data,
                file_name=f"{st.session_state.structure_id}_bond_angles.csv",
                mime="text/csv"
            )
    
    # Display smallest 10 angles
    if bond_angles.get('smallest_angles'):
        st.subheader("10 Smallest Bond Angles")
        smallest_df = pd.DataFrame([
            {
                'Rank': rank,
                'Chain': angle['chain_id'],
                'Residue ID': angle['residue_center'],
                'Residue Name': angle['residue_name'],
                'Bond Angle (°)': angle['complementary_angle']
            }
            for rank, angle in enumerate(bond_angles['smallest_angles'][:10], start=1)
        ])
        render_table(smallest_df, formats={'Bond Angle (°)': "{:.2f}"})

def display_distance_matrix(matrix_df, title):
    """Display distance matrix as a scrollable table without limits"""
    
    if matrix_df.empty:
        st.warning("No matrix data available")
        return
    
    st.subheader(title)
    
    # Round values for better display
    display_matrix = matrix_df.round(2)
    
    # Display the full matrix table (scrollable)
    st.dataframe(display_matrix, use_container_width=True)

def display_distance_analysis(distances):
    """Display alpha carbon distance analysis results with matrix visualizations"""
    st.subheader("Alpha Carbon Pairwise Distance Analysis")
    
    if 'error' in distances:
        st.error(f"Distance analysis failed: {distances['error']}")
        return
    
    # Overall statistics
    if distances.get('overall_statistics'):
        stats = distances['overall_statistics']
        st.subheader("Overall Distance Statistics")
        
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            st.metric("Total Distances", f"{stats['count']:,}")
            st.metric("Mean Distance (Å)", f"{stats['mean']:.2f}")
        with col2:
            st.metric("Median Distance (Å)", f"{stats['median']:.2f}")
            st.metric("Std Deviation (Å)", f"{stats['std']:.2f}")
        with col3:
            st.metric("Min Distance (Å)", f"{stats['min']:.2f}")
            st.metric("Max Distance (Å)", f"{stats['max']:.2f}")
        with col4:
            st.metric("Range (Å)", f"{stats['range']:.2f}")
            st.metric("Q25-Q75 (Å)", f"{stats['q25']:.2f} - {stats['q75']:.2f}")
    
    # Display chain-wise distance matrices
    if distances.get('chain_matrices'):
        st.subheader("Chain-wise Distance Matrices")
        
        for chain_id, matrix_df in distances['chain_matrices'].items():
            with st.expander(f"Chain {chain_id} Matrix ({len(matrix_df)}x{len(matrix_df)} residues)"):
                
                # Display matrix as table
                display_distance_matrix(matrix_df, f"Chain {chain_id} Distance Matrix")
                
                # Download options
                col1, col2 = st.columns(2)
                with col1:
                    # CSV export
                    csv_data = matrix_df.to_csv()
                    st.download_button(
                        label=f"Download Chain {chain_id} Matrix (CSV)",
                        data=csv_data,
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}_matrix.csv",
                        mime="text/csv",
                        key=f"csv_matrix_{chain_id}"
                    )
                
                with col2:
                    # Excel export
                    excel_buffer = io.BytesIO()
                    with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                        matrix_df.to_excel(writer, sheet_name=f'Chain_{chain_id}')
                    
                    excel_buffer.seek(0)
                    st.download_button(
                        label=f"Download Chain {chain_id} Matrix (Excel)",
                        data=excel_buffer.getvalue(),
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}_matrix.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                        key=f"excel_matrix_{chain_id}"
                    )
    
    # Chain-wise summary table
    if distances.get('distance_summary'):
        st.subheader("Distance Summary by Chain")
        summary_df = pd.DataFrame(distances['distance_summary']).rename(columns={
            'chain_id': 'Chain ID',
            'residue_count': 'Residues',
            'distance_count': 'Distance Pairs',
            'mean_distance': 'Mean (Å)',
            'median_distance': 'Median (Å)',
            'std_distance': 'SD (Å)',
            'min_distance': 'Minimum (Å)',
            'max_distance': 'Maximum (Å)',
            'range_distance': 'Range (Å)',
            'q25_distance': 'Q25 (Å)',
            'q75_distance': 'Q75 (Å)'
        })
        two_decimals = {col: "{:.2f}" for col in summary_df.columns if col.endswith('(Å)')}
        render_table(summary_df, formats={'Distance Pairs': "{:,}", **two_decimals})

def display_sequence_analysis(sequences):
    """Display sequence analysis with chain-wise data and download options"""
    st.subheader("Sequence Analysis")
    
    if 'error' in sequences:
        st.error(f"Sequence analysis failed: {sequences['error']}")
        return
    
    # Display extracted sequences
    if sequences.get('sequences'):
        st.subheader("Extracted Protein Sequences")
        
        for i, seq_data in enumerate(sequences['sequences']):
            chain_id = seq_data['chain_id']
            sequence = seq_data['sequence']
            
            with st.expander(f"Chain {chain_id} - Length: {len(sequence)} residues", expanded=False):
                st.text_area(
                    f"Sequence (Chain {chain_id})",
                    value=sequence,
                    height=100,
                    key=f"seq_{chain_id}_{i}"
                )
                
                # Download buttons for individual chain
                col1, col2 = st.columns(2)
                with col1:
                    st.download_button(
                        label=f"Download Chain {chain_id} (FASTA)",
                        data=f">Chain_{chain_id}_{st.session_state.structure_id}\n{sequence}",
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}.fasta",
                        mime="text/plain",
                        key=f"download_fasta_{chain_id}_{i}"
                    )
                with col2:
                    # Get original PDB file content for chain extraction
                    if hasattr(st.session_state, 'original_pdb_content'):
                        chain_pdb_data = generate_chain_pdb(seq_data, st.session_state.original_pdb_content)
                        st.download_button(
                            label=f"Download Chain {chain_id} (PDB)",
                            data=chain_pdb_data,
                            file_name=f"{st.session_state.structure_id}_chain_{chain_id}.pdb",
                            mime="text/plain",
                            key=f"download_pdb_{chain_id}_{i}"
                        )
        
        # Download all sequences
        all_sequences = ""
        for seq_data in sequences['sequences']:
            all_sequences += f">Chain_{seq_data['chain_id']}_{st.session_state.structure_id}\n{seq_data['sequence']}\n"
        
        st.download_button(
            label="Download All Sequences (FASTA)",
            data=all_sequences,
            file_name=f"{st.session_state.structure_id}_all_sequences.fasta",
            mime="text/plain"
        )

def display_physicochemical_analysis(physichem):
    """Display physicochemical properties analysis"""
    st.subheader("Physicochemical Properties")
    
    if 'error' in physichem:
        st.error(f"Physicochemical analysis failed: {physichem['error']}")
        return
    
    # Display amino acid composition
    if physichem.get('amino_acid_composition'):
        st.markdown("#### Amino Acid Composition")
        aa_df = pd.DataFrame(list(physichem['amino_acid_composition'].items()), 
                           columns=['Amino Acid', 'Count'])
        aa_df['Percentage (%)'] = aa_df['Count'] / aa_df['Count'].sum() * 100
        render_table(aa_df, formats={'Percentage (%)': "{:.2f}"}, max_height=420)
        
        # Composition chart
        fig = px.bar(aa_df, x='Amino Acid', y='Percentage (%)')
        text_color = "#f1f3f5" if st.session_state.get('profa_dark_mode') else "#000000"
        fig.update_layout(margin=dict(t=20), font=dict(color=text_color),
                          paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)")
        fig.update_xaxes(tickfont=dict(color=text_color), title_font=dict(color=text_color),
                         linecolor=text_color, showline=True)
        fig.update_yaxes(tickfont=dict(color=text_color), title_font=dict(color=text_color),
                         linecolor=text_color, showline=True, gridcolor="#495057" if text_color != "#000000" else "#e9ecef")
        st.plotly_chart(fig, use_container_width=True)
    
    # Display physicochemical properties
    if physichem.get('properties'):
        props = physichem['properties']
        st.markdown("#### Residue Classes and Molecular Properties")
        
        # Row 1: the five mutually exclusive residue classes
        class_cols = st.columns(len(RESIDUE_CLASSES))
        for col, class_name in zip(class_cols, RESIDUE_CLASSES):
            with col:
                st.metric(
                    RESIDUE_CLASS_SHORT_LABELS[class_name],
                    f"{props[f'{class_name}_residues']:.1f}%",
                    help=f"{class_members(class_name)}; "
                         f"{props[f'{class_name}_count']} of {props['total_residues']} residues"
                )
        
        # Row 2: molecular properties
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            st.metric("Molecular Weight", f"{props['molecular_weight']/1000:.2f} kDa")
        with col2:
            st.metric("Isoelectric Point", f"{props['isoelectric_point']:.2f}")
        with col3:
            st.metric("Protein Chains", props['chain_count'])
        with col4:
            st.metric("Residues Analysed", f"{props['total_residues']:,}")
        
        class_df = pd.DataFrame([
            {
                'Class': RESIDUE_CLASS_LABELS[name],
                'Residues Included': class_members(name),
                'Count': props[f'{name}_count'],
                'Percentage (%)': props[f'{name}_residues']
            }
            for name in RESIDUE_CLASSES
        ])
        if props.get('nonstandard_count', 0):
            class_df.loc[len(class_df)] = ['Non-standard (no class)', 'X',
                                           props['nonstandard_count'],
                                           props['nonstandard_residues']]
        render_table(class_df, formats={'Percentage (%)': "{:.1f}"})
        st.caption("Molecular weight is the sum of the per-chain masses. The isoelectric point uses the "
                   "Bjellqvist pKa scale (as in ExPASy ProtParam) and includes the N- and C-terminus of every chain.")

def class_members(name):
    """Residues of a class, as shown to the user"""
    return ', '.join(sorted(RESIDUE_CLASSES[name]))

def display_hetatom_analysis():
    """Display HETATM analysis if present"""
    st.subheader("HETATM Analysis")
    
    hetatm_data = st.session_state.hetatm_data
    
    # Filter HOH atoms based on user preference
    include_hoh = getattr(st.session_state, 'include_hoh', True)
    paired = list(zip(hetatm_data['records'], hetatm_data['raw_lines']))
    
    if include_hoh:
        st.info(f"{len(paired)} HETATM records detected (including HOH atoms)")
    else:
        hoh_count = sum(1 for record, _ in paired if record.get('residue_name') == 'HOH')
        paired = [(record, line) for record, line in paired if record.get('residue_name') != 'HOH']
        st.info(f"{len(paired)} HETATM records detected (excluding {hoh_count} HOH atoms)")
    
    filtered_records = [record for record, _ in paired]
    filtered_lines = [line for _, line in paired]
    
    if filtered_records:
        st.subheader("All HETATM Records")
        hetatm_df = pd.DataFrame(filtered_records)
        
        # Show summary statistics
        col1, col2, col3 = st.columns(3)
        with col1:
            st.metric("Unique Molecules", hetatm_df['residue_name'].nunique())
        with col2:
            st.metric("Chains with HETATM Records", hetatm_df['chain_id'].nunique())
        with col3:
            st.metric("Total HETATM Atoms", f"{len(hetatm_df):,}")
        
        # Keep the large HETATM table collapsed by default to avoid
        # rendering hundreds or thousands of rows in the frontend.
        with st.expander("View All HETATM Records", expanded=False):
            preview_df = hetatm_df.head(100).rename(columns={
                'atom_serial': 'Serial', 'atom_name': 'Atom', 'residue_name': 'Residue',
                'chain_id': 'Chain', 'residue_number': 'Residue No.', 'x_coord': 'X',
                'y_coord': 'Y', 'z_coord': 'Z', 'occupancy': 'Occupancy',
                'temp_factor': 'B-factor', 'element': 'Element'
            })
            st.caption(
                f"Preview: first {len(preview_df)} of {len(hetatm_df)} records. "
                "Use the export buttons below to access all records."
            )
            render_table(preview_df, max_height=420)
        
        # Group by residue name for better organization
        residue_groups = (hetatm_df.groupby('residue_name').size()
                          .reset_index(name='Atom Count')
                          .rename(columns={'residue_name': 'Molecule (Residue Name)'})
                          .sort_values('Atom Count', ascending=False))
        
        st.subheader("HETATM Summary by Molecule Type")
        render_table(residue_groups, formats={'Atom Count': "{:,}"})
        
        # Export options
        st.subheader("Export HETATM Data")
        col1, col2, col3 = st.columns(3)
        
        with col1:
            st.download_button(
                label="Download as CSV",
                data=hetatm_df.to_csv(index=False),
                file_name=f"{st.session_state.structure_id}_hetatm.csv",
                mime="text/csv"
            )
        
        with col2:
            st.download_button(
                label="Download as PDB",
                data=hetatm_pdb_from_lines(filtered_lines, "EXTRACTED"),
                file_name=f"{st.session_state.structure_id}_hetatm.pdb",
                mime="text/plain"
            )
        
        with col3:
            if st.button("Show Chain-wise Downloads"):
                st.session_state.show_chain_hetatom_downloads = True
        
        # Chain-wise download options
        if getattr(st.session_state, 'show_chain_hetatom_downloads', False):
            st.subheader("Chain-wise HETATM Downloads")
            create_chain_wise_hetatom_downloads(filtered_records, filtered_lines)

def create_chain_wise_hetatom_downloads(records, lines):
    """Create chain-wise HETATM download options"""
    
    chains = list(dict.fromkeys(record['chain_id'] for record in records))
    cols = st.columns(min(len(chains), 4))  # Max 4 columns
    
    for i, chain_id in enumerate(chains):
        with cols[i % 4]:
            chain_lines = [line for record, line in zip(records, lines) if record['chain_id'] == chain_id]
            label = chain_id or "(blank)"
            
            st.write(f"**Chain {label}**")
            st.write(f"{len(chain_lines)} HETATM atoms")
            
            st.download_button(
                label=f"Download Chain {label} PDB",
                data=hetatm_pdb_from_lines(chain_lines, f"OF CHAIN {label}"),
                file_name=f"{st.session_state.structure_id}_chain_{chain_id or 'blank'}_hetatm.pdb",
                mime="text/plain",
                key=f"hetatom_chain_{chain_id or 'blank'}"
            )

if __name__ == "__main__":
    main()