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
from src.export_utils import ExportManager
from src.utils import setup_logging, validate_pdb_file

# Configure logging
setup_logging()
logger = logging.getLogger(__name__)

# Page configuration
st.set_page_config(
    page_title="PDB Structure Analysis Server",
    page_icon="⚗️",
    layout="wide",
    initial_sidebar_state="collapsed"
)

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
        font-size: 1.4rem;
        margin-bottom: 15px;
        text-align: center;
        font-family: 'Courier New', monospace;
    }
    
    .loading-subtext {
        font-size: 1rem;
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
    
    /* Hide default Streamlit running animation */
    .stAppViewContainer > .main > div > div > div > div[data-testid="stStatusWidget"] {
        display: none !important;
    }
    
    div[data-testid="stStatusWidget"] {
        display: none !important;
    }
    
    /* Custom protein animation for top-right corner */
    .protein-spinner {
        position: fixed;
        top: 15px;
        right: 15px;
        width: 50px;
        height: 50px;
        z-index: 10000;
        background: var(--background-color);
        border-radius: 8px;
        padding: 8px;
        box-shadow: 0 2px 8px rgba(0,0,0,0.1);
        display: flex;
        align-items: center;
        justify-content: center;
    }
    
    .protein-molecule {
        width: 32px;
        height: 32px;
        position: relative;
        animation: molecule-rotate 2s linear infinite;
    }
    
    .protein-atom {
        position: absolute;
        width: 8px;
        height: 8px;
        border-radius: 50%;
        background: #007acc;
    }
    
    .protein-atom:nth-child(1) {
        top: 0;
        left: 50%;
        transform: translateX(-50%);
        background: #007acc;
    }
    
    .protein-atom:nth-child(2) {
        top: 25%;
        right: 0;
        background: #28a745;
    }
    
    .protein-atom:nth-child(3) {
        bottom: 0;
        right: 25%;
        background: #dc3545;
    }
    
    .protein-atom:nth-child(4) {
        bottom: 0;
        left: 25%;
        background: #ffc107;
    }
    
    .protein-atom:nth-child(5) {
        top: 25%;
        left: 0;
        background: #6f42c1;
    }
    
    .protein-atom:nth-child(6) {
        top: 50%;
        left: 50%;
        transform: translate(-50%, -50%);
        background: #17a2b8;
        width: 12px;
        height: 12px;
    }
    
    @keyframes molecule-rotate {
        0% { transform: rotate(0deg) scale(1); }
        50% { transform: rotate(180deg) scale(1.1); }
        100% { transform: rotate(360deg) scale(1); }
    }
    
    /* Streamlit element font overrides */
    .stButton > button, .stSelectbox, .stTextInput, .stTextArea, 
    .stMetric, .stMarkdown, .stDataFrame, .stInfo, .stSuccess, 
    .stWarning, .stError, .stExpander, .stDownloadButton {
        font-family: 'Courier New', monospace !important;
    }
    </style>
    """, unsafe_allow_html=True)
    
    # Add custom protein animation to replace Streamlit's default spinner
    if st.session_state.get('show_spinner', False):
        st.markdown('''
        <div class="protein-spinner">
            <div class="protein-molecule">
                <div class="protein-atom"></div>
                <div class="protein-atom"></div>
                <div class="protein-atom"></div>
                <div class="protein-atom"></div>
                <div class="protein-atom"></div>
                <div class="protein-atom"></div>
            </div>
        </div>
        ''', unsafe_allow_html=True)
    
    # Simple header using default Streamlit styling
    st.title("PDB Structure Analysis Server")
    st.markdown("**Streamlined Protein Analysis Platform**")
    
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
        st.subheader("Upload PDB File for Analysis")
        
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
                        
                        # Check for HETATOM records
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
    """Check for HETATOM records in PDB file"""
    hetatm_lines = [line for line in pdb_content.split('\n') if line.startswith('HETATM')]
    
    hetatm_info = {
        'has_hetatoms': len(hetatm_lines) > 0,
        'count': len(hetatm_lines),
        'records': [],
        'raw_lines': hetatm_lines  # Store raw PDB lines for export
    }
    
    if hetatm_lines:
        # Parse ALL HETATOM records (removed the [:50] limit)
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
                except Exception as e:
                    logger.warning(f"Error parsing HETATOM line: {str(e)}")
                    continue
    
    return hetatm_info

def generate_hetatom_pdb(hetatm_lines):
    """Generate PDB format content for HETATOM records"""
    header = f"HEADER    HETATOM RECORDS EXTRACTED FROM {st.session_state.structure_id}\n"
    header += f"REMARK   Generated by PDB Analysis Server on {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
    
    pdb_content = header
    for line in hetatm_lines:
        pdb_content += line + "\n"
    
    pdb_content += "END\n"
    return pdb_content

def generate_chain_pdb(chain_data, pdb_content):
    """Generate PDB format content for a specific chain"""
    chain_id = chain_data['chain_id']
    
    # Extract header information
    header_lines = [line for line in pdb_content.split('\n') if line.startswith(('HEADER', 'TITLE', 'COMPND', 'SOURCE', 'REMARK'))]
    
    # Extract ATOM records for the specific chain
    atom_lines = [line for line in pdb_content.split('\n') 
                  if line.startswith('ATOM') and len(line) > 21 and line[21] == chain_id]
    
    # Build PDB content
    pdb_content = f"HEADER    CHAIN {chain_id} FROM {st.session_state.structure_id}\n"
    pdb_content += f"REMARK   Generated by PDB Analysis Server on {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
    pdb_content += f"REMARK   Original chain length: {chain_data.get('length', 'Unknown')} residues\n"
    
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
    
    st.subheader("Structure Successfully Loaded")
    st.write("Click the button below to perform comprehensive analysis")
    
    # Show basic info
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Structure ID", st.session_state.structure_id)
    with col2:
        st.metric("Chains", len(st.session_state.pdb_data.get('chains', [])))
    with col3:
        st.metric("Total Residues", st.session_state.pdb_data.get('total_residues', 0))
    
    # HETATOM information
    if hasattr(st.session_state, 'hetatm_data') and st.session_state.hetatm_data:
        st.info(f"HETATM records detected: {st.session_state.hetatm_data['count']} non-standard atoms")
    
    # Analysis options
    st.subheader("Analysis Options")
    
    # HOH atom selection option
    include_hoh = st.checkbox(
        "Include HOH (water) atoms in HETATOM analysis", 
        value=True,
        help="Uncheck to exclude water molecules from HETATOM analysis"
    )
    
    # Store the option in session state
    st.session_state.include_hoh = include_hoh
    
    # Center the submit button
    col1, col2, col3 = st.columns([1, 1, 1])
    with col2:
        if st.button("Run Complete Analysis", type="primary", use_container_width=True):
            st.session_state.show_spinner = True
            run_comprehensive_analysis()

def analyze_physicochemical_properties(sequence_analyzer, pdb_data):
    """Analyze physicochemical properties of sequences"""
    try:
        sequences = sequence_analyzer.extract_sequences(pdb_data)
        
        if not sequences:
            return {'error': 'No protein sequences found'}
        
        # Combine all sequences for overall analysis
        combined_sequence = ''.join([seq['sequence'] for seq in sequences])
        
        # Analyze composition and properties
        composition = sequence_analyzer.analyze_composition(combined_sequence)
        properties = sequence_analyzer.calculate_properties(combined_sequence)
        
        # Calculate percentages for composition
        total_residues = sum(composition.values())
        composition_percent = {aa: (count/total_residues*100) if total_residues > 0 else 0 
                             for aa, count in composition.items()}
        
        # Get amino acid group percentages
        hydrophobic_count = sum(composition.get(aa, 0) for aa in 'AILMFWYV')
        charged_count = sum(composition.get(aa, 0) for aa in 'RKDE')
        polar_count = sum(composition.get(aa, 0) for aa in 'NQSTYH')
        
        group_properties = {
            'hydrophobic_residues': (hydrophobic_count/total_residues*100) if total_residues > 0 else 0,
            'charged_residues': (charged_count/total_residues*100) if total_residues > 0 else 0,
            'polar_residues': (polar_count/total_residues*100) if total_residues > 0 else 0,
            'molecular_weight': properties.get('molecular_weight', 0),
            'isoelectric_point': properties.get('isoelectric_point', 0)
        }
        
        return {
            'amino_acid_composition': composition,
            'composition_percentages': composition_percent,
            'properties': {**properties, **group_properties}
        }
        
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
        st.session_state.show_spinner = False
        
        # Clear loading overlay and show results
        loading_placeholder.empty()
        st.success("Analysis completed successfully!")
        st.rerun()
        
    except Exception as e:
        # Clear loading overlay and spinner on error
        st.session_state.show_spinner = False
        if 'loading_placeholder' in locals():
            loading_placeholder.empty()
        st.error(f"Analysis failed: {str(e)}")
        logger.error(f"Comprehensive analysis error: {str(e)}")

def get_basic_structure_info(pdb_data):
    """Extract basic structure information"""
    return {
        'structure_id': pdb_data.get('structure_id', 'Unknown'),
        'resolution': pdb_data.get('resolution', 'N/A'),
        'experimental_method': pdb_data.get('experimental_method', 'Unknown'),
        'total_chains': len(pdb_data.get('chains', [])),
        'total_residues': pdb_data.get('total_residues', 0),
        'total_atoms': pdb_data.get('total_atoms', 0),
        'chain_details': pdb_data.get('chains', [])
    }

def display_analysis_results():
    """Display all analysis results in a streamlined format"""
    st.markdown("""
    <h2 style="color: #1f4e79; font-family: 'Times New Roman', serif; text-align: center; margin-bottom: 30px;">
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
    
    # 6. HETATOM Analysis (if present)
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
            if hasattr(st.session_state, 'hetatm_data'):
                del st.session_state.hetatm_data
            st.rerun()

def display_basic_info(basic_info):
    """Display basic structure information"""
    st.markdown("""
    <h3 style="color: #000000; font-family: 'Courier New', monospace; border-bottom: 1px solid #000000; padding-bottom: 8px; font-size: 1.3rem; font-weight: bold;">
        Basic Structure Information
    </h3>
    """, unsafe_allow_html=True)
    
    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.metric("Structure ID", basic_info['structure_id'])
        st.metric("Resolution (Å)", basic_info['resolution'])
    with col2:
        st.metric("Total Chains", basic_info['total_chains'])
        st.metric("Total Residues", basic_info['total_residues'])
    with col3:
        st.metric("Total Atoms", basic_info['total_atoms'])
        st.metric("Method", basic_info['experimental_method'])
    with col4:
        pass  # Space for future metrics
    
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
        chain_df.index = chain_df.index + 1  # Start numbering from 1
        st.dataframe(chain_df, use_container_width=True)

def display_geometric_analysis(geometry):
    """Display geometric analysis results"""
    st.subheader("Geometric Analysis")
    
    col1, col2, col3 = st.columns(3)
    with col1:
        if 'radius_of_gyration' in geometry:
            st.metric("Radius of Gyration (Å)", f"{geometry['radius_of_gyration']:.2f}")
    with col2:
        if 'surface_area' in geometry:
            st.metric("Surface Area (Ų)", f"{geometry['surface_area']:.2f}")
    with col3:
        if 'molecular_volume' in geometry:
            st.metric("Molecular Volume (ų)", f"{geometry['molecular_volume']:.2f}")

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
            st.metric("Total Angles", stats['total_angles'])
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
                    'Bond Angle (°)': f"{angle['complementary_angle']:.2f}",
                    'Raw Angle (°)': f"{angle['angle']:.2f}"
                }
                for angle in bond_angles['all_angles']
            ])
            all_angles_df.index = all_angles_df.index + 1  # Start numbering from 1
            st.dataframe(all_angles_df, use_container_width=True)
            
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
                'Chain': angle['chain_id'],
                'Residue ID': angle['residue_center'],
                'Residue Name': angle['residue_name'],
                'Bond Angle (°)': f"{angle['complementary_angle']:.2f}"
            }
            for angle in bond_angles['smallest_angles'][:10]
        ])
        smallest_df.index = smallest_df.index + 1  # Start numbering from 1
        st.dataframe(smallest_df, use_container_width=True)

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
            st.metric("Total Distances", stats['count'])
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
    
    # Download options for whole sequence matrix (no display to avoid errors)
    if distances.get('whole_sequence_matrix') is not None:
        whole_matrix = distances['whole_sequence_matrix']
        if not whole_matrix.empty:
            st.subheader("Complete Sequence Distance Matrix")
            st.info(f"Matrix size: {len(whole_matrix)}x{len(whole_matrix)} residues across all chains")
            
            # Download options for whole sequence matrix
            col1, col2 = st.columns(2)
            with col1:
                csv_data = whole_matrix.to_csv()
                st.download_button(
                    label="Download Complete Matrix (CSV)",
                    data=csv_data,
                    file_name=f"{st.session_state.structure_id}_complete_matrix.csv",
                    mime="text/csv"
                )
            
            with col2:
                # Excel export for whole sequence
                excel_buffer = io.BytesIO()
                with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                    whole_matrix.to_excel(writer, sheet_name='Complete_Matrix')
                
                excel_buffer.seek(0)
                st.download_button(
                    label="Download Complete Matrix (Excel)",
                    data=excel_buffer.getvalue(),
                    file_name=f"{st.session_state.structure_id}_complete_matrix.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                )
    
    # Chain-wise summary table  
    if distances.get('distance_summary'):
        st.subheader("Distance Summary by Chain")
        summary_df = pd.DataFrame(distances['distance_summary'])
        
        # Format numerical columns
        for col in ['mean_distance', 'min_distance', 'max_distance', 'std_distance']:
            if col in summary_df.columns:
                summary_df[col] = summary_df[col].round(2)
        
        summary_df.index = summary_df.index + 1  # Start numbering from 1
        st.dataframe(summary_df, use_container_width=True)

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
        st.subheader("Amino Acid Composition")
        aa_df = pd.DataFrame(list(physichem['amino_acid_composition'].items()), 
                           columns=['Amino Acid', 'Count'])
        aa_df['Percentage'] = (aa_df['Count'] / aa_df['Count'].sum() * 100).round(2)
        st.dataframe(aa_df, use_container_width=True)
        
        # Composition chart
        fig = px.bar(aa_df, x='Amino Acid', y='Percentage', 
                     title="Amino Acid Composition")
        st.plotly_chart(fig, use_container_width=True)
    
    # Display physicochemical properties
    if physichem.get('properties'):
        st.subheader("Physicochemical Properties")
        props = physichem['properties']
        
        col1, col2, col3 = st.columns(3)
        with col1:
            if 'hydrophobic_residues' in props:
                st.metric("Hydrophobic Residues", f"{props['hydrophobic_residues']:.1f}%")
            if 'charged_residues' in props:
                st.metric("Charged Residues", f"{props['charged_residues']:.1f}%")
        with col2:
            if 'polar_residues' in props:
                st.metric("Polar Residues", f"{props['polar_residues']:.1f}%")
            if 'molecular_weight' in props:
                st.metric("Molecular Weight", f"{props['molecular_weight']/1000:.2f} kDa")
        with col3:
            if 'isoelectric_point' in props:
                st.metric("Isoelectric Point", f"{props['isoelectric_point']:.2f}")

def display_hetatom_analysis():
    """Display HETATOM analysis if present"""
    st.subheader("HETATOM Analysis")
    
    hetatm_data = st.session_state.hetatm_data
    
    # Filter HOH atoms based on user preference
    include_hoh = getattr(st.session_state, 'include_hoh', True)
    
    if include_hoh:
        filtered_records = hetatm_data['records']
        st.info(f"{hetatm_data['count']} HETATOM records detected (including HOH atoms)")
    else:
        filtered_records = [record for record in hetatm_data['records'] if record.get('residue_name') != 'HOH']
        hoh_count = hetatm_data['count'] - len(filtered_records)
        st.info(f"{len(filtered_records)} HETATOM records detected (excluding {hoh_count} HOH atoms)")
    
    if filtered_records:
        st.subheader("All HETATOM Records")
        hetatm_df = pd.DataFrame(filtered_records)
        
        # Show summary statistics
        col1, col2, col3 = st.columns(3)
        with col1:
            unique_residues = hetatm_df['residue_name'].nunique()
            st.metric("Unique Molecules", unique_residues)
        with col2:
            unique_chains = hetatm_df['chain_id'].nunique()
            st.metric("Chains with HETATOMs", unique_chains)
        with col3:
            total_atoms = len(hetatm_df)
            st.metric("Total HETATOM Atoms", total_atoms)
        
        # Display table with expandable view
        with st.expander("View All HETATOM Records", expanded=True):
            hetatm_df.index = hetatm_df.index + 1  # Start numbering from 1
            st.dataframe(hetatm_df, use_container_width=True)
        
        # Group by residue name for better organization
        residue_groups = hetatm_df.groupby('residue_name').size().reset_index(name='atom_count')
        residue_groups = residue_groups.sort_values('atom_count', ascending=False)
        
        st.subheader("HETATOM Summary by Molecule Type")
        residue_groups.index = residue_groups.index + 1  # Start numbering from 1
        st.dataframe(residue_groups, use_container_width=True)
        
        # Export options
        st.subheader("Export HETATOM Data")
        col1, col2, col3 = st.columns(3)
        
        with col1:
            # CSV Export
            hetatm_csv = hetatm_df.to_csv(index=False)
            st.download_button(
                label="Download as CSV",
                data=hetatm_csv,
                file_name=f"{st.session_state.structure_id}_hetatoms.csv",
                mime="text/csv"
            )
        
        with col2:
            # PDB Export (All HETATOMs)
            hetatm_pdb = create_hetatom_pdb_export(filtered_records)
            st.download_button(
                label="Download as PDB",
                data=hetatm_pdb,
                file_name=f"{st.session_state.structure_id}_hetatoms.pdb",
                mime="text/plain"
            )
        
        with col3:
            # Chain-wise PDB Export
            if st.button("Show Chain-wise Downloads"):
                st.session_state.show_chain_hetatom_downloads = True
        
        # Chain-wise download options
        if getattr(st.session_state, 'show_chain_hetatom_downloads', False):
            st.subheader("Chain-wise HETATOM Downloads")
            create_chain_wise_hetatom_downloads(hetatm_df)

def create_hetatom_pdb_export(filtered_records):
    """Create PDB format export for HETATOM records"""
    
    pdb_lines = []
    
    for record in filtered_records:
        # Format HETATOM record according to PDB format
        line = f"HETATM{record.get('atom_id', 1):5d} "
        line += f"{record.get('atom_name', 'UNK'):>4s} "
        line += f"{record.get('residue_name', 'UNK'):>3s} "
        line += f"{record.get('chain_id', 'A'):1s}"
        line += f"{record.get('residue_id', 1):4d}    "
        line += f"{float(record.get('x', 0.0)):8.3f}"
        line += f"{float(record.get('y', 0.0)):8.3f}"
        line += f"{float(record.get('z', 0.0)):8.3f}"
        line += f"{float(record.get('occupancy', 1.0)):6.2f}"
        line += f"{float(record.get('temp_factor', 0.0)):6.2f}"
        line += f"          {record.get('element', ''):>2s}"
        pdb_lines.append(line)
    
    pdb_lines.append("END")
    return "\n".join(pdb_lines)

def create_chain_wise_hetatom_downloads(hetatm_df):
    """Create chain-wise HETATOM download options"""
    
    # Group HETATOMs by chain
    chains = hetatm_df['chain_id'].unique()
    
    cols = st.columns(min(len(chains), 4))  # Max 4 columns
    
    for i, chain_id in enumerate(chains):
        with cols[i % 4]:
            chain_hetatoms = hetatm_df[hetatm_df['chain_id'] == chain_id]
            chain_records = chain_hetatoms.to_dict('records')
            
            st.write(f"**Chain {chain_id}**")
            st.write(f"{len(chain_hetatoms)} HETATOMs")
            
            # Create PDB export for this chain
            chain_pdb = create_hetatom_pdb_export(chain_records)
            st.download_button(
                label=f"Download Chain {chain_id} PDB",
                data=chain_pdb,
                file_name=f"{st.session_state.structure_id}_chain_{chain_id}_hetatoms.pdb",
                mime="text/plain",
                key=f"hetatom_chain_{chain_id}"
            )

if __name__ == "__main__":
    main()