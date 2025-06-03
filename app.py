import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
from io import StringIO, BytesIO
import tempfile
import os
import logging
from datetime import datetime
import zipfile

# Import custom modules
from src.pdb_analyzer import PDBAnalyzer
from src.visualization import MolecularVisualizer
from src.structural_analysis import StructuralAnalyzer
from src.sequence_analysis import SequenceAnalyzer
from src.angle_analysis import AngleAnalyzer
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
    initial_sidebar_state="expanded"
)

def main():
    """Main application function"""
    
    # Header with custom styling
    st.markdown("""
    <div style="text-align: center; padding: 20px 0; border-bottom: 2px solid #1f4e79; margin-bottom: 30px;">
        <h1 style="color: #1f4e79; font-family: 'Times New Roman', serif; font-size: 2.5em; margin: 0;">
            Protein Structure Analysis Server
        </h1>
        <p style="color: #6c757d; font-size: 1.1em; margin: 10px 0 0 0; font-style: italic;">
            Academic-Grade Computational Biology Platform
        </p>
    </div>
    """, unsafe_allow_html=True)
    
    st.markdown("""
    <div style="background-color: #f8f9fa; padding: 25px; border-radius: 8px; border-left: 4px solid #1f4e79; margin-bottom: 25px;">
        <h3 style="color: #1f4e79; margin-top: 0;">Platform Overview</h3>
        <p style="text-align: justify; line-height: 1.6; color: #495057;">
        This computational platform provides comprehensive analysis of Protein Data Bank (PDB) files with 
        publication-quality visualizations and rigorous statistical analysis. All methodologies are based on 
        established computational biology algorithms with proper validation and academic citations.
        </p>
        
        <h4 style="color: #1f4e79; margin-top: 20px;">Analytical Capabilities</h4>
        <ul style="color: #495057; line-height: 1.5;">
            <li><strong>Structure Validation:</strong> Comprehensive PDB format validation and quality assessment</li>
            <li><strong>Geometric Analysis:</strong> Radius of gyration, surface area, and molecular volume calculations</li>
            <li><strong>Angular Analysis:</strong> Bond angles and backbone dihedral angle computations</li>
            <li><strong>Secondary Structure:</strong> DSSP-based secondary structure assignment</li>
            <li><strong>Sequence Analysis:</strong> Physicochemical properties and motif identification</li>
            <li><strong>3D Visualization:</strong> Interactive molecular structure rendering</li>
            <li><strong>Export Capabilities:</strong> Publication-ready reports and data packages</li>
        </ul>
    </div>
    """)
    
    # Sidebar for navigation
    st.sidebar.markdown("""
    <h2 style="color: #1f4e79; font-family: 'Times New Roman', serif; margin-bottom: 20px;">
        Analysis Navigation
    </h2>
    """, unsafe_allow_html=True)
    
    analysis_mode = st.sidebar.selectbox(
        "Select Analysis Module",
        ["File Upload", "Structure Analysis", "Angular Analysis", "Sequence Analysis", "Export Results", "Methodology"]
    )
    
    # Initialize session state
    if 'pdb_data' not in st.session_state:
        st.session_state.pdb_data = None
    if 'analysis_results' not in st.session_state:
        st.session_state.analysis_results = {}
    if 'structure_id' not in st.session_state:
        st.session_state.structure_id = None
    
    # Route to appropriate page
    if analysis_mode == "File Upload":
        file_upload_page()
    elif analysis_mode == "Structure Analysis":
        structure_analysis_page()
    elif analysis_mode == "Angular Analysis":
        angular_analysis_page()
    elif analysis_mode == "Sequence Analysis":
        sequence_analysis_page()
    elif analysis_mode == "Export Results":
        export_results_page()
    elif analysis_mode == "Methodology":
        methodology_page()

def file_upload_page():
    """Handle PDB file upload and validation"""
    st.markdown("""
    <h2 style="color: #1f4e79; font-family: 'Times New Roman', serif; border-bottom: 1px solid #dee2e6; padding-bottom: 10px;">
        PDB File Upload and Validation
    </h2>
    """, unsafe_allow_html=True)
    
    # File upload section
    st.subheader("Upload PDB File")
    uploaded_file = st.file_uploader(
        "Choose a PDB file",
        type=['pdb'],
        help="Upload a valid PDB format file for analysis"
    )
    
    if uploaded_file:
        try:
            # Read file content
            file_content = uploaded_file.read().decode('utf-8')
            
            # Validate PDB file
            with st.spinner("Validating PDB file..."):
                validation_result = validate_pdb_file(file_content)
            
            if validation_result['valid']:
                st.success("✅ PDB file successfully validated!")
                
                # Initialize analyzer
                analyzer = PDBAnalyzer()
                
                # Parse PDB file
                with st.spinner("Parsing PDB structure..."):
                    pdb_data = analyzer.parse_pdb_content(file_content)
                
                if pdb_data:
                    st.session_state.pdb_data = pdb_data
                    st.session_state.structure_id = pdb_data.get('structure_id', 'Unknown')
                    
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
                    
                    # Log successful upload
                    logger.info(f"Successfully processed PDB file: {st.session_state.structure_id}")
                    
                else:
                    st.error("❌ Failed to parse PDB file. Please check file format.")
                    
            else:
                st.error("❌ PDB file validation failed:")
                for error in validation_result['errors']:
                    st.error(f"• {error}")
                    
        except Exception as e:
            st.error(f"❌ Error processing file: {str(e)}")
            logger.error(f"File processing error: {str(e)}")
    


def structure_analysis_page():
    """Perform structural analysis"""
    st.header("🔬 Structural Analysis")
    
    if not st.session_state.pdb_data:
        st.warning("⚠️ Please upload a PDB file first.")
        return
    
    # Initialize analyzers
    structural_analyzer = StructuralAnalyzer()
    visualizer = MolecularVisualizer()
    
    st.subheader(f"Analyzing Structure: {st.session_state.structure_id}")
    
    # Analysis options
    col1, col2 = st.columns(2)
    
    with col1:
        run_secondary_structure = st.checkbox("Secondary Structure Analysis", value=True)
        run_geometric_analysis = st.checkbox("Geometric Properties", value=True)
        run_contact_analysis = st.checkbox("Contact Analysis", value=True)
    
    with col2:
        run_ramachandran = st.checkbox("Ramachandran Plot", value=True)
        run_bfactor_analysis = st.checkbox("B-factor Analysis", value=True)
        run_cavity_analysis = st.checkbox("Cavity Detection", value=False)
    
    if st.button("🚀 Run Structural Analysis"):
        try:
            results = {}
            
            # Secondary structure analysis
            if run_secondary_structure:
                with st.spinner("Analyzing secondary structure..."):
                    ss_results = structural_analyzer.analyze_secondary_structure(st.session_state.pdb_data)
                    results['secondary_structure'] = ss_results
                    
                    st.subheader("📊 Secondary Structure Analysis")
                    
                    # Display results
                    col1, col2 = st.columns(2)
                    
                    with col1:
                        st.write("**Secondary Structure Composition:**")
                        ss_df = pd.DataFrame(list(ss_results['composition'].items()), 
                                           columns=['Structure Type', 'Percentage'])
                        st.dataframe(ss_df)
                    
                    with col2:
                        # Pie chart
                        fig = px.pie(ss_df, values='Percentage', names='Structure Type',
                                   title="Secondary Structure Distribution")
                        st.plotly_chart(fig, use_container_width=True)
            
            # Geometric analysis
            if run_geometric_analysis:
                with st.spinner("Calculating geometric properties..."):
                    geom_results = structural_analyzer.analyze_geometry(st.session_state.pdb_data)
                    results['geometry'] = geom_results
                    
                    st.subheader("📐 Geometric Properties")
                    
                    col1, col2, col3 = st.columns(3)
                    
                    with col1:
                        st.metric("Radius of Gyration (Å)", 
                                f"{geom_results['radius_of_gyration']:.2f}")
                        st.metric("Surface Area (Å²)", 
                                f"{geom_results['surface_area']:.2f}")
                    
                    with col2:
                        st.metric("Volume (Å³)", 
                                f"{geom_results['volume']:.2f}")
                        st.metric("Compactness", 
                                f"{geom_results['compactness']:.3f}")
                    
                    with col3:
                        st.metric("Asphericity", 
                                f"{geom_results['asphericity']:.3f}")
                        st.metric("Center of Mass", 
                                f"({geom_results['center_of_mass'][0]:.1f}, "
                                f"{geom_results['center_of_mass'][1]:.1f}, "
                                f"{geom_results['center_of_mass'][2]:.1f})")
            
            # Ramachandran plot
            if run_ramachandran:
                with st.spinner("Generating Ramachandran plot..."):
                    rama_results = structural_analyzer.ramachandran_analysis(st.session_state.pdb_data)
                    results['ramachandran'] = rama_results
                    
                    st.subheader("🎯 Ramachandran Plot Analysis")
                    
                    # Create Ramachandran plot
                    fig = go.Figure()
                    
                    # Add data points
                    fig.add_trace(go.Scatter(
                        x=rama_results['phi_angles'],
                        y=rama_results['psi_angles'],
                        mode='markers',
                        marker=dict(
                            size=6,
                            color=rama_results['residue_types'],
                            colorscale='Viridis',
                            showscale=True
                        ),
                        text=rama_results['residue_names'],
                        hovertemplate='<b>%{text}</b><br>φ: %{x:.1f}°<br>ψ: %{y:.1f}°<extra></extra>'
                    ))
                    
                    fig.update_layout(
                        title="Ramachandran Plot",
                        xaxis_title="φ (degrees)",
                        yaxis_title="ψ (degrees)",
                        width=600,
                        height=500
                    )
                    
                    st.plotly_chart(fig, use_container_width=True)
                    
                    # Statistics
                    col1, col2, col3 = st.columns(3)
                    with col1:
                        st.metric("Favored Regions", f"{rama_results['favored_percentage']:.1f}%")
                    with col2:
                        st.metric("Allowed Regions", f"{rama_results['allowed_percentage']:.1f}%")
                    with col3:
                        st.metric("Outliers", f"{rama_results['outlier_percentage']:.1f}%")
            
            # 3D Visualization
            st.subheader("🧬 3D Structure Visualization")
            
            # Visualization options
            viz_col1, viz_col2 = st.columns(2)
            
            with viz_col1:
                representation = st.selectbox("Representation Style", 
                                            ["cartoon", "stick", "sphere", "surface"])
                color_scheme = st.selectbox("Color Scheme", 
                                          ["chain", "secondary_structure", "bfactor", "residue_type"])
            
            with viz_col2:
                show_surface = st.checkbox("Show Surface", value=False)
                show_labels = st.checkbox("Show Residue Labels", value=False)
            
            # Generate 3D visualization
            try:
                viz_html = visualizer.create_3d_view(
                    st.session_state.pdb_data,
                    representation=representation,
                    color_scheme=color_scheme,
                    show_surface=show_surface,
                    show_labels=show_labels
                )
                
                # Display visualization
                st.html(viz_html)
                
            except Exception as e:
                st.error(f"Visualization error: {str(e)}")
                st.info("3D visualization requires valid PDB structure data.")
            
            # Store results
            st.session_state.analysis_results.update(results)
            
            st.success("✅ Structural analysis completed!")
            
        except Exception as e:
            st.error(f"❌ Analysis failed: {str(e)}")
            logger.error(f"Structural analysis error: {str(e)}")

def angular_analysis_page():
    """Perform angular analysis of protein structures"""
    st.markdown("""
    <h2 style="color: #1f4e79; font-family: 'Times New Roman', serif; border-bottom: 1px solid #dee2e6; padding-bottom: 10px;">
        Angular Analysis
    </h2>
    """, unsafe_allow_html=True)
    
    if not st.session_state.pdb_data:
        st.warning("⚠️ Please upload a PDB file first.")
        return
    
    # Initialize angle analyzer
    angle_analyzer = AngleAnalyzer()
    
    st.markdown(f"""
    <div style="background-color: #e8f4f8; padding: 15px; border-radius: 5px; margin: 20px 0;">
        <strong>Structure:</strong> {st.session_state.structure_id}
    </div>
    """, unsafe_allow_html=True)
    
    # Analysis options
    st.subheader("Analysis Configuration")
    col1, col2 = st.columns(2)
    
    with col1:
        run_bond_angles = st.checkbox("Bond Angle Analysis", value=True, 
                                     help="Calculate angles between consecutive CA atoms")
        run_dihedral_angles = st.checkbox("Dihedral Angle Analysis", value=True,
                                        help="Calculate phi and psi backbone dihedral angles")
    
    with col2:
        show_statistics = st.checkbox("Statistical Analysis", value=True)
        show_chain_analysis = st.checkbox("Per-Chain Analysis", value=True)
    
    if st.button("Run Angular Analysis", type="primary"):
        try:
            results = {}
            
            # Bond angle analysis
            if run_bond_angles:
                with st.spinner("Calculating bond angles..."):
                    bond_results = angle_analyzer.calculate_bond_angles(st.session_state.pdb_data)
                    results['bond_angles'] = bond_results
                    
                    if 'error' not in bond_results:
                        st.subheader("Bond Angle Analysis Results")
                        st.markdown("**Method:** Consecutive CA Atom Bond Angles")
                        
                        # Display statistics
                        if show_statistics and bond_results.get('angle_statistics'):
                            stats = bond_results['angle_statistics']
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
                        
                        # Display smallest angles (as in your original function)
                        if bond_results.get('smallest_angles'):
                            st.subheader("Smallest Bond Angles")
                            smallest_df = pd.DataFrame([
                                {
                                    'Chain': angle['chain_id'],
                                    'Residue ID': angle['residue_center'],
                                    'Residue Name': angle['residue_name'],
                                    'Angle (°)': f"{angle['complementary_angle']:.2f}"
                                }
                                for angle in bond_results['smallest_angles'][:10]
                            ])
                            st.dataframe(smallest_df, use_container_width=True)
                        
                        # Per-chain analysis
                        if show_chain_analysis and bond_results.get('chain_analysis'):
                            st.subheader("Per-Chain Bond Angle Statistics")
                            chain_data = []
                            for chain_id, chain_stats in bond_results['chain_analysis'].items():
                                chain_data.append({
                                    'Chain ID': chain_id,
                                    'Angle Count': chain_stats['angle_count'],
                                    'Mean (°)': f"{chain_stats['mean_angle']:.2f}",
                                    'Std (°)': f"{chain_stats['std_angle']:.2f}",
                                    'Min (°)': f"{chain_stats['min_angle']:.2f}",
                                    'Max (°)': f"{chain_stats['max_angle']:.2f}"
                                })
                            
                            chain_df = pd.DataFrame(chain_data)
                            st.dataframe(chain_df, use_container_width=True)
            
            # Dihedral angle analysis
            if run_dihedral_angles:
                with st.spinner("Calculating dihedral angles..."):
                    dihedral_results = angle_analyzer.calculate_dihedral_angles(st.session_state.pdb_data)
                    results['dihedral_angles'] = dihedral_results
                    
                    if 'error' not in dihedral_results:
                        st.subheader("Dihedral Angle Analysis Results")
                        st.markdown("**Method:** Backbone Phi and Psi Dihedral Angles")
                        
                        # Display statistics
                        if show_statistics and dihedral_results.get('angle_statistics'):
                            stats = dihedral_results['angle_statistics']
                            col1, col2 = st.columns(2)
                            
                            with col1:
                                st.markdown("**Phi Angle Statistics:**")
                                if stats.get('phi_statistics'):
                                    phi_stats = stats['phi_statistics']
                                    st.write(f"Count: {phi_stats['count']}")
                                    st.write(f"Mean: {phi_stats['mean']:.2f}°")
                                    st.write(f"Std: {phi_stats['std']:.2f}°")
                                    st.write(f"Range: {phi_stats['min']:.2f}° to {phi_stats['max']:.2f}°")
                            
                            with col2:
                                st.markdown("**Psi Angle Statistics:**")
                                if stats.get('psi_statistics'):
                                    psi_stats = stats['psi_statistics']
                                    st.write(f"Count: {psi_stats['count']}")
                                    st.write(f"Mean: {psi_stats['mean']:.2f}°")
                                    st.write(f"Std: {psi_stats['std']:.2f}°")
                                    st.write(f"Range: {psi_stats['min']:.2f}° to {psi_stats['max']:.2f}°")
                        
                        # Dihedral angle plot
                        if dihedral_results.get('phi_angles') and dihedral_results.get('psi_angles'):
                            st.subheader("Phi-Psi Angle Distribution")
                            
                            # Create scatter plot
                            fig = go.Figure()
                            fig.add_trace(go.Scatter(
                                x=dihedral_results['phi_angles'],
                                y=dihedral_results['psi_angles'],
                                mode='markers',
                                marker=dict(size=6, opacity=0.7, color='#1f4e79'),
                                name='Residues',
                                hovertemplate='Phi: %{x:.1f}°<br>Psi: %{y:.1f}°<extra></extra>'
                            ))
                            
                            fig.update_layout(
                                title="Phi-Psi Dihedral Angle Plot",
                                xaxis_title="Phi Angle (degrees)",
                                yaxis_title="Psi Angle (degrees)",
                                showlegend=False,
                                width=600,
                                height=500
                            )
                            
                            st.plotly_chart(fig, use_container_width=True)
                        
                        # Per-chain dihedral analysis
                        if show_chain_analysis and dihedral_results.get('chain_analysis'):
                            st.subheader("Per-Chain Dihedral Angle Statistics")
                            chain_data = []
                            for chain_id, chain_stats in dihedral_results['chain_analysis'].items():
                                row = {'Chain ID': chain_id}
                                
                                if chain_stats.get('phi_statistics'):
                                    phi_stats = chain_stats['phi_statistics']
                                    row.update({
                                        'Phi Count': phi_stats['count'],
                                        'Phi Mean (°)': f"{phi_stats['mean']:.2f}",
                                        'Phi Std (°)': f"{phi_stats['std']:.2f}"
                                    })
                                
                                if chain_stats.get('psi_statistics'):
                                    psi_stats = chain_stats['psi_statistics']
                                    row.update({
                                        'Psi Count': psi_stats['count'],
                                        'Psi Mean (°)': f"{psi_stats['mean']:.2f}",
                                        'Psi Std (°)': f"{psi_stats['std']:.2f}"
                                    })
                                
                                chain_data.append(row)
                            
                            if chain_data:
                                chain_df = pd.DataFrame(chain_data)
                                st.dataframe(chain_df, use_container_width=True)
            
            # Store results
            st.session_state.analysis_results.update(results)
            st.success("✅ Angular analysis completed successfully!")
            
        except Exception as e:
            st.error(f"❌ Angular analysis failed: {str(e)}")
            logger.error(f"Angular analysis error: {str(e)}")

def sequence_analysis_page():
    """Perform sequence analysis"""
    st.header("🧬 Sequence Analysis")
    
    if not st.session_state.pdb_data:
        st.warning("⚠️ Please upload a PDB file first.")
        return
    
    sequence_analyzer = SequenceAnalyzer()
    
    st.subheader(f"Analyzing Sequences: {st.session_state.structure_id}")
    
    try:
        # Extract sequences
        sequences = sequence_analyzer.extract_sequences(st.session_state.pdb_data)
        
        if not sequences:
            st.warning("No protein sequences found in the PDB file.")
            return
        
        # Display sequence information
        st.subheader("🔤 Sequence Information")
        
        for i, seq_data in enumerate(sequences):
            with st.expander(f"Chain {seq_data['chain_id']} - {len(seq_data['sequence'])} residues"):
                col1, col2 = st.columns(2)
                
                with col1:
                    st.write(f"**Chain ID:** {seq_data['chain_id']}")
                    st.write(f"**Length:** {len(seq_data['sequence'])} residues")
                    st.write(f"**Molecular Weight:** {seq_data.get('molecular_weight', 'N/A')} Da")
                
                with col2:
                    st.write(f"**N-terminus:** {seq_data['sequence'][:10]}...")
                    st.write(f"**C-terminus:** ...{seq_data['sequence'][-10:]}")
                
                # Full sequence (truncated display)
                st.text_area(
                    f"Sequence (Chain {seq_data['chain_id']})",
                    seq_data['sequence'],
                    height=100,
                    key=f"seq_{i}"
                )
        
        # Sequence analysis options
        st.subheader("🔬 Sequence Analysis Options")
        
        col1, col2 = st.columns(2)
        
        with col1:
            analyze_composition = st.checkbox("Amino Acid Composition", value=True)
            analyze_properties = st.checkbox("Physicochemical Properties", value=True)
            analyze_hydropathy = st.checkbox("Hydropathy Profile", value=True)
        
        with col2:
            analyze_disorder = st.checkbox("Disorder Prediction", value=False)
            analyze_conservation = st.checkbox("Conservation Analysis", value=False)
            analyze_motifs = st.checkbox("Motif Detection", value=False)
        
        if st.button("🚀 Run Sequence Analysis"):
            results = {}
            
            for seq_data in sequences:
                chain_id = seq_data['chain_id']
                sequence = seq_data['sequence']
                
                st.subheader(f"Results for Chain {chain_id}")
                
                # Amino acid composition
                if analyze_composition:
                    composition = sequence_analyzer.analyze_composition(sequence)
                    results[f'chain_{chain_id}_composition'] = composition
                    
                    # Create composition plot
                    comp_df = pd.DataFrame(list(composition.items()), 
                                         columns=['Amino Acid', 'Count'])
                    comp_df['Percentage'] = (comp_df['Count'] / len(sequence)) * 100
                    
                    fig = px.bar(comp_df, x='Amino Acid', y='Percentage',
                               title=f'Amino Acid Composition - Chain {chain_id}')
                    fig.update_layout(xaxis_tickangle=-45)
                    st.plotly_chart(fig, use_container_width=True)
                
                # Physicochemical properties
                if analyze_properties:
                    properties = sequence_analyzer.calculate_properties(sequence)
                    results[f'chain_{chain_id}_properties'] = properties
                    
                    prop_col1, prop_col2, prop_col3 = st.columns(3)
                    
                    with prop_col1:
                        st.metric("Molecular Weight", f"{properties['molecular_weight']:.1f} Da")
                        st.metric("Isoelectric Point", f"{properties['isoelectric_point']:.2f}")
                    
                    with prop_col2:
                        st.metric("Instability Index", f"{properties['instability_index']:.2f}")
                        st.metric("Aliphatic Index", f"{properties['aliphatic_index']:.2f}")
                    
                    with prop_col3:
                        st.metric("GRAVY Score", f"{properties['gravy_score']:.3f}")
                        st.metric("Aromaticity", f"{properties['aromaticity']:.3f}")
                
                # Hydropathy profile
                if analyze_hydropathy:
                    hydropathy = sequence_analyzer.hydropathy_profile(sequence)
                    results[f'chain_{chain_id}_hydropathy'] = hydropathy
                    
                    # Plot hydropathy
                    fig = go.Figure()
                    fig.add_trace(go.Scatter(
                        x=list(range(1, len(hydropathy) + 1)),
                        y=hydropathy,
                        mode='lines',
                        name='Hydropathy',
                        line=dict(color='blue', width=2)
                    ))
                    
                    fig.add_hline(y=0, line_dash="dash", line_color="red",
                                annotation_text="Hydrophobic/Hydrophilic Boundary")
                    
                    fig.update_layout(
                        title=f'Hydropathy Profile - Chain {chain_id}',
                        xaxis_title='Residue Position',
                        yaxis_title='Hydropathy Score',
                        height=400
                    )
                    
                    st.plotly_chart(fig, use_container_width=True)
            
            # Store results
            st.session_state.analysis_results.update(results)
            
            st.success("✅ Sequence analysis completed!")
            
    except Exception as e:
        st.error(f"❌ Sequence analysis failed: {str(e)}")
        logger.error(f"Sequence analysis error: {str(e)}")

def export_results_page():
    """Export analysis results"""
    st.header("📤 Export Results")
    
    if not st.session_state.analysis_results:
        st.warning("⚠️ No analysis results to export. Please run some analyses first.")
        return
    
    export_manager = ExportManager()
    
    st.subheader("Export Options")
    
    # Export format selection
    col1, col2 = st.columns(2)
    
    with col1:
        export_format = st.selectbox(
            "Export Format",
            ["PDF Report", "Excel Workbook", "JSON Data", "CSV Tables", "Complete Package"]
        )
    
    with col2:
        include_visualizations = st.checkbox("Include Visualizations", value=True)
        include_raw_data = st.checkbox("Include Raw Data", value=True)
    
    # Additional options
    st.subheader("Report Options")
    
    report_title = st.text_input("Report Title", 
                                value=f"PDB Analysis Report - {st.session_state.structure_id}")
    author_name = st.text_input("Author Name", value="")
    institution = st.text_input("Institution", value="")
    
    # Generate export
    if st.button("📋 Generate Export"):
        try:
            with st.spinner("Generating export..."):
                
                export_data = {
                    'structure_id': st.session_state.structure_id,
                    'analysis_results': st.session_state.analysis_results,
                    'metadata': {
                        'title': report_title,
                        'author': author_name,
                        'institution': institution,
                        'timestamp': datetime.now().isoformat(),
                        'version': '1.0'
                    }
                }
                
                if export_format == "PDF Report":
                    export_file = export_manager.generate_pdf_report(
                        export_data, include_visualizations
                    )
                    file_ext = "pdf"
                    mime_type = "application/pdf"
                    
                elif export_format == "Excel Workbook":
                    export_file = export_manager.generate_excel_report(
                        export_data, include_raw_data
                    )
                    file_ext = "xlsx"
                    mime_type = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                    
                elif export_format == "JSON Data":
                    export_file = export_manager.generate_json_export(export_data)
                    file_ext = "json"
                    mime_type = "application/json"
                    
                elif export_format == "CSV Tables":
                    export_file = export_manager.generate_csv_package(export_data)
                    file_ext = "zip"
                    mime_type = "application/zip"
                    
                else:  # Complete Package
                    export_file = export_manager.generate_complete_package(
                        export_data, include_visualizations, include_raw_data
                    )
                    file_ext = "zip"
                    mime_type = "application/zip"
                
                # Provide download
                filename = f"{st.session_state.structure_id}_analysis_report.{file_ext}"
                
                st.download_button(
                    label=f"📥 Download {export_format}",
                    data=export_file,
                    file_name=filename,
                    mime=mime_type
                )
                
                st.success("✅ Export generated successfully!")
                
        except Exception as e:
            st.error(f"❌ Export failed: {str(e)}")
            logger.error(f"Export error: {str(e)}")
    
    # Export preview
    if st.session_state.analysis_results:
        st.subheader("📊 Results Summary")
        
        # Create summary
        summary_data = []
        for key, value in st.session_state.analysis_results.items():
            if isinstance(value, dict):
                summary_data.append({
                    'Analysis': key.replace('_', ' ').title(),
                    'Type': 'Dictionary',
                    'Size': len(value),
                    'Status': 'Complete'
                })
            elif isinstance(value, list):
                summary_data.append({
                    'Analysis': key.replace('_', ' ').title(),
                    'Type': 'List',
                    'Size': len(value),
                    'Status': 'Complete'
                })
        
        if summary_data:
            summary_df = pd.DataFrame(summary_data)
            st.dataframe(summary_df, use_container_width=True)

def methodology_page():
    """Display methodology and references"""
    st.header("📚 Methodology and References")
    
    # Load methodology content
    try:
        with open('references/methodology.md', 'r') as f:
            methodology_content = f.read()
        
        st.markdown(methodology_content)
        
    except FileNotFoundError:
        st.warning("Methodology documentation not found.")
        
        # Fallback methodology content
        st.markdown("""
        ## Computational Methods
        
        ### Structural Analysis
        
        **Secondary Structure Analysis**
        - Algorithm: DSSP (Dictionary of Secondary Structure of Proteins)
        - Reference: Kabsch, W. & Sander, C. (1983). Dictionary of protein secondary structure.
        
        **Geometric Properties**
        - Radius of gyration calculated using atomic coordinates
        - Surface area estimated using Shrake-Rupley algorithm
        - Volume calculated using Monte Carlo integration
        
        **Ramachandran Analysis**
        - Phi and psi dihedral angles calculated for each residue
        - Classification based on Ramachandran et al. (1963) criteria
        
        ### Sequence Analysis
        
        **Physicochemical Properties**
        - Molecular weight: Sum of amino acid residue weights
        - Isoelectric point: Calculated using Henderson-Hasselbalch equation
        - Hydropathy: Kyte-Doolittle scale (1982)
        
        **Statistical Analysis**
        - Confidence intervals calculated using bootstrap resampling
        - Statistical significance assessed using appropriate tests
        
        ## Quality Control
        
        - PDB file validation against wwPDB standards
        - Coordinate validation and outlier detection
        - Missing residue identification
        - Chain continuity checks
        
        ## Software Versions
        
        - BioPython: Latest stable version
        - NumPy/SciPy: Latest stable versions
        - Streamlit: Latest stable version
        
        ## Data Processing Pipeline
        
        1. File upload and validation
        2. Structure parsing and validation
        3. Coordinate extraction and cleaning
        4. Analysis execution with error handling
        5. Statistical analysis and validation
        6. Results compilation and export
        
        ## Reproducibility
        
        All analyses are logged with timestamps and parameters for reproducibility.
        Random seeds are set where applicable for consistent results.
        """)

if __name__ == "__main__":
    main()
