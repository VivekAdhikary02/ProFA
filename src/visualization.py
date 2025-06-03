"""
Molecular visualization module using Py3Dmol for 3D structure display.
Generates interactive HTML visualizations of protein structures.
"""

import numpy as np
import logging
from typing import Dict, List, Any, Optional
import tempfile
import os

logger = logging.getLogger(__name__)

class MolecularVisualizer:
    """Class for creating 3D molecular visualizations"""
    
    def __init__(self):
        """Initialize the molecular visualizer"""
        self.default_colors = {
            'chain': ['#FF6B6B', '#4ECDC4', '#45B7D1', '#96CEB4', '#FECA57', '#FF9FF3'],
            'secondary_structure': {
                'helix': '#FF6B6B',
                'sheet': '#4ECDC4', 
                'loop': '#45B7D1'
            },
            'bfactor': 'RdYlBu',
            'residue_type': {
                'hydrophobic': '#FFA500',
                'hydrophilic': '#0000FF',
                'positive': '#FF0000',
                'negative': '#00FF00',
                'polar': '#800080'
            }
        }
    
    def create_3d_view(self, 
                      pdb_data: Dict[str, Any], 
                      representation: str = 'cartoon',
                      color_scheme: str = 'chain',
                      show_surface: bool = False,
                      show_labels: bool = False,
                      width: int = 800,
                      height: int = 600) -> str:
        """
        Create 3D molecular visualization HTML
        
        Args:
            pdb_data: Parsed PDB structure data
            representation: Visual representation style
            color_scheme: Coloring scheme to use
            show_surface: Whether to show molecular surface
            show_labels: Whether to show residue labels
            width: Viewer width in pixels
            height: Viewer height in pixels
            
        Returns:
            HTML string containing the 3D visualization
        """
        
        try:
            # Generate PDB content for visualization
            pdb_content = self._generate_pdb_content(pdb_data)
            
            if not pdb_content:
                return self._create_error_html("Failed to generate PDB content for visualization")
            
            # Create the HTML with embedded 3Dmol.js
            html_content = f"""
            <!DOCTYPE html>
            <html>
            <head>
                <script src="https://3Dmol.csb.pitt.edu/build/3Dmol-min.js"></script>
                <style>
                    #viewer_{id(self)} {{
                        width: {width}px;
                        height: {height}px;
                        margin: 0 auto;
                        border: 1px solid #ccc;
                        border-radius: 5px;
                    }}
                    .controls {{
                        margin: 10px 0;
                        text-align: center;
                    }}
                    .control-btn {{
                        margin: 2px;
                        padding: 5px 10px;
                        background: #f0f0f0;
                        border: 1px solid #ccc;
                        border-radius: 3px;
                        cursor: pointer;
                    }}
                    .control-btn:hover {{
                        background: #e0e0e0;
                    }}
                </style>
            </head>
            <body>
                <div class="controls">
                    <button class="control-btn" onclick="resetView()">Reset View</button>
                    <button class="control-btn" onclick="toggleSpin()">Toggle Spin</button>
                    <button class="control-btn" onclick="toggleFullscreen()">Fullscreen</button>
                </div>
                <div id="viewer_{id(self)}"></div>
                
                <script>
                    var viewer = null;
                    var spinning = false;
                    
                    // Initialize viewer
                    function initializeViewer() {{
                        viewer = $3Dmol.createViewer("viewer_{id(self)}", {{
                            defaultcolors: $3Dmol.rasmolElementColors
                        }});
                        
                        // Add PDB data
                        var pdbData = `{pdb_content}`;
                        viewer.addModel(pdbData, "pdb");
                        
                        // Apply styling
                        {self._generate_styling_js(representation, color_scheme, show_surface, show_labels)}
                        
                        // Set initial view
                        viewer.zoomTo();
                        viewer.render();
                    }}
                    
                    // Control functions
                    function resetView() {{
                        if (viewer) {{
                            viewer.zoomTo();
                            viewer.render();
                        }}
                    }}
                    
                    function toggleSpin() {{
                        if (viewer) {{
                            if (spinning) {{
                                viewer.spin(false);
                                spinning = false;
                            }} else {{
                                viewer.spin(true);
                                spinning = true;
                            }}
                        }}
                    }}
                    
                    function toggleFullscreen() {{
                        var elem = document.getElementById("viewer_{id(self)}");
                        if (elem.requestFullscreen) {{
                            elem.requestFullscreen();
                        }} else if (elem.mozRequestFullScreen) {{
                            elem.mozRequestFullScreen();
                        }} else if (elem.webkitRequestFullscreen) {{
                            elem.webkitRequestFullscreen();
                        }}
                    }}
                    
                    // Initialize when page loads
                    document.addEventListener('DOMContentLoaded', function() {{
                        initializeViewer();
                    }});
                </script>
            </body>
            </html>
            """
            
            return html_content
            
        except Exception as e:
            logger.error(f"Error creating 3D visualization: {str(e)}")
            return self._create_error_html(f"Visualization error: {str(e)}")
    
    def _generate_pdb_content(self, pdb_data: Dict[str, Any]) -> str:
        """Generate PDB format content from parsed data"""
        
        try:
            pdb_lines = []
            
            # Add header information
            structure_id = pdb_data.get('structure_id', 'UNKN')
            title = pdb_data.get('title', 'Unknown Structure')
            
            pdb_lines.append(f"HEADER    PROTEIN                             {structure_id}")
            pdb_lines.append(f"TITLE     {title}")
            
            # Add experimental data if available
            if pdb_data.get('experimental_method'):
                pdb_lines.append(f"EXPDTA    {pdb_data['experimental_method']}")
            
            if pdb_data.get('resolution'):
                pdb_lines.append(f"REMARK   2 RESOLUTION. {pdb_data['resolution']} ANGSTROMS.")
            
            # Add atomic coordinates
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            atom_serial = 1
            for atom in atoms:
                # Format ATOM record
                line = self._format_atom_record(
                    atom_serial,
                    atom['atom_name'],
                    atom['residue_name'],
                    atom['chain_id'],
                    atom['residue_id'],
                    atom['coordinates'],
                    atom.get('occupancy', 1.00),
                    atom.get('bfactor', 20.00),
                    atom.get('element', atom['atom_name'][0])
                )
                pdb_lines.append(line)
                atom_serial += 1
            
            pdb_lines.append("END")
            
            return '\n'.join(pdb_lines)
            
        except Exception as e:
            logger.error(f"Error generating PDB content: {str(e)}")
            return ""
    
    def _format_atom_record(self, serial, atom_name, res_name, chain_id, res_seq, coords, occupancy, bfactor, element):
        """Format an ATOM record according to PDB specification"""
        
        return (f"ATOM  {serial:5d} {atom_name:<4s} {res_name:>3s} {chain_id:1s}{res_seq:4d}    "
                f"{coords[0]:8.3f}{coords[1]:8.3f}{coords[2]:8.3f}{occupancy:6.2f}{bfactor:6.2f}          {element:>2s}")
    
    def _generate_styling_js(self, representation, color_scheme, show_surface, show_labels):
        """Generate JavaScript for applying molecular styling"""
        
        styling_js = []
        
        # Base representation
        if representation == 'cartoon':
            styling_js.append("viewer.setStyle({}, {cartoon: {color: 'spectrum'}});")
        elif representation == 'stick':
            styling_js.append("viewer.setStyle({}, {stick: {radius: 0.1}});")
        elif representation == 'sphere':
            styling_js.append("viewer.setStyle({}, {sphere: {radius: 0.3}});")
        elif representation == 'surface':
            styling_js.append("viewer.addSurface($3Dmol.VDW, {opacity: 0.8, color: 'white'});")
        
        # Color scheme
        if color_scheme == 'chain':
            chain_colors = ['red', 'blue', 'green', 'orange', 'purple', 'yellow']
            for i, color in enumerate(chain_colors):
                styling_js.append(f"viewer.setStyle({{chain: '{chr(65+i)}'}}, {{cartoon: {{color: '{color}'}}}});")
        
        elif color_scheme == 'bfactor':
            styling_js.append("viewer.setStyle({}, {cartoon: {colorscheme: 'RdYlBu', prop: 'b'}});")
        
        elif color_scheme == 'secondary_structure':
            styling_js.append("""
                viewer.setStyle({ss: 'h'}, {cartoon: {color: 'red'}});
                viewer.setStyle({ss: 's'}, {cartoon: {color: 'blue'}});
                viewer.setStyle({ss: 'c'}, {cartoon: {color: 'gray'}});
            """)
        
        # Surface
        if show_surface:
            styling_js.append("viewer.addSurface($3Dmol.VDW, {opacity: 0.6, color: 'white'});")
        
        # Labels
        if show_labels:
            styling_js.append("""
                viewer.addResLabels({atom: 'CA'}, {
                    font: 'Arial',
                    fontSize: 12,
                    showBackground: false,
                    alignment: 'center'
                });
            """)
        
        return '\n'.join(styling_js)
    
    def _create_error_html(self, error_message: str) -> str:
        """Create HTML for displaying error messages"""
        
        return f"""
        <!DOCTYPE html>
        <html>
        <head>
            <style>
                .error-container {{
                    width: 800px;
                    height: 600px;
                    display: flex;
                    align-items: center;
                    justify-content: center;
                    border: 1px solid #ccc;
                    border-radius: 5px;
                    background-color: #f8f8f8;
                    margin: 0 auto;
                }}
                .error-message {{
                    text-align: center;
                    color: #666;
                    padding: 20px;
                }}
            </style>
        </head>
        <body>
            <div class="error-container">
                <div class="error-message">
                    <h3>Visualization Error</h3>
                    <p>{error_message}</p>
                    <p>Please check your PDB file and try again.</p>
                </div>
            </div>
        </body>
        </html>
        """
    
    def create_static_plot(self, pdb_data: Dict[str, Any], plot_type: str = 'structure') -> Optional[str]:
        """
        Create static molecular plots using matplotlib
        
        Args:
            pdb_data: Parsed PDB structure data
            plot_type: Type of plot to create
            
        Returns:
            Base64 encoded image string or None
        """
        
        try:
            import matplotlib.pyplot as plt
            from mpl_toolkits.mplot3d import Axes3D
            import io
            import base64
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return None
            
            # Extract CA coordinates for plotting
            ca_coords = []
            chain_ids = []
            
            for atom in atoms:
                if atom['atom_name'] == 'CA':
                    ca_coords.append(atom['coordinates'])
                    chain_ids.append(atom['chain_id'])
            
            if not ca_coords:
                return None
            
            ca_coords = np.array(ca_coords)
            
            # Create 3D plot
            fig = plt.figure(figsize=(10, 8))
            ax = fig.add_subplot(111, projection='3d')
            
            # Color by chain
            unique_chains = list(set(chain_ids))
            colors = plt.cm.Set1(np.linspace(0, 1, len(unique_chains)))
            
            for i, chain in enumerate(unique_chains):
                chain_coords = ca_coords[[j for j, c in enumerate(chain_ids) if c == chain]]
                ax.plot(chain_coords[:, 0], chain_coords[:, 1], chain_coords[:, 2], 
                       'o-', color=colors[i], label=f'Chain {chain}', markersize=2, linewidth=1)
            
            ax.set_xlabel('X (Å)')
            ax.set_ylabel('Y (Å)')
            ax.set_zlabel('Z (Å)')
            ax.set_title(f"Protein Structure - {pdb_data.get('structure_id', 'Unknown')}")
            ax.legend()
            
            # Convert to base64
            buffer = io.BytesIO()
            plt.savefig(buffer, format='png', dpi=150, bbox_inches='tight')
            buffer.seek(0)
            image_base64 = base64.b64encode(buffer.getvalue()).decode()
            plt.close()
            
            return image_base64
            
        except Exception as e:
            logger.error(f"Error creating static plot: {str(e)}")
            return None
