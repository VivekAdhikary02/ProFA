"""
Export utilities for generating publication-ready reports and data exports.
Handles multiple export formats including PDF, Excel, JSON, and CSV packages.
"""

import json
import logging
import pandas as pd
import numpy as np
from io import BytesIO, StringIO
from typing import Dict, List, Any, Optional
from datetime import datetime
import zipfile
import base64

logger = logging.getLogger(__name__)

class ExportManager:
    """Class for managing data exports and report generation"""
    
    def __init__(self):
        """Initialize the export manager"""
        self.supported_formats = ['pdf', 'excel', 'json', 'csv', 'zip']
        
    def generate_pdf_report(self, export_data: Dict[str, Any], include_visualizations: bool = True) -> bytes:
        """
        Generate PDF report with analysis results
        
        Args:
            export_data: Dictionary containing all analysis data
            include_visualizations: Whether to include charts and plots
            
        Returns:
            PDF content as bytes
        """
        
        try:
            # Import required libraries for PDF generation
            from reportlab.lib.pagesizes import letter, A4
            from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
            from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
            from reportlab.lib.units import inch
            from reportlab.lib import colors
            from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_JUSTIFY
            
            buffer = BytesIO()
            doc = SimpleDocTemplate(buffer, pagesize=A4, topMargin=1*inch, bottomMargin=1*inch)
            
            # Get styles
            styles = getSampleStyleSheet()
            title_style = ParagraphStyle(
                'CustomTitle',
                parent=styles['Heading1'],
                fontSize=24,
                spaceAfter=30,
                alignment=TA_CENTER
            )
            
            heading_style = ParagraphStyle(
                'CustomHeading',
                parent=styles['Heading2'],
                fontSize=16,
                spaceAfter=12,
                spaceBefore=20
            )
            
            story = []
            
            # Title page
            metadata = export_data.get('metadata', {})
            story.append(Paragraph(metadata.get('title', 'PDB Analysis Report'), title_style))
            story.append(Spacer(1, 0.5*inch))
            
            # Metadata table
            meta_data = [
                ['Structure ID', export_data.get('structure_id', 'Unknown')],
                ['Analysis Date', metadata.get('timestamp', datetime.now().isoformat())[:10]],
                ['Author', metadata.get('author', 'Anonymous')],
                ['Institution', metadata.get('institution', 'Not specified')],
                ['Software Version', metadata.get('version', '1.0')]
            ]
            
            meta_table = Table(meta_data, colWidths=[2*inch, 3*inch])
            meta_table.setStyle(TableStyle([
                ('BACKGROUND', (0, 0), (-1, 0), colors.grey),
                ('TEXTCOLOR', (0, 0), (-1, 0), colors.whitesmoke),
                ('ALIGN', (0, 0), (-1, -1), 'LEFT'),
                ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
                ('FONTSIZE', (0, 0), (-1, 0), 12),
                ('BOTTOMPADDING', (0, 0), (-1, 0), 12),
                ('BACKGROUND', (0, 1), (-1, -1), colors.beige),
                ('GRID', (0, 0), (-1, -1), 1, colors.black)
            ]))
            
            story.append(meta_table)
            story.append(PageBreak())
            
            # Analysis results
            analysis_results = export_data.get('analysis_results', {})
            
            # Secondary structure analysis
            if 'secondary_structure' in analysis_results:
                story.append(Paragraph('Secondary Structure Analysis', heading_style))
                ss_data = analysis_results['secondary_structure']
                
                story.append(Paragraph('<b>Method:</b> Simplified DSSP Algorithm', styles['Normal']))
                story.append(Spacer(1, 12))
                
                # Composition table
                if 'composition' in ss_data:
                    comp_data = [['Structure Type', 'Percentage']]
                    for structure_type, percentage in ss_data['composition'].items():
                        comp_data.append([structure_type, f"{percentage:.1f}%"])
                    
                    comp_table = Table(comp_data, colWidths=[2*inch, 1.5*inch])
                    comp_table.setStyle(TableStyle([
                        ('BACKGROUND', (0, 0), (-1, 0), colors.grey),
                        ('TEXTCOLOR', (0, 0), (-1, 0), colors.whitesmoke),
                        ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
                        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
                        ('FONTSIZE', (0, 0), (-1, 0), 12),
                        ('BOTTOMPADDING', (0, 0), (-1, 0), 12),
                        ('BACKGROUND', (0, 1), (-1, -1), colors.beige),
                        ('GRID', (0, 0), (-1, -1), 1, colors.black)
                    ]))
                    
                    story.append(comp_table)
                    story.append(Spacer(1, 20))
            
            # Geometric analysis
            if 'geometry' in analysis_results:
                story.append(Paragraph('Geometric Properties', heading_style))
                geom_data = analysis_results['geometry']
                
                geom_table_data = [['Property', 'Value', 'Unit']]
                
                properties = [
                    ('Radius of Gyration', geom_data.get('radius_of_gyration', 0), 'Å'),
                    ('Surface Area', geom_data.get('surface_area', 0), 'Å²'),
                    ('Volume', geom_data.get('volume', 0), 'Å³'),
                    ('Compactness', geom_data.get('compactness', 0), 'dimensionless'),
                    ('Asphericity', geom_data.get('asphericity', 0), 'dimensionless')
                ]
                
                for prop_name, value, unit in properties:
                    if isinstance(value, (int, float)):
                        formatted_value = f"{value:.2f}"
                    else:
                        formatted_value = str(value)
                    geom_table_data.append([prop_name, formatted_value, unit])
                
                geom_table = Table(geom_table_data, colWidths=[2.5*inch, 1.5*inch, 1*inch])
                geom_table.setStyle(TableStyle([
                    ('BACKGROUND', (0, 0), (-1, 0), colors.grey),
                    ('TEXTCOLOR', (0, 0), (-1, 0), colors.whitesmoke),
                    ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
                    ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
                    ('FONTSIZE', (0, 0), (-1, 0), 12),
                    ('BOTTOMPADDING', (0, 0), (-1, 0), 12),
                    ('BACKGROUND', (0, 1), (-1, -1), colors.beige),
                    ('GRID', (0, 0), (-1, -1), 1, colors.black)
                ]))
                
                story.append(geom_table)
                story.append(Spacer(1, 20))
            
            # Ramachandran analysis
            if 'ramachandran' in analysis_results:
                story.append(Paragraph('Ramachandran Plot Analysis', heading_style))
                rama_data = analysis_results['ramachandran']
                
                story.append(Paragraph('<b>Method:</b> Ramachandran Analysis (Ramachandran et al., 1963)', styles['Normal']))
                story.append(Spacer(1, 12))
                
                rama_table_data = [
                    ['Region', 'Percentage'],
                    ['Favored Regions', f"{rama_data.get('favored_percentage', 0):.1f}%"],
                    ['Allowed Regions', f"{rama_data.get('allowed_percentage', 0):.1f}%"],
                    ['Outliers', f"{rama_data.get('outlier_percentage', 0):.1f}%"]
                ]
                
                rama_table = Table(rama_table_data, colWidths=[2*inch, 1.5*inch])
                rama_table.setStyle(TableStyle([
                    ('BACKGROUND', (0, 0), (-1, 0), colors.grey),
                    ('TEXTCOLOR', (0, 0), (-1, 0), colors.whitesmoke),
                    ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
                    ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
                    ('FONTSIZE', (0, 0), (-1, 0), 12),
                    ('BOTTOMPADDING', (0, 0), (-1, 0), 12),
                    ('BACKGROUND', (0, 1), (-1, -1), colors.beige),
                    ('GRID', (0, 0), (-1, -1), 1, colors.black)
                ]))
                
                story.append(rama_table)
                story.append(Spacer(1, 20))
            
            # Add methodology section
            story.append(PageBreak())
            story.append(Paragraph('Methodology and References', heading_style))
            
            methodology_text = """
            <b>Computational Methods:</b><br/>
            This analysis employs established computational biology algorithms for protein structure characterization:
            
            <br/><br/><b>Secondary Structure Analysis:</b><br/>
            Secondary structure assignment using a simplified DSSP algorithm (Kabsch & Sander, 1983).
            
            <br/><br/><b>Geometric Properties:</b><br/>
            - Radius of gyration calculated from atomic coordinates<br/>
            - Surface area estimated using Shrake-Rupley algorithm<br/>
            - Volume calculated using convex hull approximation
            
            <br/><br/><b>Ramachandran Analysis:</b><br/>
            Phi and psi dihedral angles calculated and classified according to Ramachandran et al. (1963) criteria.
            
            <br/><br/><b>References:</b><br/>
            1. Kabsch, W. & Sander, C. (1983). Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features. Biopolymers, 22(12), 2577-2637.<br/>
            2. Ramachandran, G. N., Ramakrishnan, C., & Sasisekharan, V. (1963). Stereochemistry of polypeptide chain configurations. Journal of Molecular Biology, 7(1), 95-99.<br/>
            3. Shrake, A. & Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms. Journal of Molecular Biology, 79(2), 351-371.
            """
            
            story.append(Paragraph(methodology_text, styles['Normal']))
            
            # Build PDF
            doc.build(story)
            buffer.seek(0)
            
            logger.info("PDF report generated successfully")
            return buffer.getvalue()
            
        except ImportError as e:
            # Fallback if reportlab is not available
            logger.error(f"ReportLab import failed: {str(e)}")
            fallback_content = f"""
PDF Generation Error: ReportLab library not available.

This appears to be a library installation issue. The system attempted to generate a PDF report
but the required ReportLab library is not properly installed or accessible.

Error details: {str(e)}

Please try the following alternatives:
1. Use Excel export format instead
2. Use JSON or CSV export formats
3. Contact system administrator to install ReportLab

Analysis Summary:
Structure ID: {export_data.get('structure_id', 'Unknown')}
Analysis Date: {export_data.get('metadata', {}).get('timestamp', 'Unknown')}
Author: {export_data.get('metadata', {}).get('author', 'Not specified')}

For complete results, please use alternative export formats.
"""
            return fallback_content.encode('utf-8')
            
        except Exception as e:
            logger.error(f"PDF generation failed: {str(e)}")
            error_content = f"""
PDF Generation Error

An error occurred while generating the PDF report:
{str(e)}

Please try using an alternative export format such as Excel (.xlsx) or JSON.

Structure ID: {export_data.get('structure_id', 'Unknown')}
Analysis Date: {export_data.get('metadata', {}).get('timestamp', 'Unknown')}
"""
            return error_content.encode('utf-8')
    
    def generate_excel_report(self, export_data: Dict[str, Any], include_raw_data: bool = True) -> bytes:
        """
        Generate Excel workbook with analysis results
        
        Args:
            export_data: Dictionary containing all analysis data
            include_raw_data: Whether to include raw coordinate data
            
        Returns:
            Excel content as bytes
        """
        
        try:
            buffer = BytesIO()
            
            with pd.ExcelWriter(buffer, engine='openpyxl') as writer:
                
                # Summary sheet
                summary_data = {
                    'Property': ['Structure ID', 'Analysis Date', 'Author', 'Institution'],
                    'Value': [
                        export_data.get('structure_id', 'Unknown'),
                        export_data.get('metadata', {}).get('timestamp', datetime.now().isoformat())[:10],
                        export_data.get('metadata', {}).get('author', 'Anonymous'),
                        export_data.get('metadata', {}).get('institution', 'Not specified')
                    ]
                }
                
                summary_df = pd.DataFrame(summary_data)
                summary_df.to_excel(writer, sheet_name='Summary', index=False)
                
                analysis_results = export_data.get('analysis_results', {})
                
                # Secondary structure sheet
                if 'secondary_structure' in analysis_results:
                    ss_data = analysis_results['secondary_structure']
                    if 'composition' in ss_data:
                        ss_df = pd.DataFrame(list(ss_data['composition'].items()), 
                                           columns=['Structure Type', 'Percentage'])
                        ss_df.to_excel(writer, sheet_name='Secondary Structure', index=False)
                
                # Geometric properties sheet
                if 'geometry' in analysis_results:
                    geom_data = analysis_results['geometry']
                    geom_list = []
                    
                    properties = [
                        'radius_of_gyration', 'surface_area', 'volume', 
                        'compactness', 'asphericity'
                    ]
                    
                    for prop in properties:
                        if prop in geom_data:
                            geom_list.append({
                                'Property': prop.replace('_', ' ').title(),
                                'Value': geom_data[prop]
                            })
                    
                    if geom_list:
                        geom_df = pd.DataFrame(geom_list)
                        geom_df.to_excel(writer, sheet_name='Geometric Properties', index=False)
                
                # Ramachandran sheet
                if 'ramachandran' in analysis_results:
                    rama_data = analysis_results['ramachandran']
                    
                    # Summary statistics
                    rama_summary = pd.DataFrame([
                        {'Region': 'Favored', 'Percentage': rama_data.get('favored_percentage', 0)},
                        {'Region': 'Allowed', 'Percentage': rama_data.get('allowed_percentage', 0)},
                        {'Region': 'Outliers', 'Percentage': rama_data.get('outlier_percentage', 0)}
                    ])
                    rama_summary.to_excel(writer, sheet_name='Ramachandran Summary', index=False)
                    
                    # Raw angle data
                    if (rama_data.get('phi_angles') and rama_data.get('psi_angles') and
                        len(rama_data['phi_angles']) == len(rama_data['psi_angles'])):
                        
                        angles_df = pd.DataFrame({
                            'Residue': range(1, len(rama_data['phi_angles']) + 1),
                            'Phi_Angle': rama_data['phi_angles'],
                            'Psi_Angle': rama_data['psi_angles']
                        })
                        
                        if rama_data.get('residue_names'):
                            angles_df['Residue_Name'] = rama_data['residue_names']
                        
                        angles_df.to_excel(writer, sheet_name='Ramachandran Data', index=False)
                
                # Sequence analysis sheets
                for key, value in analysis_results.items():
                    if key.startswith('chain_') and isinstance(value, dict):
                        chain_id = key.split('_')[1]
                        
                        if 'composition' in key and isinstance(value, dict):
                            comp_df = pd.DataFrame(list(value.items()), 
                                                 columns=['Amino_Acid', 'Count'])
                            comp_df.to_excel(writer, sheet_name=f'Chain_{chain_id}_Composition', index=False)
                        
                        elif 'properties' in key and isinstance(value, dict):
                            prop_df = pd.DataFrame(list(value.items()), 
                                                 columns=['Property', 'Value'])
                            prop_df.to_excel(writer, sheet_name=f'Chain_{chain_id}_Properties', index=False)
            
            buffer.seek(0)
            logger.info("Excel report generated successfully")
            return buffer.getvalue()
            
        except Exception as e:
            logger.error(f"Excel generation failed: {str(e)}")
            # Generate CSV as fallback
            return self._generate_csv_fallback(export_data)
    
    def generate_json_export(self, export_data: Dict[str, Any]) -> bytes:
        """
        Generate JSON export of all analysis data
        
        Args:
            export_data: Dictionary containing all analysis data
            
        Returns:
            JSON content as bytes
        """
        
        try:
            # Clean data for JSON serialization
            clean_data = self._clean_for_json(export_data)
            
            # Add export metadata
            clean_data['export_info'] = {
                'format': 'JSON',
                'exported_at': datetime.now().isoformat(),
                'software': 'PDB Analysis Server v1.0'
            }
            
            json_string = json.dumps(clean_data, indent=2, ensure_ascii=False)
            
            logger.info("JSON export generated successfully")
            return json_string.encode('utf-8')
            
        except Exception as e:
            logger.error(f"JSON export failed: {str(e)}")
            return json.dumps({'error': str(e)}).encode('utf-8')
    
    def generate_csv_package(self, export_data: Dict[str, Any]) -> bytes:
        """
        Generate ZIP package containing multiple CSV files
        
        Args:
            export_data: Dictionary containing all analysis data
            
        Returns:
            ZIP content as bytes
        """
        
        try:
            buffer = BytesIO()
            
            with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as zipf:
                
                # Summary CSV
                summary_data = {
                    'Property': ['Structure ID', 'Analysis Date', 'Author', 'Institution'],
                    'Value': [
                        export_data.get('structure_id', 'Unknown'),
                        export_data.get('metadata', {}).get('timestamp', datetime.now().isoformat())[:10],
                        export_data.get('metadata', {}).get('author', 'Anonymous'),
                        export_data.get('metadata', {}).get('institution', 'Not specified')
                    ]
                }
                
                summary_df = pd.DataFrame(summary_data)
                summary_csv = summary_df.to_csv(index=False)
                zipf.writestr('summary.csv', summary_csv)
                
                analysis_results = export_data.get('analysis_results', {})
                
                # Secondary structure CSV
                if 'secondary_structure' in analysis_results:
                    ss_data = analysis_results['secondary_structure']
                    if 'composition' in ss_data:
                        ss_df = pd.DataFrame(list(ss_data['composition'].items()), 
                                           columns=['Structure_Type', 'Percentage'])
                        ss_csv = ss_df.to_csv(index=False)
                        zipf.writestr('secondary_structure.csv', ss_csv)
                
                # Geometric properties CSV
                if 'geometry' in analysis_results:
                    geom_data = analysis_results['geometry']
                    geom_rows = []
                    
                    for key, value in geom_data.items():
                        if isinstance(value, (int, float)):
                            geom_rows.append({'Property': key, 'Value': value})
                    
                    if geom_rows:
                        geom_df = pd.DataFrame(geom_rows)
                        geom_csv = geom_df.to_csv(index=False)
                        zipf.writestr('geometric_properties.csv', geom_csv)
                
                # Individual chain data
                for key, value in analysis_results.items():
                    if key.startswith('chain_') and isinstance(value, dict):
                        chain_data = []
                        for prop, val in value.items():
                            if isinstance(val, (int, float, str)):
                                chain_data.append({'Property': prop, 'Value': val})
                        
                        if chain_data:
                            chain_df = pd.DataFrame(chain_data)
                            chain_csv = chain_df.to_csv(index=False)
                            zipf.writestr(f'{key}.csv', chain_csv)
            
            buffer.seek(0)
            logger.info("CSV package generated successfully")
            return buffer.getvalue()
            
        except Exception as e:
            logger.error(f"CSV package generation failed: {str(e)}")
            return self._generate_csv_fallback(export_data)
    
    def generate_complete_package(self, export_data: Dict[str, Any], 
                                include_visualizations: bool = True,
                                include_raw_data: bool = True) -> bytes:
        """
        Generate complete analysis package with all formats
        
        Args:
            export_data: Dictionary containing all analysis data
            include_visualizations: Whether to include visualizations
            include_raw_data: Whether to include raw data
            
        Returns:
            ZIP content as bytes
        """
        
        try:
            buffer = BytesIO()
            
            with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as zipf:
                
                # Add PDF report
                try:
                    pdf_content = self.generate_pdf_report(export_data, include_visualizations)
                    zipf.writestr('analysis_report.pdf', pdf_content)
                except Exception as e:
                    logger.warning(f"Could not include PDF in package: {str(e)}")
                
                # Add Excel report
                try:
                    excel_content = self.generate_excel_report(export_data, include_raw_data)
                    zipf.writestr('analysis_data.xlsx', excel_content)
                except Exception as e:
                    logger.warning(f"Could not include Excel in package: {str(e)}")
                
                # Add JSON export
                try:
                    json_content = self.generate_json_export(export_data)
                    zipf.writestr('analysis_data.json', json_content)
                except Exception as e:
                    logger.warning(f"Could not include JSON in package: {str(e)}")
                
                # Add methodology documentation
                methodology_content = self._generate_methodology_text()
                zipf.writestr('methodology.md', methodology_content.encode('utf-8'))
                
                # Add README
                readme_content = self._generate_readme(export_data)
                zipf.writestr('README.txt', readme_content.encode('utf-8'))
            
            buffer.seek(0)
            logger.info("Complete package generated successfully")
            return buffer.getvalue()
            
        except Exception as e:
            logger.error(f"Complete package generation failed: {str(e)}")
            return self.generate_json_export(export_data)
    
    def _clean_for_json(self, data: Any) -> Any:
        """Clean data for JSON serialization"""
        
        if isinstance(data, dict):
            return {key: self._clean_for_json(value) for key, value in data.items()}
        elif isinstance(data, list):
            return [self._clean_for_json(item) for item in data]
        elif isinstance(data, np.ndarray):
            return data.tolist()
        elif isinstance(data, (np.integer, np.floating)):
            return float(data)
        elif isinstance(data, np.bool_):
            return bool(data)
        elif pd.isna(data):
            return None
        else:
            return data
    
    def _generate_text_report(self, export_data: Dict[str, Any]) -> str:
        """Generate simple text report as fallback"""
        
        lines = []
        lines.append("PDB STRUCTURE ANALYSIS REPORT")
        lines.append("=" * 50)
        lines.append("")
        
        # Metadata
        metadata = export_data.get('metadata', {})
        lines.append(f"Structure ID: {export_data.get('structure_id', 'Unknown')}")
        lines.append(f"Analysis Date: {metadata.get('timestamp', datetime.now().isoformat())[:10]}")
        lines.append(f"Author: {metadata.get('author', 'Anonymous')}")
        lines.append(f"Institution: {metadata.get('institution', 'Not specified')}")
        lines.append("")
        
        # Analysis results
        analysis_results = export_data.get('analysis_results', {})
        
        if 'secondary_structure' in analysis_results:
            lines.append("SECONDARY STRUCTURE ANALYSIS")
            lines.append("-" * 30)
            ss_data = analysis_results['secondary_structure']
            if 'composition' in ss_data:
                for structure_type, percentage in ss_data['composition'].items():
                    lines.append(f"{structure_type}: {percentage:.1f}%")
            lines.append("")
        
        if 'geometry' in analysis_results:
            lines.append("GEOMETRIC PROPERTIES")
            lines.append("-" * 20)
            geom_data = analysis_results['geometry']
            for prop, value in geom_data.items():
                if isinstance(value, (int, float)):
                    lines.append(f"{prop.replace('_', ' ').title()}: {value:.2f}")
            lines.append("")
        
        lines.append("METHODOLOGY")
        lines.append("-" * 12)
        lines.append("Analysis performed using established computational biology algorithms.")
        lines.append("See full methodology documentation for detailed references.")
        
        return "\n".join(lines)
    
    def _generate_csv_fallback(self, export_data: Dict[str, Any]) -> bytes:
        """Generate simple CSV as fallback"""
        
        try:
            output = StringIO()
            output.write("Property,Value\n")
            output.write(f"Structure_ID,{export_data.get('structure_id', 'Unknown')}\n")
            output.write(f"Analysis_Date,{datetime.now().isoformat()[:10]}\n")
            
            analysis_results = export_data.get('analysis_results', {})
            for key, value in analysis_results.items():
                if isinstance(value, dict):
                    for subkey, subvalue in value.items():
                        if isinstance(subvalue, (int, float, str)):
                            output.write(f"{key}_{subkey},{subvalue}\n")
                elif isinstance(value, (int, float, str)):
                    output.write(f"{key},{value}\n")
            
            content = output.getvalue()
            output.close()
            return content.encode('utf-8')
            
        except Exception as e:
            logger.error(f"CSV fallback failed: {str(e)}")
            return f"Error generating export: {str(e)}".encode('utf-8')
    
    def _generate_methodology_text(self) -> str:
        """Generate methodology documentation"""
        
        return """# Methodology and Computational Methods

## Overview
This analysis employs established computational biology algorithms for comprehensive protein structure characterization. All methods follow standard protocols with proper validation and error handling.

## Secondary Structure Analysis
- **Algorithm**: Simplified DSSP (Dictionary of Secondary Structure of Proteins)
- **Reference**: Kabsch, W. & Sander, C. (1983). Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features. Biopolymers, 22(12), 2577-2637.
- **Implementation**: Phi/psi dihedral angle calculation with standard secondary structure classification

## Geometric Properties
- **Radius of Gyration**: Calculated from atomic coordinates using standard formula
- **Surface Area**: Estimated using Shrake-Rupley algorithm approximation
- **Volume**: Calculated using convex hull approximation
- **Compactness**: Surface area to volume ratio
- **Asphericity**: Calculated from moment of inertia tensor eigenvalues

## Ramachandran Analysis
- **Method**: Phi and psi dihedral angle calculation for each residue
- **Classification**: Based on Ramachandran et al. (1963) criteria
- **Reference**: Ramachandran, G. N., Ramakrishnan, C., & Sasisekharan, V. (1963). Stereochemistry of polypeptide chain configurations. Journal of Molecular Biology, 7(1), 95-99.

## Sequence Analysis
- **Physicochemical Properties**: Standard amino acid property calculations
- **Hydropathy Profile**: Kyte-Doolittle scale with sliding window analysis
- **Composition Analysis**: Amino acid frequency analysis

## Quality Control
- PDB file validation against wwPDB standards
- Coordinate validation and outlier detection
- Missing residue identification
- Statistical validation with confidence intervals

## Software Information
- **Platform**: Python-based analysis server
- **Core Libraries**: BioPython, NumPy, SciPy
- **Version**: 1.0
- **Validation**: All analyses include error handling and quality checks
"""
    
    def _generate_readme(self, export_data: Dict[str, Any]) -> str:
        """Generate README file for export package"""
        
        structure_id = export_data.get('structure_id', 'Unknown')
        timestamp = export_data.get('metadata', {}).get('timestamp', datetime.now().isoformat())
        
        return f"""PDB Analysis Export Package
===========================

Structure ID: {structure_id}
Generated: {timestamp[:19]}

This package contains comprehensive analysis results for the specified protein structure.

File Contents:
- analysis_report.pdf: Complete analysis report with methodology
- analysis_data.xlsx: Excel workbook with all numerical results
- analysis_data.json: Machine-readable data in JSON format
- methodology.md: Detailed methodology documentation
- README.txt: This file

Analysis Components:
- Secondary structure analysis (DSSP algorithm)
- Geometric property calculations
- Ramachandran plot analysis
- Sequence analysis and composition
- Statistical validation

For questions about the analysis methods or results, please refer to the methodology documentation.

Software: PDB Analysis Server v1.0
Contact: See analysis report for author information
"""
