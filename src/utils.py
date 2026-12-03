"""
Utility functions for ProFA.
Contains helper functions for validation, logging, and data processing.
"""

import logging
import os
import re
from typing import Dict, List, Any, Tuple, Optional
import tempfile
from datetime import datetime

def setup_logging():
    """Setup logging configuration for the application"""
    
    # Create logs directory if it doesn't exist
    log_dir = "logs"
    if not os.path.exists(log_dir):
        os.makedirs(log_dir)
    
    # Configure logging
    log_filename = os.path.join(log_dir, f"pdb_analysis_{datetime.now().strftime('%Y%m%d')}.log")
    
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_filename),
            logging.StreamHandler()
        ]
    )
    
    # Set specific loggers
    logging.getLogger('matplotlib').setLevel(logging.WARNING)
    logging.getLogger('PIL').setLevel(logging.WARNING)

def validate_pdb_file(pdb_content: str) -> Dict[str, Any]:
    """
    Validate PDB file format and content
    
    Args:
        pdb_content: Raw PDB file content as string
        
    Returns:
        Dictionary containing validation results
    """
    
    validation_result = {
        'valid': False,
        'errors': [],
        'warnings': [],
        'statistics': {}
    }
    
    try:
        lines = pdb_content.strip().split('\n')
        
        if not lines:
            validation_result['errors'].append("Empty file")
            return validation_result
        
        # Check for required records
        has_atom_records = False
        has_header = False
        header_line = None
        atom_count = 0
        residue_count = 0
        chain_count = 0
        chains = set()
        
        # Line-by-line validation
        for line_num, line in enumerate(lines, 1):
            # Check line length (PDB format should not exceed 80 characters)
            if len(line) > 80:
                validation_result['warnings'].append(f"Line {line_num}: Exceeds 80 characters")
            
            # Check record types
            if line.startswith('HEADER'):
                has_header = True
                header_line = line
                
                # Validate header format
                if not validate_header_line(line):
                    validation_result['warnings'].append(f"Line {line_num}: Invalid HEADER format")
            
            elif line.startswith('ATOM  ') or line.startswith('HETATM'):
                if line.startswith('ATOM  '):
                    has_atom_records = True
                atom_count += 1
                
                # Validate ATOM record
                atom_validation = validate_atom_record(line, line_num)
                if not atom_validation['valid']:
                    validation_result['errors'].extend(atom_validation['errors'])
                
                # Extract chain information
                if len(line) > 21:
                    chain_id = line[21]
                    chains.add(chain_id)
            
            elif line.startswith('TER   '):
                residue_count += 1
        
        # Check essential requirements
        if not has_atom_records:
            validation_result['errors'].append("No ATOM records found")
        
        if not has_header:
            validation_result['warnings'].append("No HEADER record found")
        
        # Check for reasonable atom count
        if atom_count < 10:
            validation_result['warnings'].append("Very few atoms found - possible truncated file")
        
        # Statistics
        validation_result['statistics'] = {
            'total_lines': len(lines),
            'atom_records': atom_count,
            'unique_chains': len(chains),
            'chain_ids': list(chains)
        }
        
        # Final validation decision
        if not validation_result['errors']:
            validation_result['valid'] = True
        
        return validation_result
        
    except Exception as e:
        validation_result['errors'].append(f"Validation error: {str(e)}")
        return validation_result

def validate_header_line(header_line: str) -> bool:
    """Validate HEADER record format"""
    
    try:
        # HEADER record should be at least 62 characters
        if len(header_line) < 62:
            return False
        
        # Check date format (positions 50-59)
        date_part = header_line[50:59]
        date_pattern = r'\d{2}-[A-Z]{3}-\d{2}'
        
        if not re.match(date_pattern, date_part):
            return False
        
        # Check PDB ID format (positions 62-66)
        if len(header_line) >= 66:
            pdb_id = header_line[62:66]
            if not re.match(r'^[0-9][A-Z0-9]{3}$', pdb_id):
                return False
        
        return True
        
    except Exception:
        return False

def validate_atom_record(atom_line: str, line_number: int) -> Dict[str, Any]:
    """Validate ATOM/HETATM record format"""
    
    result = {'valid': True, 'errors': []}
    
    try:
        # Check minimum length
        if len(atom_line) < 54:
            result['valid'] = False
            result['errors'].append(f"Line {line_number}: ATOM record too short")
            return result
        
        # Validate atom serial number (columns 7-11)
        try:
            serial = int(atom_line[6:11].strip())
            if serial <= 0:
                result['errors'].append(f"Line {line_number}: Invalid atom serial number")
        except ValueError:
            result['errors'].append(f"Line {line_number}: Non-numeric atom serial number")
        
        # Validate coordinates (columns 31-54)
        try:
            x = float(atom_line[30:38].strip())
            y = float(atom_line[38:46].strip())
            z = float(atom_line[46:54].strip())
            
            # Check for reasonable coordinate values
            if abs(x) > 999 or abs(y) > 999 or abs(z) > 999:
                result['errors'].append(f"Line {line_number}: Unreasonable coordinate values")
                
        except ValueError:
            result['errors'].append(f"Line {line_number}: Invalid coordinate format")
        
        # Validate occupancy and B-factor if present (blank fields are allowed)
        occupancy_field = atom_line[54:60].strip()
        if occupancy_field:
            try:
                occupancy = float(occupancy_field)
                if occupancy < 0 or occupancy > 1:
                    result['errors'].append(f"Line {line_number}: Invalid occupancy value")
            except ValueError:
                result['errors'].append(f"Line {line_number}: Invalid occupancy format")
        
        bfactor_field = atom_line[60:66].strip()
        if bfactor_field:
            try:
                bfactor = float(bfactor_field)
                if bfactor < 0:
                    result['errors'].append(f"Line {line_number}: Negative B-factor")
            except ValueError:
                result['errors'].append(f"Line {line_number}: Invalid B-factor format")
        
        # Validate residue name (columns 18-20)
        residue_name = atom_line[17:20].strip()
        if not residue_name:
            result['errors'].append(f"Line {line_number}: Missing residue name")
        
        if result['errors']:
            result['valid'] = False
        
        return result
        
    except Exception as e:
        result['valid'] = False
        result['errors'].append(f"Line {line_number}: Validation error: {str(e)}")
        return result

def calculate_statistics(data: List[float]) -> Dict[str, float]:
    """Calculate basic statistics for a dataset"""
    
    if not data:
        return {}
    
    import numpy as np
    
    data_array = np.array(data)
    
    statistics = {
        'count': len(data),
        'mean': float(np.mean(data_array)),
        'median': float(np.median(data_array)),
        'std': float(np.std(data_array)),
        'min': float(np.min(data_array)),
        'max': float(np.max(data_array)),
        'q25': float(np.percentile(data_array, 25)),
        'q75': float(np.percentile(data_array, 75))
    }
    
    return statistics

def calculate_confidence_interval(data: List[float], confidence: float = 0.95) -> Tuple[float, float]:
    """Calculate confidence interval for dataset"""
    
    if not data:
        return (0.0, 0.0)
    
    try:
        import numpy as np
        from scipy import stats
        
        data_array = np.array(data)
        n = len(data_array)
        mean = np.mean(data_array)
        std_err = stats.sem(data_array)
        
        # Calculate t-value for given confidence level
        alpha = 1 - confidence
        t_val = stats.t.ppf(1 - alpha/2, n - 1)
        
        margin_error = t_val * std_err
        
        return (mean - margin_error, mean + margin_error)
        
    except Exception:
        # Fallback to simple estimation
        import numpy as np
        data_array = np.array(data)
        mean = np.mean(data_array)
        std = np.std(data_array)
        margin = 1.96 * std / np.sqrt(len(data_array))  # Approximate 95% CI
        
        return (mean - margin, mean + margin)

def format_scientific_notation(value: float, precision: int = 3) -> str:
    """Format number in scientific notation"""
    
    if value == 0:
        return "0.000"
    
    try:
        return f"{value:.{precision}e}"
    except:
        return str(value)

def clean_protein_sequence(sequence: str) -> str:
    """Clean and validate protein sequence"""
    
    # Remove whitespace and convert to uppercase
    cleaned = ''.join(sequence.split()).upper()
    
    # Remove non-amino acid characters (keep only standard 20 + X for unknown)
    valid_chars = set('ACDEFGHIKLMNPQRSTVWYX')
    cleaned = ''.join(char for char in cleaned if char in valid_chars)
    
    return cleaned

def parse_pdb_date(date_string: str) -> Optional[datetime]:
    """Parse PDB date format (DD-MMM-YY)"""
    
    try:
        # PDB uses 2-digit years, need to handle century
        date_obj = datetime.strptime(date_string, '%d-%b-%y')
        
        # Adjust century (assume dates after 2050 are from 1900s)
        if date_obj.year > 2050:
            date_obj = date_obj.replace(year=date_obj.year - 100)
        
        return date_obj
        
    except ValueError:
        return None

def create_temporary_file(content: str, suffix: str = '.pdb') -> str:
    """Create temporary file with given content"""
    
    try:
        with tempfile.NamedTemporaryFile(mode='w', suffix=suffix, delete=False) as tmp_file:
            tmp_file.write(content)
            return tmp_file.name
    except Exception as e:
        raise Exception(f"Failed to create temporary file: {str(e)}")

def cleanup_temporary_file(file_path: str):
    """Safely remove temporary file"""
    
    try:
        if os.path.exists(file_path):
            os.unlink(file_path)
    except Exception:
        pass  # Ignore cleanup errors

def format_citation(authors: List[str], title: str, journal: str, year: int, 
                   volume: str = "", pages: str = "", doi: str = "") -> str:
    """Format academic citation"""
    
    # Format authors
    if len(authors) == 1:
        author_str = authors[0]
    elif len(authors) == 2:
        author_str = f"{authors[0]} and {authors[1]}"
    else:
        author_str = f"{authors[0]} et al."
    
    # Build citation
    citation_parts = [
        author_str,
        f'"{title}"',
        journal,
        str(year)
    ]
    
    if volume:
        citation_parts.append(f"vol. {volume}")
    
    if pages:
        citation_parts.append(f"pp. {pages}")
    
    if doi:
        citation_parts.append(f"DOI: {doi}")
    
    return ", ".join(citation_parts) + "."

def validate_chain_id(chain_id: str) -> bool:
    """Validate PDB chain identifier"""
    
    # Chain ID should be a single character (A-Z, 0-9, or space)
    if len(chain_id) != 1:
        return False
    
    return chain_id.isalnum() or chain_id == ' '

def estimate_memory_usage(pdb_data: Dict[str, Any]) -> Dict[str, int]:
    """Estimate memory usage for PDB data"""
    
    import sys
    
    usage = {
        'total_bytes': 0,
        'coordinates_bytes': 0,
        'atoms_count': 0,
        'estimated_mb': 0
    }
    
    try:
        # Count atoms
        coordinates = pdb_data.get('coordinates', {})
        atoms = coordinates.get('atoms', [])
        usage['atoms_count'] = len(atoms)
        
        # Estimate memory for coordinates (rough calculation)
        # Each atom: ~200 bytes (coordinates, metadata, etc.)
        usage['coordinates_bytes'] = len(atoms) * 200
        
        # Total data size estimation
        usage['total_bytes'] = sys.getsizeof(str(pdb_data))
        usage['estimated_mb'] = usage['total_bytes'] // (1024 * 1024)
        
        return usage
        
    except Exception:
        return usage

def sanitize_filename(filename: str) -> str:
    """Sanitize filename for safe file operations"""
    
    # Remove or replace unsafe characters
    unsafe_chars = '<>:"/\\|?*'
    sanitized = filename
    
    for char in unsafe_chars:
        sanitized = sanitized.replace(char, '_')
    
    # Remove leading/trailing spaces and dots
    sanitized = sanitized.strip(' .')
    
    # Limit length
    if len(sanitized) > 100:
        sanitized = sanitized[:100]
    
    # Ensure not empty
    if not sanitized:
        sanitized = 'unnamed_file'
    
    return sanitized
