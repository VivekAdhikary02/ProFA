"""
PDB file analysis module for protein structure processing.
Handles PDB file parsing, validation, and data extraction.
"""

import re
import logging
from typing import Dict, List, Optional, Tuple, Any
from Bio.PDB import PDBParser
from Bio.PDB.PDBExceptions import PDBConstructionWarning
import warnings
import tempfile
import os

# Standard amino acid three-letter to one-letter codes
AA_THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

# Suppress BioPython warnings for cleaner output
warnings.simplefilter('ignore', PDBConstructionWarning)

logger = logging.getLogger(__name__)

class PDBAnalyzer:
    """Main class for PDB file analysis and processing"""
    
    def __init__(self):
        """Initialize the PDB analyzer"""
        self.parser = PDBParser(QUIET=True)
        self.structure = None
        self.model = None
        self.pdb_id = None
        
    def parse_pdb_content(self, pdb_content: str) -> Optional[Dict[str, Any]]:
        """
        Parse PDB file content and extract structural information
        
        Args:
            pdb_content (str): Raw PDB file content as string
            
        Returns:
            Dict containing parsed structure data or None if parsing fails
        """
        try:
            # Create temporary file for BioPython parsing
            with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp_file:
                tmp_file.write(pdb_content)
                tmp_file_path = tmp_file.name
            
            try:
                # Parse structure
                self.structure = self.parser.get_structure('structure', tmp_file_path)
                models = list(self.structure)
                if not models:
                    logger.error("No models found in PDB structure")
                    return None
                # Analyse the first model only; multi-model files (e.g. NMR
                # ensembles) would otherwise mix coordinates from different models
                self.model = models[0]
                
                # Extract basic information
                structure_data = self._extract_structure_info(pdb_content)
                
                # Extract chain information
                structure_data['chains'] = self._extract_chain_info()
                
                # Extract coordinate data
                structure_data['coordinates'] = self._extract_coordinates()
                
                # Calculate basic statistics
                structure_data.update(self._calculate_basic_stats())
                structure_data['model_count'] = len(models)
                
                logger.info(f"Successfully parsed PDB structure with {len(structure_data['chains'])} chains")
                
                return structure_data
                
            finally:
                # Clean up temporary file
                if os.path.exists(tmp_file_path):
                    os.unlink(tmp_file_path)
                    
        except Exception as e:
            logger.error(f"Error parsing PDB content: {str(e)}")
            return None
    
    def _extract_structure_info(self, pdb_content: str) -> Dict[str, Any]:
        """Extract header information from PDB content"""
        
        structure_data = {
            'structure_id': 'Unknown',
            'resolution': None,
            'experimental_method': 'Unknown',
            'deposition_date': None,
            'title': 'Unknown',
            'organism': 'Unknown'
        }
        
        lines = pdb_content.split('\n')
        
        for line in lines:
            # Extract structure ID
            if line.startswith('HEADER'):
                # Structure ID is typically in columns 62-66
                if len(line) >= 66:
                    structure_data['structure_id'] = line[62:66].strip() or 'Unknown'
                # Deposition date in columns 50-59
                if len(line) > 59:
                    structure_data['deposition_date'] = line[50:59].strip()
            
            # Extract title
            elif line.startswith('TITLE'):
                title_text = line[10:].strip()
                if structure_data['title'] == 'Unknown':
                    structure_data['title'] = title_text
                else:
                    structure_data['title'] += ' ' + title_text
            
            # Extract experimental method
            elif line.startswith('EXPDTA'):
                structure_data['experimental_method'] = line[10:].strip()
            
            # Extract resolution
            elif line.startswith('REMARK   2 RESOLUTION'):
                resolution_match = re.search(r'(\d+\.\d+)', line)
                if resolution_match:
                    structure_data['resolution'] = float(resolution_match.group(1))
            
            # Extract organism information
            elif line.startswith('SOURCE') and 'ORGANISM_SCIENTIFIC' in line:
                organism_match = re.search(r'ORGANISM_SCIENTIFIC:\s*([^;]+)', line)
                if organism_match:
                    structure_data['organism'] = organism_match.group(1).strip()
        
        return structure_data
    
    def _extract_chain_info(self) -> List[Dict[str, Any]]:
        """Extract information about chains that contain standard residues (first model only)"""
        
        chains_info = []
        
        if self.model is None:
            return chains_info
        
        for chain in self.model:
            residues = list(chain.get_residues())
            
            # Filter out hetero residues for protein chain analysis
            protein_residues = [res for res in residues if res.get_id()[0] == ' ']
            
            if not protein_residues:
                continue
            
            residue_numbers = [res.get_id()[1] for res in protein_residues]
            
            chain_info = {
                'chain_id': chain.get_id(),
                'length': len(protein_residues),
                'first_residue': min(residue_numbers),
                'last_residue': max(residue_numbers),
                'chain_type': self._determine_chain_type(protein_residues),
                'residue_names': [res.get_resname() for res in protein_residues],
                'sequence': self._extract_sequence(protein_residues)
            }
            
            chains_info.append(chain_info)
        
        return chains_info
    
    def _determine_chain_type(self, residues: List) -> str:
        """Determine if chain is protein, DNA, RNA, etc."""
        
        protein_residues = set(AA_THREE_TO_ONE.keys())
        nucleic_residues = {'A', 'T', 'G', 'C', 'U', 'DA', 'DT', 'DG', 'DC', 'DU'}
        
        residue_names = set(res.get_resname() for res in residues)
        
        protein_count = len(residue_names.intersection(protein_residues))
        nucleic_count = len(residue_names.intersection(nucleic_residues))
        
        if protein_count > nucleic_count:
            return 'Protein'
        elif nucleic_count > 0:
            return 'Nucleic Acid'
        else:
            return 'Unknown'
    
    def _extract_sequence(self, residues: List) -> str:
        """Extract amino acid sequence from residues (X for non-standard residue names)"""
        return ''.join(AA_THREE_TO_ONE.get(residue.get_resname(), 'X') for residue in residues)
    
    def _extract_coordinates(self) -> Dict[str, List]:
        """Extract atomic coordinates of the analysed model"""
        
        coordinates = {
            'atoms': [],
            'residues': [],
            'chains': []
        }
        
        if self.model is None:
            return coordinates
        
        for chain in self.model:
            chain_id = chain.get_id()
            
            for residue in chain:
                hetflag, res_number, icode = residue.get_id()
                res_name = residue.get_resname()
                
                for atom in residue:
                    atom_data = {
                        'chain_id': chain_id,
                        'residue_id': res_number,
                        'insertion_code': icode.strip(),
                        'residue_name': res_name,
                        # True only for standard (non-HETATM) residues
                        'is_standard_residue': hetflag == ' ',
                        'atom_name': atom.get_name(),
                        'coordinates': atom.get_coord().tolist(),
                        'bfactor': atom.get_bfactor(),
                        'occupancy': atom.get_occupancy(),
                        'element': atom.element if getattr(atom, 'element', None) else atom.get_name()[0]
                    }
                    
                    coordinates['atoms'].append(atom_data)
        
        return coordinates
    
    def _calculate_basic_stats(self) -> Dict[str, Any]:
        """Calculate basic structural statistics for the analysed model"""
        
        stats = {
            'total_atoms': 0,
            'total_residues': 0,
            'total_chains': 0,
            'ca_atoms': 0,
            'backbone_atoms': 0
        }
        
        if self.model is None:
            return stats
        
        backbone_atoms = {'N', 'CA', 'C', 'O'}
        stats['total_chains'] = len(list(self.model.get_chains()))
        
        for chain in self.model:
            for residue in chain:
                is_standard = residue.get_id()[0] == ' '
                if is_standard:
                    stats['total_residues'] += 1
                
                for atom in residue:
                    stats['total_atoms'] += 1
                    
                    if is_standard and atom.get_name() == 'CA':
                        stats['ca_atoms'] += 1
                    
                    if is_standard and atom.get_name() in backbone_atoms:
                        stats['backbone_atoms'] += 1
        
        return stats


def residue_label(atom: Dict[str, Any]) -> str:
    """Residue number with insertion code, e.g. '52' or '52A'"""
    return f"{atom.get('residue_id', '')}{atom.get('insertion_code', '')}"


def get_protein_ca_atoms(pdb_data: Dict[str, Any], chain_id: Optional[str] = None) -> Dict[str, List[Dict[str, Any]]]:
    """
    Shared alpha-carbon selection used by the bond-angle and distance modules.

    Returns the CA atoms of standard (non-HETATM) residues in protein chains,
    grouped by chain and sorted by residue number and insertion code. Hetero
    groups that contain an atom named CA (for example a calcium ion) are excluded.
    """
    protein_chains = {
        chain['chain_id'] for chain in pdb_data.get('chains', [])
        if chain.get('chain_type') == 'Protein'
    }
    if chain_id is not None:
        protein_chains &= {chain_id}
    
    ca_by_chain: Dict[str, List[Dict[str, Any]]] = {}
    for atom in pdb_data.get('coordinates', {}).get('atoms', []):
        if (atom.get('atom_name') == 'CA'
                and atom.get('is_standard_residue', False)
                and atom.get('chain_id') in protein_chains
                and atom.get('coordinates') is not None):
            ca_by_chain.setdefault(atom['chain_id'], []).append(atom)
    
    # Stable sort keeps file order for identical keys
    for atoms in ca_by_chain.values():
        atoms.sort(key=lambda a: (a.get('residue_id', 0), a.get('insertion_code', '')))
    
    return ca_by_chain
