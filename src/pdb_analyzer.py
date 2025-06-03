"""
PDB file analysis module for protein structure processing.
Handles PDB file parsing, validation, and data extraction.
"""

import re
import logging
from typing import Dict, List, Optional, Tuple, Any
from Bio import PDB
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.PDBExceptions import PDBConstructionWarning
import warnings
import numpy as np
from io import StringIO
import tempfile
import os

# Suppress BioPython warnings for cleaner output
warnings.simplefilter('ignore', PDBConstructionWarning)

logger = logging.getLogger(__name__)

class PDBAnalyzer:
    """Main class for PDB file analysis and processing"""
    
    def __init__(self):
        """Initialize the PDB analyzer"""
        self.parser = PDBParser(QUIET=True)
        self.structure = None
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
                
                # Extract basic information
                structure_data = self._extract_structure_info(pdb_content)
                
                # Extract chain information
                structure_data['chains'] = self._extract_chain_info()
                
                # Extract coordinate data
                structure_data['coordinates'] = self._extract_coordinates()
                
                # Calculate basic statistics
                structure_data.update(self._calculate_basic_stats())
                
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
                if len(line) > 66:
                    structure_data['structure_id'] = line[62:66].strip()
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
        """Extract information about protein chains"""
        
        chains_info = []
        
        if not self.structure:
            return chains_info
        
        for model in self.structure:
            for chain in model:
                residues = list(chain.get_residues())
                
                if not residues:
                    continue
                
                # Filter out hetero residues for protein chain analysis
                protein_residues = [res for res in residues if res.get_id()[0] == ' ']
                
                if not protein_residues:
                    continue
                
                chain_info = {
                    'chain_id': chain.get_id(),
                    'length': len(protein_residues),
                    'first_residue': protein_residues[0].get_id()[1],
                    'last_residue': protein_residues[-1].get_id()[1],
                    'chain_type': self._determine_chain_type(protein_residues),
                    'residue_names': [res.get_resname() for res in protein_residues],
                    'sequence': self._extract_sequence(protein_residues)
                }
                
                chains_info.append(chain_info)
        
        return chains_info
    
    def _determine_chain_type(self, residues: List) -> str:
        """Determine if chain is protein, DNA, RNA, etc."""
        
        protein_residues = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 
                           'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 
                           'THR', 'TRP', 'TYR', 'VAL'}
        
        nucleic_residues = {'A', 'T', 'G', 'C', 'U', 'DA', 'DT', 'DG', 'DC'}
        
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
        """Extract amino acid sequence from residues"""
        
        # Standard amino acid codes
        aa_codes = {
            'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
            'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
            'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
            'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
        }
        
        sequence = ''
        for residue in residues:
            res_name = residue.get_resname()
            sequence += aa_codes.get(res_name, 'X')  # X for unknown residues
        
        return sequence
    
    def _extract_coordinates(self) -> Dict[str, List]:
        """Extract atomic coordinates"""
        
        coordinates = {
            'atoms': [],
            'residues': [],
            'chains': []
        }
        
        if not self.structure:
            return coordinates
        
        for model in self.structure:
            for chain in model:
                chain_id = chain.get_id()
                
                for residue in chain:
                    res_id = residue.get_id()
                    res_name = residue.get_resname()
                    
                    for atom in residue:
                        atom_data = {
                            'chain_id': chain_id,
                            'residue_id': res_id[1],
                            'residue_name': res_name,
                            'atom_name': atom.get_name(),
                            'coordinates': atom.get_coord().tolist(),
                            'bfactor': atom.get_bfactor(),
                            'occupancy': atom.get_occupancy(),
                            'element': atom.element if hasattr(atom, 'element') else atom.get_name()[0]
                        }
                        
                        coordinates['atoms'].append(atom_data)
        
        return coordinates
    
    def _calculate_basic_stats(self) -> Dict[str, Any]:
        """Calculate basic structural statistics"""
        
        stats = {
            'total_atoms': 0,
            'total_residues': 0,
            'total_chains': 0,
            'ca_atoms': 0,
            'backbone_atoms': 0
        }
        
        if not self.structure:
            return stats
        
        backbone_atoms = {'N', 'CA', 'C', 'O'}
        
        for model in self.structure:
            stats['total_chains'] = len(list(model.get_chains()))
            
            for chain in model:
                for residue in chain:
                    if residue.get_id()[0] == ' ':  # Standard residues only
                        stats['total_residues'] += 1
                    
                    for atom in residue:
                        stats['total_atoms'] += 1
                        
                        if atom.get_name() == 'CA':
                            stats['ca_atoms'] += 1
                        
                        if atom.get_name() in backbone_atoms:
                            stats['backbone_atoms'] += 1
        
        return stats
    
    def get_atom_coordinates(self, atom_type: str = 'CA') -> np.ndarray:
        """
        Get coordinates for specific atom type
        
        Args:
            atom_type (str): Type of atom to extract ('CA', 'N', 'C', etc.)
            
        Returns:
            numpy array of coordinates
        """
        coordinates = []
        
        if not self.structure:
            return np.array(coordinates)
        
        for model in self.structure:
            for chain in model:
                for residue in chain:
                    if residue.get_id()[0] == ' ':  # Standard residues
                        try:
                            atom = residue[atom_type]
                            coordinates.append(atom.get_coord())
                        except KeyError:
                            continue  # Atom not found in residue
        
        return np.array(coordinates)
    
    def get_residue_positions(self) -> List[Tuple[str, int, np.ndarray]]:
        """
        Get residue positions with chain and sequence information
        
        Returns:
            List of tuples (chain_id, residue_number, ca_coordinate)
        """
        positions = []
        
        if not self.structure:
            return positions
        
        for model in self.structure:
            for chain in model:
                chain_id = chain.get_id()
                
                for residue in chain:
                    if residue.get_id()[0] == ' ':  # Standard residues
                        try:
                            ca_atom = residue['CA']
                            positions.append((
                                chain_id,
                                residue.get_id()[1],
                                ca_atom.get_coord()
                            ))
                        except KeyError:
                            continue  # No CA atom
        
        return positions
    
    def calculate_center_of_mass(self) -> np.ndarray:
        """Calculate center of mass of the structure"""
        
        if not self.structure:
            return np.array([0.0, 0.0, 0.0])
        
        total_mass = 0.0
        weighted_coords = np.array([0.0, 0.0, 0.0])
        
        # Approximate atomic masses
        atomic_masses = {
            'C': 12.01, 'N': 14.01, 'O': 16.00, 'S': 32.06,
            'P': 30.97, 'H': 1.008, 'CA': 40.08, 'MG': 24.31,
            'FE': 55.85, 'ZN': 65.38, 'CU': 63.55
        }
        
        for model in self.structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        element = atom.element if hasattr(atom, 'element') else atom.get_name()[0]
                        mass = atomic_masses.get(element, 12.01)  # Default to carbon
                        
                        total_mass += mass
                        weighted_coords += mass * atom.get_coord()
        
        if total_mass > 0:
            return weighted_coords / total_mass
        else:
            return np.array([0.0, 0.0, 0.0])
