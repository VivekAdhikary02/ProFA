"""
Angle analysis module for protein structure characterization.
Implements bond angle and dihedral angle calculations for comprehensive geometric analysis.
"""

import math
import numpy as np
import logging
from typing import Dict, List, Any, Tuple, Optional

from src.pdb_analyzer import get_protein_ca_atoms, residue_label

logger = logging.getLogger(__name__)

class AngleAnalyzer:
    """Class for performing angle analysis of protein structures"""
    
    def __init__(self):
        """Initialize the angle analyzer"""
        self.angle_types = {
            'bond_angles': 'Consecutive CA atom bond angles',
            'dihedral_angles': 'Phi and psi backbone dihedral angles'
        }
    
    def calculate_bond_angles(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Calculate bond angles between consecutive CA atoms
        
        This method calculates the angles between consecutive CA atoms along the protein backbone,
        providing information about local backbone curvature and flexibility.
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing bond angle analysis results
        """
        
        try:
            results = {
                'bond_angles': [],
                'angle_statistics': {},
                'smallest_angles': [],
                'chain_analysis': {},
                'method': 'Consecutive CA Bond Angle Analysis',
                'description': 'Angles between consecutive CA atoms indicating backbone curvature'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Protein CA atoms of standard residues, grouped by chain and
            # sorted by residue number (shared with the distance module)
            ca_atoms_by_chain = {
                chain_id: [
                    {
                        'residue_id': residue_label(atom),
                        'residue_name': atom['residue_name'],
                        'coordinates': atom['coordinates']
                    }
                    for atom in chain_atoms
                ]
                for chain_id, chain_atoms in get_protein_ca_atoms(pdb_data).items()
            }
            
            all_angles = []
            
            # Calculate angles for each chain
            for chain_id, ca_atoms in ca_atoms_by_chain.items():
                if len(ca_atoms) < 3:
                    continue
                
                chain_angles = []
                
                for i in range(len(ca_atoms) - 2):
                    try:
                        # Get three consecutive CA coordinates
                        coord1 = np.array(ca_atoms[i]['coordinates'])
                        coord2 = np.array(ca_atoms[i + 1]['coordinates'])
                        coord3 = np.array(ca_atoms[i + 2]['coordinates'])
                        
                        # Calculate vectors
                        vector1 = coord2 - coord1
                        vector2 = coord3 - coord2
                        
                        # Calculate angle
                        angle = self._calculate_vector_angle(vector1, vector2)
                        
                        if angle is not None:
                            angle_data = {
                                'chain_id': chain_id,
                                'residue_center': ca_atoms[i + 1]['residue_id'],
                                'residue_name': ca_atoms[i + 1]['residue_name'],
                                # Raw angle between successive Ca-Ca vectors v1 and v2
                                'angle': angle,
                                # Reported interior Ca-Ca-Ca angle: theta = 180 - raw angle
                                'complementary_angle': 180.0 - angle
                            }
                            
                            chain_angles.append(angle_data)
                            all_angles.append(angle)
                            results['bond_angles'].append(angle_data)
                    
                    except Exception as e:
                        logger.warning(f"Error calculating bond angle for chain {chain_id}, residue {i+1}: {str(e)}")
                        continue
                
                # Store chain-specific analysis
                if chain_angles:
                    chain_angle_values = [a['complementary_angle'] for a in chain_angles]
                    results['chain_analysis'][chain_id] = {
                        'angle_count': len(chain_angles),
                        'mean_angle': np.mean(chain_angle_values),
                        'std_angle': np.std(chain_angle_values),
                        'min_angle': np.min(chain_angle_values),
                        'max_angle': np.max(chain_angle_values),
                        'smallest_10_angles': sorted(chain_angle_values)[:10]
                    }
            
            # Calculate overall statistics
            if all_angles:
                complementary_angles = [180.0 - angle for angle in all_angles]
                
                results['angle_statistics'] = {
                    'total_angles': len(all_angles),
                    'mean_angle': np.mean(complementary_angles),
                    'median_angle': np.median(complementary_angles),
                    'std_angle': np.std(complementary_angles),
                    'min_angle': np.min(complementary_angles),
                    'max_angle': np.max(complementary_angles),
                    'q25': np.percentile(complementary_angles, 25),
                    'q75': np.percentile(complementary_angles, 75)
                }
                
                # Get smallest angles overall (as in your original function)
                smallest_angles_indices = np.argsort(complementary_angles)[:10]
                results['smallest_angles'] = [results['bond_angles'][i] for i in smallest_angles_indices]
                
                # Add all angles for complete display
                results['all_angles'] = results['bond_angles']
            
            logger.info(f"Bond angle analysis completed for {len(all_angles)} angles")
            return results
            
        except Exception as e:
            logger.error(f"Bond angle analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def calculate_dihedral_angles(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Calculate phi and psi dihedral angles for secondary structure analysis
        
        This method calculates the standard phi and psi backbone dihedral angles
        used in Ramachandran plot analysis and secondary structure determination.
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing dihedral angle analysis results
        """
        
        try:
            results = {
                'dihedral_angles': [],
                'phi_angles': [],
                'psi_angles': [],
                'angle_statistics': {},
                'chain_analysis': {},
                'method': 'Backbone Dihedral Angle Analysis (Phi/Psi)',
                'description': 'Standard phi and psi backbone dihedral angles for secondary structure analysis'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Extract backbone coordinates by residue and chain
            backbone_coords = self._extract_backbone_coordinates(atoms)
            
            for chain_id, chain_data in backbone_coords.items():
                chain_phi_angles = []
                chain_psi_angles = []
                
                for i in range(1, len(chain_data) - 1):  # Skip first and last residues
                    try:
                        # Get coordinates for dihedral calculation
                        prev_residue = chain_data[i - 1]
                        curr_residue = chain_data[i]
                        next_residue = chain_data[i + 1]
                        
                        # Calculate phi angle: C(i-1) - N(i) - CA(i) - C(i)
                        phi = None
                        if (prev_residue.get('C') is not None and 
                            curr_residue.get('N') is not None and
                            curr_residue.get('CA') is not None and
                            curr_residue.get('C') is not None):
                            
                            phi = self._calculate_dihedral_angle(
                                prev_residue['C'],
                                curr_residue['N'],
                                curr_residue['CA'],
                                curr_residue['C']
                            )
                        
                        # Calculate psi angle: N(i) - CA(i) - C(i) - N(i+1)
                        psi = None
                        if (curr_residue.get('N') is not None and
                            curr_residue.get('CA') is not None and
                            curr_residue.get('C') is not None and
                            next_residue.get('N') is not None):
                            
                            psi = self._calculate_dihedral_angle(
                                curr_residue['N'],
                                curr_residue['CA'],
                                curr_residue['C'],
                                next_residue['N']
                            )
                        
                        if phi is not None or psi is not None:
                            angle_data = {
                                'chain_id': chain_id,
                                'residue_id': curr_residue['residue_id'],
                                'residue_name': curr_residue['residue_name'],
                                'phi_angle': phi,
                                'psi_angle': psi
                            }
                            
                            results['dihedral_angles'].append(angle_data)
                            
                            if phi is not None:
                                results['phi_angles'].append(phi)
                                chain_phi_angles.append(phi)
                            if psi is not None:
                                results['psi_angles'].append(psi)
                                chain_psi_angles.append(psi)
                    
                    except Exception as e:
                        logger.warning(f"Error calculating dihedral angles for chain {chain_id}, residue {i}: {str(e)}")
                        continue
                
                # Store chain-specific analysis
                if chain_phi_angles or chain_psi_angles:
                    results['chain_analysis'][chain_id] = {
                        'phi_count': len(chain_phi_angles),
                        'psi_count': len(chain_psi_angles),
                        'phi_statistics': self._calculate_angle_statistics(chain_phi_angles) if chain_phi_angles else {},
                        'psi_statistics': self._calculate_angle_statistics(chain_psi_angles) if chain_psi_angles else {}
                    }
            
            # Calculate overall statistics
            if results['phi_angles'] or results['psi_angles']:
                results['angle_statistics'] = {
                    'total_phi_angles': len(results['phi_angles']),
                    'total_psi_angles': len(results['psi_angles']),
                    'phi_statistics': self._calculate_angle_statistics(results['phi_angles']) if results['phi_angles'] else {},
                    'psi_statistics': self._calculate_angle_statistics(results['psi_angles']) if results['psi_angles'] else {}
                }
            
            logger.info(f"Dihedral angle analysis completed for {len(results['dihedral_angles'])} residues")
            return results
            
        except Exception as e:
            logger.error(f"Dihedral angle analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def _calculate_vector_angle(self, vector1: np.ndarray, vector2: np.ndarray) -> Optional[float]:
        """Calculate angle between two vectors"""
        
        try:
            # Calculate dot product and magnitudes
            dot_product = np.dot(vector1, vector2)
            magnitude1 = np.linalg.norm(vector1)
            magnitude2 = np.linalg.norm(vector2)
            
            if magnitude1 == 0 or magnitude2 == 0:
                return None
            
            # Calculate angle in radians
            cos_angle = dot_product / (magnitude1 * magnitude2)
            cos_angle = np.clip(cos_angle, -1.0, 1.0)  # Handle numerical errors
            angle_rad = math.acos(cos_angle)
            
            # Convert to degrees
            return math.degrees(angle_rad)
            
        except Exception:
            return None
    
    def _calculate_dihedral_angle(self, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray) -> Optional[float]:
        """Calculate dihedral angle between four points"""
        
        try:
            # Convert to numpy arrays
            p1, p2, p3, p4 = [np.array(p) for p in [p1, p2, p3, p4]]
            
            # Calculate vectors
            v1 = p2 - p1
            v2 = p3 - p2
            v3 = p4 - p3
            
            # Calculate normal vectors
            n1 = np.cross(v1, v2)
            n2 = np.cross(v2, v3)
            
            # Normalize
            n1_norm = np.linalg.norm(n1)
            n2_norm = np.linalg.norm(n2)
            
            if n1_norm == 0 or n2_norm == 0:
                return None
            
            n1 = n1 / n1_norm
            n2 = n2 / n2_norm
            
            # Calculate angle
            cos_angle = np.dot(n1, n2)
            cos_angle = np.clip(cos_angle, -1.0, 1.0)
            
            # Calculate sign for proper dihedral angle
            m1 = np.cross(n1, v2 / np.linalg.norm(v2))
            sign = np.sign(np.dot(m1, n2))
            
            angle = sign * math.degrees(math.acos(cos_angle))
            
            return angle
            
        except Exception:
            return None
    
    def _extract_backbone_coordinates(self, atoms: List[Dict]) -> Dict[str, List[Dict]]:
        """Extract backbone coordinates organized by chain and residue"""
        
        backbone_coords = {}
        
        for atom in atoms:
            if atom['atom_name'] in ['N', 'CA', 'C']:
                chain_id = atom['chain_id']
                residue_id = atom['residue_id']
                
                if chain_id not in backbone_coords:
                    backbone_coords[chain_id] = {}
                
                if residue_id not in backbone_coords[chain_id]:
                    backbone_coords[chain_id][residue_id] = {
                        'residue_id': residue_id,
                        'residue_name': atom['residue_name']
                    }
                
                backbone_coords[chain_id][residue_id][atom['atom_name']] = np.array(atom['coordinates'])
        
        # Convert to sorted lists
        result = {}
        for chain_id, residues in backbone_coords.items():
            sorted_residues = sorted(residues.values(), key=lambda x: x['residue_id'])
            result[chain_id] = sorted_residues
        
        return result
    
    def _calculate_angle_statistics(self, angles: List[float]) -> Dict[str, float]:
        """Calculate statistics for a list of angles"""
        
        if not angles:
            return {}
        
        angles_array = np.array(angles)
        
        return {
            'count': len(angles),
            'mean': float(np.mean(angles_array)),
            'median': float(np.median(angles_array)),
            'std': float(np.std(angles_array)),
            'min': float(np.min(angles_array)),
            'max': float(np.max(angles_array)),
            'q25': float(np.percentile(angles_array, 25)),
            'q75': float(np.percentile(angles_array, 75))
        }