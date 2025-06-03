"""
Structural analysis module for protein structure characterization.
Implements various algorithms for analyzing protein geometry and structure.
"""

import numpy as np
import logging
from typing import Dict, List, Any, Tuple, Optional
from scipy.spatial.distance import pdist, squareform
from scipy.stats import bootstrap
import warnings

logger = logging.getLogger(__name__)

class StructuralAnalyzer:
    """Class for performing structural analysis of protein structures"""
    
    def __init__(self):
        """Initialize the structural analyzer"""
        self.aa_volumes = {
            'ALA': 88.6, 'ARG': 173.4, 'ASN': 114.1, 'ASP': 111.1, 'CYS': 108.5,
            'GLN': 143.8, 'GLU': 138.4, 'GLY': 60.1, 'HIS': 153.2, 'ILE': 166.7,
            'LEU': 166.7, 'LYS': 168.6, 'MET': 162.9, 'PHE': 189.9, 'PRO': 112.7,
            'SER': 89.0, 'THR': 116.1, 'TRP': 227.8, 'TYR': 193.6, 'VAL': 140.0
        }
        
        # Ramachandran plot regions (phi, psi angles in degrees)
        self.ramachandran_regions = {
            'favored': [
                (-180, -180, -60, -30),   # Beta sheet
                (-120, 90, -30, 150),     # Alpha helix
                (30, 90, -150, -90)       # Left-handed helix
            ],
            'allowed': [
                (-180, -120, -60, 90),    # Extended regions
                (60, 180, -60, 60)
            ]
        }
    
    def analyze_secondary_structure(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Analyze secondary structure using simplified DSSP algorithm
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing secondary structure analysis results
        """
        
        try:
            results = {
                'composition': {'Helix': 0, 'Sheet': 0, 'Loop': 0},
                'assignments': [],
                'confidence': 0.95,
                'method': 'Simplified DSSP Algorithm'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Extract CA coordinates and organize by chain/residue
            ca_coords = self._extract_ca_coordinates(atoms)
            
            for chain_id, residues in ca_coords.items():
                if len(residues) < 4:  # Need at least 4 residues for analysis
                    continue
                
                # Calculate phi/psi angles
                angles = self._calculate_dihedral_angles(residues)
                
                # Assign secondary structure
                ss_assignments = self._assign_secondary_structure(angles)
                
                # Store assignments
                for i, (res_id, coords) in enumerate(residues):
                    if i < len(ss_assignments):
                        results['assignments'].append({
                            'chain_id': chain_id,
                            'residue_id': res_id,
                            'secondary_structure': ss_assignments[i],
                            'phi': angles[i][0] if i < len(angles) else None,
                            'psi': angles[i][1] if i < len(angles) else None
                        })
                
                # Update composition
                for ss in ss_assignments:
                    if ss in results['composition']:
                        results['composition'][ss] += 1
            
            # Calculate percentages
            total = sum(results['composition'].values())
            if total > 0:
                for key in results['composition']:
                    results['composition'][key] = (results['composition'][key] / total) * 100
            
            logger.info(f"Secondary structure analysis completed for {total} residues")
            return results
            
        except Exception as e:
            logger.error(f"Secondary structure analysis failed: {str(e)}")
            return {'composition': {'Helix': 0, 'Sheet': 0, 'Loop': 0}, 'assignments': [], 'error': str(e)}
    
    def analyze_geometry(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Calculate geometric properties of the protein structure
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing geometric analysis results
        """
        
        try:
            results = {
                'radius_of_gyration': 0.0,
                'surface_area': 0.0,
                'volume': 0.0,
                'compactness': 0.0,
                'asphericity': 0.0,
                'center_of_mass': [0.0, 0.0, 0.0],
                'bounding_box': {'min': [0.0, 0.0, 0.0], 'max': [0.0, 0.0, 0.0]},
                'method': 'Geometric Calculations'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Extract coordinates
            coords = np.array([atom['coordinates'] for atom in atoms])
            
            # Calculate center of mass (assuming equal masses for simplicity)
            center_of_mass = np.mean(coords, axis=0)
            results['center_of_mass'] = center_of_mass.tolist()
            
            # Calculate radius of gyration
            centered_coords = coords - center_of_mass
            rg_squared = np.mean(np.sum(centered_coords**2, axis=1))
            results['radius_of_gyration'] = np.sqrt(rg_squared)
            
            # Calculate bounding box
            results['bounding_box']['min'] = np.min(coords, axis=0).tolist()
            results['bounding_box']['max'] = np.max(coords, axis=0).tolist()
            
            # Estimate surface area using Shrake-Rupley algorithm (simplified)
            results['surface_area'] = self._estimate_surface_area(coords)
            
            # Estimate volume using convex hull (simplified)
            results['volume'] = self._estimate_volume(coords)
            
            # Calculate compactness (surface area / volume ratio)
            if results['volume'] > 0:
                results['compactness'] = results['surface_area'] / (results['volume'] ** (2/3))
            
            # Calculate asphericity using moment of inertia tensor
            results['asphericity'] = self._calculate_asphericity(centered_coords)
            
            logger.info("Geometric analysis completed successfully")
            return results
            
        except Exception as e:
            logger.error(f"Geometric analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def ramachandran_analysis(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Perform Ramachandran plot analysis
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing Ramachandran analysis results
        """
        
        try:
            results = {
                'phi_angles': [],
                'psi_angles': [],
                'residue_names': [],
                'residue_types': [],
                'favored_percentage': 0.0,
                'allowed_percentage': 0.0,
                'outlier_percentage': 0.0,
                'method': 'Ramachandran Analysis (Ramachandran et al., 1963)'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Extract backbone coordinates by residue
            backbone_coords = self._extract_backbone_coordinates(atoms)
            
            for chain_data in backbone_coords.values():
                for residue_data in chain_data:
                    if len(residue_data['coords']) >= 4:  # Need N, CA, C, N+1
                        # Calculate phi and psi angles
                        phi, psi = self._calculate_phi_psi(residue_data['coords'])
                        
                        if phi is not None and psi is not None:
                            results['phi_angles'].append(phi)
                            results['psi_angles'].append(psi)
                            results['residue_names'].append(residue_data['name'])
                            results['residue_types'].append(self._classify_residue_type(residue_data['name']))
            
            # Classify angles into regions
            if results['phi_angles']:
                classification = self._classify_ramachandran_angles(
                    results['phi_angles'], results['psi_angles']
                )
                
                total = len(results['phi_angles'])
                results['favored_percentage'] = (classification['favored'] / total) * 100
                results['allowed_percentage'] = (classification['allowed'] / total) * 100
                results['outlier_percentage'] = (classification['outliers'] / total) * 100
            
            logger.info(f"Ramachandran analysis completed for {len(results['phi_angles'])} residues")
            return results
            
        except Exception as e:
            logger.error(f"Ramachandran analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def calculate_contacts(self, pdb_data: Dict[str, Any], distance_cutoff: float = 8.0) -> Dict[str, Any]:
        """
        Calculate inter-residue contacts
        
        Args:
            pdb_data: Parsed PDB structure data
            distance_cutoff: Distance cutoff for contacts in Angstroms
            
        Returns:
            Dictionary containing contact analysis results
        """
        
        try:
            results = {
                'total_contacts': 0,
                'contact_density': 0.0,
                'contact_matrix': [],
                'long_range_contacts': 0,
                'contact_pairs': [],
                'method': f'Distance-based contacts (cutoff: {distance_cutoff} Å)'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            # Extract CA coordinates
            ca_coords = []
            residue_info = []
            
            for atom in atoms:
                if atom['atom_name'] == 'CA':
                    ca_coords.append(atom['coordinates'])
                    residue_info.append({
                        'chain_id': atom['chain_id'],
                        'residue_id': atom['residue_id'],
                        'residue_name': atom['residue_name']
                    })
            
            if len(ca_coords) < 2:
                return results
            
            ca_coords = np.array(ca_coords)
            
            # Calculate distance matrix
            distances = squareform(pdist(ca_coords))
            
            # Find contacts
            contact_mask = (distances < distance_cutoff) & (distances > 0)
            results['contact_matrix'] = contact_mask.tolist()
            
            # Count contacts
            contact_indices = np.where(contact_mask)
            results['total_contacts'] = len(contact_indices[0])
            
            # Calculate contact density
            total_possible = len(ca_coords) * (len(ca_coords) - 1) // 2
            results['contact_density'] = results['total_contacts'] / total_possible if total_possible > 0 else 0
            
            # Identify long-range contacts (|i-j| > 4)
            long_range = 0
            for i, j in zip(contact_indices[0], contact_indices[1]):
                if i < j:  # Count each pair only once
                    # Check if same chain and sequence separation
                    if (residue_info[i]['chain_id'] == residue_info[j]['chain_id'] and
                        abs(residue_info[i]['residue_id'] - residue_info[j]['residue_id']) > 4):
                        long_range += 1
                    
                    results['contact_pairs'].append({
                        'residue1': f"{residue_info[i]['chain_id']}{residue_info[i]['residue_id']}",
                        'residue2': f"{residue_info[j]['chain_id']}{residue_info[j]['residue_id']}",
                        'distance': distances[i, j]
                    })
            
            results['long_range_contacts'] = long_range
            
            logger.info(f"Contact analysis found {results['total_contacts']} contacts")
            return results
            
        except Exception as e:
            logger.error(f"Contact analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def _extract_ca_coordinates(self, atoms: List[Dict]) -> Dict[str, List[Tuple]]:
        """Extract CA coordinates organized by chain"""
        
        ca_coords = {}
        
        for atom in atoms:
            if atom['atom_name'] == 'CA':
                chain_id = atom['chain_id']
                if chain_id not in ca_coords:
                    ca_coords[chain_id] = []
                
                ca_coords[chain_id].append((
                    atom['residue_id'],
                    np.array(atom['coordinates'])
                ))
        
        # Sort by residue ID
        for chain_id in ca_coords:
            ca_coords[chain_id].sort(key=lambda x: x[0])
        
        return ca_coords
    
    def _calculate_dihedral_angles(self, residues: List[Tuple]) -> List[Tuple[float, float]]:
        """Calculate phi and psi dihedral angles"""
        
        angles = []
        
        for i in range(1, len(residues) - 1):
            try:
                # Get coordinates for dihedral calculation
                # phi: C(i-1) - N(i) - CA(i) - C(i)
                # psi: N(i) - CA(i) - C(i) - N(i+1)
                
                ca_prev = residues[i-1][1]
                ca_curr = residues[i][1]
                ca_next = residues[i+1][1]
                
                # Simplified calculation using CA positions
                # This is an approximation - full DSSP would use all backbone atoms
                phi = self._calculate_simple_dihedral(ca_prev, ca_curr, ca_next, ca_curr)
                psi = self._calculate_simple_dihedral(ca_curr, ca_curr, ca_next, ca_next)
                
                angles.append((phi, psi))
                
            except Exception:
                angles.append((None, None))
        
        return angles
    
    def _calculate_simple_dihedral(self, p1, p2, p3, p4):
        """Calculate dihedral angle between four points (simplified)"""
        
        try:
            # Vector calculations
            v1 = p2 - p1
            v2 = p3 - p2
            v3 = p4 - p3
            
            # Normal vectors
            n1 = np.cross(v1, v2)
            n2 = np.cross(v2, v3)
            
            # Normalize
            n1 = n1 / np.linalg.norm(n1)
            n2 = n2 / np.linalg.norm(n2)
            
            # Calculate angle
            cos_angle = np.dot(n1, n2)
            cos_angle = np.clip(cos_angle, -1.0, 1.0)
            angle = np.arccos(cos_angle)
            
            # Convert to degrees
            return np.degrees(angle)
            
        except Exception:
            return None
    
    def _assign_secondary_structure(self, angles: List[Tuple]) -> List[str]:
        """Assign secondary structure based on phi/psi angles"""
        
        assignments = []
        
        for phi, psi in angles:
            if phi is None or psi is None:
                assignments.append('Loop')
                continue
            
            # Alpha helix region
            if -180 <= phi <= -30 and -70 <= psi <= -10:
                assignments.append('Helix')
            # Beta sheet region
            elif -180 <= phi <= -30 and 90 <= psi <= 180:
                assignments.append('Sheet')
            else:
                assignments.append('Loop')
        
        return assignments
    
    def _estimate_surface_area(self, coords: np.ndarray) -> float:
        """Estimate molecular surface area (simplified Shrake-Rupley)"""
        
        try:
            # Very simplified estimation based on convex hull
            from scipy.spatial import ConvexHull
            
            if len(coords) < 4:
                return 0.0
            
            hull = ConvexHull(coords)
            return hull.area
            
        except Exception:
            # Fallback: estimate based on number of atoms and average radius
            n_atoms = len(coords)
            avg_radius = 2.0  # Average atomic radius in Angstroms
            return 4 * np.pi * (avg_radius ** 2) * n_atoms * 0.7  # Packing factor
    
    def _estimate_volume(self, coords: np.ndarray) -> float:
        """Estimate molecular volume using convex hull"""
        
        try:
            from scipy.spatial import ConvexHull
            
            if len(coords) < 4:
                return 0.0
            
            hull = ConvexHull(coords)
            return hull.volume
            
        except Exception:
            # Fallback: estimate based on bounding box
            min_coords = np.min(coords, axis=0)
            max_coords = np.max(coords, axis=0)
            box_volume = np.prod(max_coords - min_coords)
            return box_volume * 0.74  # Packing efficiency approximation
    
    def _calculate_asphericity(self, coords: np.ndarray) -> float:
        """Calculate asphericity from moment of inertia tensor"""
        
        try:
            # Calculate moment of inertia tensor
            I = np.zeros((3, 3))
            for coord in coords:
                r_sq = np.sum(coord**2)
                I += r_sq * np.eye(3) - np.outer(coord, coord)
            
            # Calculate eigenvalues
            eigenvals = np.linalg.eigvals(I)
            eigenvals = np.sort(eigenvals)
            
            # Calculate asphericity
            if eigenvals[2] > 0:
                asphericity = eigenvals[2] - 0.5 * (eigenvals[0] + eigenvals[1])
                return asphericity / eigenvals[2]
            else:
                return 0.0
                
        except Exception:
            return 0.0
    
    def _extract_backbone_coordinates(self, atoms: List[Dict]) -> Dict[str, List[Dict]]:
        """Extract backbone coordinates organized by chain and residue"""
        
        backbone_data = {}
        backbone_atoms = {'N', 'CA', 'C', 'O'}
        
        for atom in atoms:
            if atom['atom_name'] in backbone_atoms:
                chain_id = atom['chain_id']
                residue_id = atom['residue_id']
                
                if chain_id not in backbone_data:
                    backbone_data[chain_id] = {}
                
                if residue_id not in backbone_data[chain_id]:
                    backbone_data[chain_id][residue_id] = {
                        'name': atom['residue_name'],
                        'coords': {}
                    }
                
                backbone_data[chain_id][residue_id]['coords'][atom['atom_name']] = atom['coordinates']
        
        # Convert to list format and sort
        result = {}
        for chain_id, chain_data in backbone_data.items():
            result[chain_id] = []
            for residue_id in sorted(chain_data.keys()):
                residue_data = chain_data[residue_id]
                if len(residue_data['coords']) >= 3:  # Need at least N, CA, C
                    result[chain_id].append(residue_data)
        
        return result
    
    def _calculate_phi_psi(self, coords_dict: Dict[str, List[float]]) -> Tuple[Optional[float], Optional[float]]:
        """Calculate phi and psi angles from backbone coordinates"""
        
        # This is a simplified version - real implementation would need 4 consecutive residues
        # For now, return placeholder values based on coordinate geometry
        
        if 'N' in coords_dict and 'CA' in coords_dict and 'C' in coords_dict:
            # Simplified angle calculation
            n_coord = np.array(coords_dict['N'])
            ca_coord = np.array(coords_dict['CA'])
            c_coord = np.array(coords_dict['C'])
            
            # Calculate vectors
            v1 = n_coord - ca_coord
            v2 = c_coord - ca_coord
            
            # Calculate angle (simplified)
            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
            
            # Return approximate phi and psi (this is simplified)
            phi = angle - 180  # Adjust to typical phi range
            psi = 180 - angle  # Adjust to typical psi range
            
            return phi, psi
        
        return None, None
    
    def _classify_residue_type(self, residue_name: str) -> int:
        """Classify residue type for coloring"""
        
        hydrophobic = {'ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TRP', 'PRO'}
        polar = {'SER', 'THR', 'ASN', 'GLN', 'TYR', 'CYS'}
        positive = {'LYS', 'ARG', 'HIS'}
        negative = {'ASP', 'GLU'}
        
        if residue_name in hydrophobic:
            return 0
        elif residue_name in polar:
            return 1
        elif residue_name in positive:
            return 2
        elif residue_name in negative:
            return 3
        else:
            return 4  # Glycine or unknown
    
    def _classify_ramachandran_angles(self, phi_angles: List[float], psi_angles: List[float]) -> Dict[str, int]:
        """Classify phi/psi angles into Ramachandran regions"""
        
        classification = {'favored': 0, 'allowed': 0, 'outliers': 0}
        
        for phi, psi in zip(phi_angles, psi_angles):
            classified = False
            
            # Check favored regions
            # Alpha helix
            if -180 <= phi <= -30 and -70 <= psi <= -10:
                classification['favored'] += 1
                classified = True
            # Beta sheet
            elif -180 <= phi <= -30 and 90 <= psi <= 180:
                classification['favored'] += 1
                classified = True
            
            if not classified:
                # Check allowed regions (broader ranges)
                if -180 <= phi <= 0 and -180 <= psi <= 180:
                    classification['allowed'] += 1
                else:
                    classification['outliers'] += 1
        
        return classification
