"""
Distance analysis module for calculating alpha carbon distances in protein structures.
Implements algorithms for consecutive and pairwise distance calculations.
"""

import numpy as np
import logging
from typing import Dict, List, Any, Optional, Tuple
import pandas as pd

logger = logging.getLogger(__name__)

class DistanceAnalyzer:
    """Class for performing distance analysis on protein structures"""
    
    def __init__(self):
        """Initialize the distance analyzer"""
        pass
    
    def calculate_ca_distances(self, pdb_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Calculate all pairwise alpha carbon distances for all chains
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing pairwise distance analysis results including matrices
        """
        
        try:
            results = {
                'chain_distances': {},
                'overall_statistics': {},
                'all_distances': [],
                'distance_summary': [],
                'chain_matrices': {},
                'whole_sequence_matrix': None
            }
            
            chains = pdb_data.get('chains', [])
            all_consecutive_distances = []
            
            for chain in chains:
                if chain.get('chain_type') == 'Protein':
                    chain_id = chain['chain_id']
                    
                    # Get alpha carbon coordinates for this chain
                    ca_coords = self._extract_ca_coordinates(pdb_data, chain_id)
                    
                    if len(ca_coords) < 2:
                        logger.warning(f"Chain {chain_id} has less than 2 alpha carbons, skipping distance calculation")
                        continue
                    
                    # Calculate all pairwise distances
                    pairwise_distances = self._calculate_pairwise_distances(ca_coords)
                    distance_values = [d['distance_angstrom'] for d in pairwise_distances]
                    
                    # Create distance matrix for this chain
                    chain_matrix = self._create_distance_matrix(ca_coords, pairwise_distances, chain_id, pdb_data)
                    
                    # Store chain-specific results
                    results['chain_distances'][chain_id] = {
                        'distances': pairwise_distances,
                        'statistics': self._calculate_distance_statistics(distance_values),
                        'residue_count': len(ca_coords),
                        'distance_count': len(pairwise_distances)
                    }
                    
                    # Store chain matrix
                    results['chain_matrices'][chain_id] = chain_matrix
                    
                    # Add to overall collection
                    all_consecutive_distances.extend(distance_values)
                    
                    # Create detailed distance records with chain info
                    for dist_record in pairwise_distances:
                        dist_record['chain_id'] = chain_id
                        results['all_distances'].append(dist_record)
            
            # Calculate overall statistics
            if all_consecutive_distances:
                results['overall_statistics'] = self._calculate_distance_statistics(all_consecutive_distances)
                results['total_distances'] = len(all_consecutive_distances)
                
                # Create summary by chain
                for chain_id, chain_data in results['chain_distances'].items():
                    results['distance_summary'].append({
                        'chain_id': chain_id,
                        'residue_count': chain_data['residue_count'],
                        'distance_count': chain_data['distance_count'],
                        'mean_distance': chain_data['statistics']['mean'],
                        'min_distance': chain_data['statistics']['min'],
                        'max_distance': chain_data['statistics']['max'],
                        'std_distance': chain_data['statistics']['std']
                    })
                
                # Create whole sequence matrix (combining all chains)
                results['whole_sequence_matrix'] = self._create_whole_sequence_matrix(results['chain_distances'], pdb_data)
                
                logger.info(f"Pairwise distance analysis completed for {len(results['chain_distances'])} chains with {len(all_consecutive_distances)} total distances")
            else:
                results['error'] = 'No alpha carbon coordinates found for distance calculation'
                
            return results
            
        except Exception as e:
            logger.error(f"Distance analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def _extract_ca_coordinates(self, pdb_data: Dict[str, Any], chain_id: str) -> List[Tuple[float, float, float]]:
        """Extract alpha carbon coordinates for a specific chain"""
        
        ca_coords = []
        
        # Get coordinates from the atoms list in pdb_data
        atoms = pdb_data.get('coordinates', {}).get('atoms', [])
        
        if not atoms:
            logger.warning(f"No atoms found in PDB data for coordinate extraction")
            return ca_coords
        
        # Filter for CA atoms in the specific chain
        ca_atoms = [
            atom for atom in atoms 
            if (atom.get('chain_id') == chain_id and 
                atom.get('atom_name') == 'CA' and
                atom.get('coordinates') is not None)
        ]
        
        # Sort by residue ID to ensure proper sequence order
        ca_atoms.sort(key=lambda x: x.get('residue_id', 0))
        
        for atom in ca_atoms:
            try:
                coords = atom['coordinates']
                if len(coords) >= 3:
                    x, y, z = float(coords[0]), float(coords[1]), float(coords[2])
                    ca_coords.append((x, y, z))
                else:
                    logger.warning(f"Invalid coordinate format for chain {chain_id}, residue {atom.get('residue_id', 'unknown')}")
            except (ValueError, TypeError, IndexError) as e:
                logger.warning(f"Invalid CA coordinates for chain {chain_id}, residue {atom.get('residue_id', 'unknown')}: {str(e)}")
                continue
        
        logger.info(f"Extracted {len(ca_coords)} CA coordinates for chain {chain_id}")
        return ca_coords
    
    def _calculate_pairwise_distances(self, ca_coords: List[Tuple[float, float, float]]) -> List[Dict[str, Any]]:
        """Calculate all pairwise distances between alpha carbons"""
        
        distance_data = []
        
        # Calculate all pairwise distances (i to j where j > i)
        for i in range(len(ca_coords)):
            for j in range(i + 1, len(ca_coords)):
                coord1 = np.array(ca_coords[i])
                coord2 = np.array(ca_coords[j])
                
                # Calculate Euclidean distance
                distance = np.linalg.norm(coord2 - coord1)
                
                distance_data.append({
                    'from_residue': i + 1,
                    'to_residue': j + 1,
                    'distance_angstrom': float(distance)
                })
        
        return distance_data
    
    def _calculate_distance_statistics(self, distances: List[float]) -> Dict[str, float]:
        """Calculate statistical measures for distance data"""
        
        if not distances:
            return {}
        
        distances_array = np.array(distances)
        
        return {
            'count': len(distances),
            'mean': float(np.mean(distances_array)),
            'median': float(np.median(distances_array)),
            'std': float(np.std(distances_array)),
            'min': float(np.min(distances_array)),
            'max': float(np.max(distances_array)),
            'q25': float(np.percentile(distances_array, 25)),
            'q75': float(np.percentile(distances_array, 75)),
            'range': float(np.max(distances_array) - np.min(distances_array))
        }
    
    def _create_distance_matrix(self, ca_coords: List[Tuple[float, float, float]], 
                               pairwise_distances: List[Dict[str, Any]], 
                               chain_id: str, pdb_data: Dict[str, Any]) -> pd.DataFrame:
        """Create a symmetric distance matrix for a single chain"""
        
        n_residues = len(ca_coords)
        matrix = np.zeros((n_residues, n_residues))
        
        # Fill matrix with pairwise distances
        for dist_record in pairwise_distances:
            i = dist_record['from_residue'] - 1  # Convert to 0-based indexing
            j = dist_record['to_residue'] - 1
            distance = dist_record['distance_angstrom']
            
            # Fill both symmetric positions
            matrix[i, j] = distance
            matrix[j, i] = distance
        
        # Create DataFrame with amino acid labels
        residue_labels = self._get_residue_labels_for_chain(chain_id, pdb_data, n_residues)
        df_matrix = pd.DataFrame(matrix)
        df_matrix.index = residue_labels
        df_matrix.columns = residue_labels
        
        return df_matrix
    
    def _get_residue_labels_for_chain(self, chain_id: str, pdb_data: Dict[str, Any], n_residues: int) -> List[str]:
        """Get residue labels with amino acid names for a chain"""
        
        labels = []
        
        # Get atoms from PDB data to extract residue names
        atoms = pdb_data.get('coordinates', {}).get('atoms', [])
        
        if not atoms:
            # Fallback to simple numbering if no atom data
            return [f"{i+1}-UNK" for i in range(n_residues)]
        
        # Filter for CA atoms in the specific chain and sort by residue ID
        ca_atoms = [
            atom for atom in atoms 
            if (atom.get('chain_id') == chain_id and 
                atom.get('atom_name') == 'CA')
        ]
        
        ca_atoms.sort(key=lambda x: x.get('residue_id', 0))
        
        # Create labels with residue number and amino acid name
        for i, atom in enumerate(ca_atoms[:n_residues]):
            residue_name = atom.get('residue_name', 'UNK')
            residue_id = atom.get('residue_id', i+1)
            labels.append(f"{residue_id}-{residue_name}")
        
        # Fill any missing labels
        while len(labels) < n_residues:
            labels.append(f"{len(labels)+1}-UNK")
        
        return labels
    
    def _get_whole_sequence_labels(self, pdb_data: Dict[str, Any], chain_boundaries: Dict[str, Tuple[int, int]]) -> List[str]:
        """Get residue labels for whole sequence with chain-amino acid format"""
        
        labels = []
        atoms = pdb_data.get('coordinates', {}).get('atoms', [])
        
        if not atoms:
            # Fallback labels
            for chain_id, (start, end) in chain_boundaries.items():
                for i in range(end - start):
                    labels.append(f"{chain_id}-UNK")
            return labels
        
        for chain_id, (start, end) in chain_boundaries.items():
            # Get CA atoms for this chain
            ca_atoms = [
                atom for atom in atoms 
                if (atom.get('chain_id') == chain_id and 
                    atom.get('atom_name') == 'CA')
            ]
            
            ca_atoms.sort(key=lambda x: x.get('residue_id', 0))
            
            # Create labels for this chain
            chain_residue_count = end - start
            for i in range(chain_residue_count):
                if i < len(ca_atoms):
                    residue_name = ca_atoms[i].get('residue_name', 'UNK')
                else:
                    residue_name = 'UNK'
                labels.append(f"{chain_id}-{residue_name}")
        
        return labels
    
    def _create_whole_sequence_matrix(self, chain_distances: Dict[str, Any], 
                                    pdb_data: Dict[str, Any]) -> pd.DataFrame:
        """Create a distance matrix for the entire sequence across all chains"""
        
        # Get all chain coordinates in order
        all_coords = []
        chain_boundaries = {}  # Track where each chain starts/ends
        current_position = 0
        
        chains = pdb_data.get('chains', [])
        protein_chains = [chain for chain in chains if chain.get('chain_type') == 'Protein']
        
        for chain in protein_chains:
            chain_id = chain['chain_id']
            ca_coords = self._extract_ca_coordinates(pdb_data, chain_id)
            
            if ca_coords:
                chain_boundaries[chain_id] = (current_position, current_position + len(ca_coords))
                all_coords.extend(ca_coords)
                current_position += len(ca_coords)
        
        if not all_coords:
            return pd.DataFrame()
        
        # Calculate all pairwise distances for the whole sequence
        n_total = len(all_coords)
        matrix = np.zeros((n_total, n_total))
        
        for i in range(n_total):
            for j in range(i, n_total):
                if i == j:
                    distance = 0.0
                else:
                    coord1 = np.array(all_coords[i])
                    coord2 = np.array(all_coords[j])
                    distance = float(np.linalg.norm(coord2 - coord1))
                
                matrix[i, j] = distance
                matrix[j, i] = distance
        
        # Create labels with chain-amino acid format
        labels = self._get_whole_sequence_labels(pdb_data, chain_boundaries)
        
        # Ensure labels match matrix dimensions
        if len(labels) != n_total:
            logger.warning(f"Label count ({len(labels)}) doesn't match matrix size ({n_total}). Using fallback labels.")
            labels = [f"Pos{i+1}" for i in range(n_total)]
        
        try:
            df_matrix = pd.DataFrame(matrix)
            df_matrix.index = pd.Index(labels)
            df_matrix.columns = pd.Index(labels)
            return df_matrix
        except Exception as e:
            logger.error(f"Error creating distance matrix DataFrame: {e}")
            # Return empty DataFrame on error
            return pd.DataFrame()
    
    def calculate_pairwise_distances(self, pdb_data: Dict[str, Any], chain_id: Optional[str] = None) -> Dict[str, Any]:
        """
        Calculate all pairwise alpha carbon distances (optional feature)
        
        Args:
            pdb_data: Parsed PDB structure data
            chain_id: Specific chain to analyze (if None, analyzes all chains)
            
        Returns:
            Dictionary containing pairwise distance analysis results
        """
        
        try:
            results = {
                'pairwise_distances': {},
                'distance_matrices': {},
                'statistics': {}
            }
            
            chains_to_analyze = [chain_id] if chain_id else [chain['chain_id'] for chain in pdb_data.get('chains', []) if chain.get('chain_type') == 'Protein']
            
            for target_chain in chains_to_analyze:
                ca_coords = self._extract_ca_coordinates(pdb_data, target_chain)
                
                if len(ca_coords) < 2:
                    continue
                
                # Calculate pairwise distance matrix
                n_residues = len(ca_coords)
                distance_matrix = np.zeros((n_residues, n_residues))
                pairwise_list = []
                
                for i in range(n_residues):
                    for j in range(i + 1, n_residues):
                        coord1 = np.array(ca_coords[i])
                        coord2 = np.array(ca_coords[j])
                        distance = np.linalg.norm(coord2 - coord1)
                        
                        distance_matrix[i, j] = distance
                        distance_matrix[j, i] = distance  # Symmetric matrix
                        
                        pairwise_list.append({
                            'residue_i': i + 1,
                            'residue_j': j + 1,
                            'distance': float(distance)
                        })
                
                results['pairwise_distances'][target_chain] = pairwise_list
                results['distance_matrices'][target_chain] = distance_matrix.tolist()
                results['statistics'][target_chain] = self._calculate_distance_statistics([d['distance'] for d in pairwise_list])
            
            logger.info(f"Pairwise distance analysis completed for chains: {chains_to_analyze}")
            return results
            
        except Exception as e:
            logger.error(f"Pairwise distance analysis failed: {str(e)}")
            return {'error': str(e)}