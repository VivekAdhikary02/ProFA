"""
Sequence analysis module for protein sequence characterization.
Implements various algorithms for analyzing protein sequences and their properties.
"""

import numpy as np
import logging
from typing import Dict, List, Any, Optional, Tuple
from collections import Counter
import re

logger = logging.getLogger(__name__)

class SequenceAnalyzer:
    """Class for performing sequence analysis of protein structures"""
    
    def __init__(self):
        """Initialize the sequence analyzer"""
        
        # Amino acid properties
        self.aa_properties = {
            'molecular_weights': {
                'A': 89.09, 'R': 174.20, 'N': 132.12, 'D': 133.10, 'C': 121.16,
                'Q': 146.15, 'E': 147.13, 'G': 75.07, 'H': 155.16, 'I': 131.17,
                'L': 131.17, 'K': 146.19, 'M': 149.21, 'F': 165.19, 'P': 115.13,
                'S': 105.09, 'T': 119.12, 'W': 204.23, 'Y': 181.19, 'V': 117.15
            },
            'hydropathy_scale': {  # Kyte-Doolittle scale
                'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
                'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
                'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
                'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
            },
            'pka_values': {  # Approximate pKa values for ionizable groups
                'D': 3.9, 'E': 4.3, 'H': 6.0, 'C': 8.3, 'Y': 10.9,
                'K': 10.5, 'R': 12.5, 'N_terminus': 9.6, 'C_terminus': 2.3
            },
            'instability_weights': {
                'A': {'A': 1.0, 'T': -0.7, 'S': 1.0, 'G': -0.5},
                'R': {'H': 0.2, 'K': -0.3, 'D': -2.5, 'E': -2.5},
                # Simplified version - full table would be much larger
            }
        }
        
        # Classification groups
        self.aa_groups = {
            'hydrophobic': set('AILMFWYV'),
            'hydrophilic': set('NQST'),
            'positive': set('RKH'),
            'negative': set('DE'),
            'aromatic': set('FWY'),
            'aliphatic': set('AILV'),
            'small': set('AGST'),
            'large': set('FRWY')
        }
    
    def extract_sequences(self, pdb_data: Dict[str, Any]) -> List[Dict[str, Any]]:
        """
        Extract protein sequences from PDB data
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            List of dictionaries containing sequence information for each chain
        """
        
        try:
            sequences = []
            chains = pdb_data.get('chains', [])
            
            for chain in chains:
                if chain.get('chain_type') == 'Protein' and chain.get('sequence'):
                    sequence_data = {
                        'chain_id': chain['chain_id'],
                        'sequence': chain['sequence'],
                        'length': len(chain['sequence']),
                        'molecular_weight': self._calculate_molecular_weight(chain['sequence']),
                        'first_residue': chain.get('first_residue', 1),
                        'last_residue': chain.get('last_residue', len(chain['sequence']))
                    }
                    sequences.append(sequence_data)
            
            logger.info(f"Extracted {len(sequences)} protein sequences")
            return sequences
            
        except Exception as e:
            logger.error(f"Sequence extraction failed: {str(e)}")
            return []
    
    def analyze_composition(self, sequence: str) -> Dict[str, int]:
        """
        Analyze amino acid composition of a sequence
        
        Args:
            sequence: Protein sequence string
            
        Returns:
            Dictionary with amino acid counts
        """
        
        # Standard amino acids
        standard_aas = 'ACDEFGHIKLMNPQRSTVWY'
        
        composition = {}
        for aa in standard_aas:
            composition[aa] = sequence.count(aa)
        
        # Count unknown residues
        unknown_count = len([aa for aa in sequence if aa not in standard_aas])
        if unknown_count > 0:
            composition['X'] = unknown_count
        
        return composition
    
    def calculate_properties(self, sequence: str) -> Dict[str, float]:
        """
        Calculate physicochemical properties of a protein sequence
        
        Args:
            sequence: Protein sequence string
            
        Returns:
            Dictionary containing calculated properties
        """
        
        try:
            properties = {
                'molecular_weight': self._calculate_molecular_weight(sequence),
                'isoelectric_point': self._calculate_isoelectric_point(sequence),
                'instability_index': self._calculate_instability_index(sequence),
                'aliphatic_index': self._calculate_aliphatic_index(sequence),
                'gravy_score': self._calculate_gravy(sequence),
                'aromaticity': self._calculate_aromaticity(sequence),
                'extinction_coefficient': self._calculate_extinction_coefficient(sequence),
                'half_life': self._estimate_half_life(sequence)
            }
            
            return properties
            
        except Exception as e:
            logger.error(f"Property calculation failed: {str(e)}")
            return {}
    
    def hydropathy_profile(self, sequence: str, window_size: int = 9) -> List[float]:
        """
        Calculate hydropathy profile using sliding window
        
        Args:
            sequence: Protein sequence string
            window_size: Size of sliding window (default: 9)
            
        Returns:
            List of hydropathy scores
        """
        
        try:
            if window_size % 2 == 0:
                window_size += 1  # Ensure odd window size
            
            half_window = window_size // 2
            profile = []
            
            for i in range(len(sequence)):
                start = max(0, i - half_window)
                end = min(len(sequence), i + half_window + 1)
                window_seq = sequence[start:end]
                
                # Calculate average hydropathy for window
                hydropathy_sum = 0
                valid_residues = 0
                
                for aa in window_seq:
                    if aa in self.aa_properties['hydropathy_scale']:
                        hydropathy_sum += self.aa_properties['hydropathy_scale'][aa]
                        valid_residues += 1
                
                if valid_residues > 0:
                    avg_hydropathy = hydropathy_sum / valid_residues
                else:
                    avg_hydropathy = 0.0
                
                profile.append(avg_hydropathy)
            
            return profile
            
        except Exception as e:
            logger.error(f"Hydropathy profile calculation failed: {str(e)}")
            return []
    
    def find_motifs(self, sequence: str) -> Dict[str, List[Dict]]:
        """
        Find common protein motifs in sequence
        
        Args:
            sequence: Protein sequence string
            
        Returns:
            Dictionary containing found motifs and their positions
        """
        
        motifs = {
            'N_glycosylation': {'pattern': r'N[^P][ST][^P]', 'description': 'N-linked glycosylation site'},
            'PKC_phosphorylation': {'pattern': r'[ST].[RK]', 'description': 'Protein kinase C phosphorylation'},
            'CK2_phosphorylation': {'pattern': r'[ST].{2}[DE]', 'description': 'Casein kinase II phosphorylation'},
            'Nuclear_localization': {'pattern': r'[RK][RK].{1,2}[RK][RK]', 'description': 'Nuclear localization signal'},
            'Leucine_zipper': {'pattern': r'L.{6}L.{6}L.{6}L', 'description': 'Leucine zipper motif'},
            'Helix_turn_helix': {'pattern': r'[RK].{15,25}[RK]', 'description': 'Helix-turn-helix motif'},
            'Zinc_finger': {'pattern': r'C.{2,4}C.{12}H.{3,5}H', 'description': 'Zinc finger motif'}
        }
        
        found_motifs = {}
        
        try:
            for motif_name, motif_info in motifs.items():
                pattern = motif_info['pattern']
                matches = []
                
                for match in re.finditer(pattern, sequence):
                    matches.append({
                        'start': match.start() + 1,  # 1-based indexing
                        'end': match.end(),
                        'sequence': match.group(),
                        'description': motif_info['description']
                    })
                
                if matches:
                    found_motifs[motif_name] = matches
            
            return found_motifs
            
        except Exception as e:
            logger.error(f"Motif finding failed: {str(e)}")
            return {}
    
    def predict_disorder(self, sequence: str) -> Dict[str, Any]:
        """
        Predict disordered regions using simplified algorithm
        
        Args:
            sequence: Protein sequence string
            
        Returns:
            Dictionary containing disorder prediction results
        """
        
        try:
            # Simplified disorder prediction based on amino acid composition
            disorder_promoting = set('PQSAGREK')  # Simplified set
            order_promoting = set('FYWILVMC')
            
            window_size = 21
            disorder_scores = []
            
            for i in range(len(sequence)):
                start = max(0, i - window_size // 2)
                end = min(len(sequence), i + window_size // 2 + 1)
                window = sequence[start:end]
                
                disorder_count = sum(1 for aa in window if aa in disorder_promoting)
                order_count = sum(1 for aa in window if aa in order_promoting)
                total = len(window)
                
                if total > 0:
                    disorder_score = (disorder_count - order_count) / total
                else:
                    disorder_score = 0.0
                
                disorder_scores.append(disorder_score)
            
            # Identify disordered regions (score > threshold)
            threshold = 0.1
            disordered_regions = []
            in_region = False
            region_start = 0
            
            for i, score in enumerate(disorder_scores):
                if score > threshold and not in_region:
                    region_start = i + 1  # 1-based indexing
                    in_region = True
                elif score <= threshold and in_region:
                    disordered_regions.append({
                        'start': region_start,
                        'end': i,
                        'length': i - region_start + 1
                    })
                    in_region = False
            
            # Close last region if needed
            if in_region:
                disordered_regions.append({
                    'start': region_start,
                    'end': len(sequence),
                    'length': len(sequence) - region_start + 1
                })
            
            results = {
                'disorder_scores': disorder_scores,
                'disordered_regions': disordered_regions,
                'disorder_percentage': (sum(1 for s in disorder_scores if s > threshold) / len(disorder_scores)) * 100,
                'method': 'Simplified composition-based prediction'
            }
            
            return results
            
        except Exception as e:
            logger.error(f"Disorder prediction failed: {str(e)}")
            return {}
    
    def _calculate_molecular_weight(self, sequence: str) -> float:
        """Calculate molecular weight of protein sequence"""
        
        total_weight = 0.0
        
        for aa in sequence:
            if aa in self.aa_properties['molecular_weights']:
                total_weight += self.aa_properties['molecular_weights'][aa]
            else:
                total_weight += 110.0  # Average amino acid weight
        
        # Subtract water molecules for peptide bonds
        water_weight = 18.015
        if len(sequence) > 1:
            total_weight -= (len(sequence) - 1) * water_weight
        
        return total_weight
    
    def _calculate_isoelectric_point(self, sequence: str) -> float:
        """Calculate isoelectric point using bisection method"""
        
        def net_charge_at_ph(ph):
            charge = 0.0
            
            # N-terminus
            charge += 1 / (1 + 10**(ph - self.aa_properties['pka_values']['N_terminus']))
            
            # C-terminus
            charge -= 1 / (1 + 10**(self.aa_properties['pka_values']['C_terminus'] - ph))
            
            # Ionizable side chains
            for aa in sequence:
                if aa in self.aa_properties['pka_values']:
                    pka = self.aa_properties['pka_values'][aa]
                    if aa in 'RKH':  # Positive
                        charge += 1 / (1 + 10**(ph - pka))
                    elif aa in 'DECY':  # Negative
                        charge -= 1 / (1 + 10**(pka - ph))
            
            return charge
        
        # Bisection method to find pI
        ph_low, ph_high = 0.0, 14.0
        tolerance = 0.01
        
        while ph_high - ph_low > tolerance:
            ph_mid = (ph_low + ph_high) / 2
            charge = net_charge_at_ph(ph_mid)
            
            if charge > 0:
                ph_low = ph_mid
            else:
                ph_high = ph_mid
        
        return (ph_low + ph_high) / 2
    
    def _calculate_instability_index(self, sequence: str) -> float:
        """Calculate instability index (simplified version)"""
        
        # This is a simplified version of the instability index
        # Full implementation would require complete DIWV table
        
        if len(sequence) < 2:
            return 0.0
        
        instability_sum = 0.0
        pair_count = 0
        
        # Use simplified weights for common amino acid pairs
        unstable_pairs = {
            ('D', 'P'): 100, ('P', 'P'): 150, ('D', 'D'): 80,
            ('R', 'P'): 120, ('P', 'G'): 90, ('G', 'P'): 90
        }
        
        for i in range(len(sequence) - 1):
            pair = (sequence[i], sequence[i + 1])
            if pair in unstable_pairs:
                instability_sum += unstable_pairs[pair]
            else:
                instability_sum += 50  # Default stability value
            pair_count += 1
        
        if pair_count > 0:
            instability_index = instability_sum / pair_count
        else:
            instability_index = 0.0
        
        return instability_index
    
    def _calculate_aliphatic_index(self, sequence: str) -> float:
        """Calculate aliphatic index"""
        
        if not sequence:
            return 0.0
        
        # Aliphatic amino acids with their relative volumes
        a_count = sequence.count('A')
        v_count = sequence.count('V')
        i_count = sequence.count('I')
        l_count = sequence.count('L')
        
        aliphatic_index = (a_count + 2.9 * v_count + 3.9 * (i_count + l_count)) / len(sequence) * 100
        
        return aliphatic_index
    
    def _calculate_gravy(self, sequence: str) -> float:
        """Calculate Grand Average of Hydropathy (GRAVY)"""
        
        if not sequence:
            return 0.0
        
        hydropathy_sum = 0.0
        valid_residues = 0
        
        for aa in sequence:
            if aa in self.aa_properties['hydropathy_scale']:
                hydropathy_sum += self.aa_properties['hydropathy_scale'][aa]
                valid_residues += 1
        
        if valid_residues > 0:
            return hydropathy_sum / valid_residues
        else:
            return 0.0
    
    def _calculate_aromaticity(self, sequence: str) -> float:
        """Calculate aromaticity (fraction of aromatic residues)"""
        
        if not sequence:
            return 0.0
        
        aromatic_count = sum(1 for aa in sequence if aa in self.aa_groups['aromatic'])
        return aromatic_count / len(sequence)
    
    def _calculate_extinction_coefficient(self, sequence: str) -> float:
        """Calculate extinction coefficient at 280nm"""
        
        # Extinction coefficients for aromatic amino acids
        tyr_coeff = 1490  # M^-1 cm^-1
        trp_coeff = 5500  # M^-1 cm^-1
        cys_coeff = 125   # M^-1 cm^-1 (disulfide bonds)
        
        tyr_count = sequence.count('Y')
        trp_count = sequence.count('W')
        cys_count = sequence.count('C')
        
        # Assume all cysteines form disulfide bonds
        extinction_coeff = (tyr_count * tyr_coeff + 
                          trp_count * trp_coeff + 
                          (cys_count // 2) * cys_coeff)
        
        return extinction_coeff
    
    def _estimate_half_life(self, sequence: str) -> float:
        """Estimate protein half-life based on N-terminal residue"""
        
        # N-end rule half-lives (hours) for mammalian cells
        half_lives = {
            'M': 30, 'G': 30, 'A': 4.4, 'S': 1.9, 'T': 7.2, 'V': 100,
            'C': 1.9, 'I': 30, 'L': 5.5, 'N': 1.4, 'Q': 0.8, 'H': 3.5,
            'K': 1.3, 'D': 1.1, 'E': 1.0, 'R': 1.0, 'P': 20, 'F': 1.1,
            'W': 2.8, 'Y': 2.8
        }
        
        if sequence and sequence[0] in half_lives:
            return half_lives[sequence[0]]
        else:
            return 10.0  # Default estimate
