"""
Structural analysis module for protein structure characterization.

Reports two whole-structure geometric descriptors computed over all atoms of
the analysed model (protein, hetero groups and water):

* radius of gyration about the unweighted geometric centroid
* convex-hull surface area (not a solvent-accessible surface area)
"""

import logging
from typing import Any, Dict

import numpy as np
from scipy.spatial import ConvexHull

logger = logging.getLogger(__name__)

# Parameters of the atom-count approximation used when no hull can be built
FALLBACK_ATOMIC_RADIUS = 2.0   # Angstrom
FALLBACK_PACKING_FACTOR = 0.7


class StructuralAnalyzer:
    """Class for performing geometric analysis of protein structures"""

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
                'surface_area_method': 'convex hull',
                'geometric_centroid': [0.0, 0.0, 0.0],
                'atom_count': 0,
                'method': 'Geometric Calculations'
            }

            atoms = pdb_data.get('coordinates', {}).get('atoms', [])

            if not atoms:
                return results

            coords = np.array([atom['coordinates'] for atom in atoms], dtype=float)
            results['atom_count'] = len(coords)

            # Unweighted geometric centroid (arithmetic mean of coordinates)
            geometric_centroid = np.mean(coords, axis=0)
            results['geometric_centroid'] = geometric_centroid.tolist()

            # Radius of gyration: Rg = sqrt( (1/N) * sum |r_i - r_c|^2 )
            centered_coords = coords - geometric_centroid
            results['radius_of_gyration'] = float(np.sqrt(np.mean(np.sum(centered_coords ** 2, axis=1))))

            # Convex-hull surface area (atom-count approximation if no hull)
            area, method = self._convex_hull_surface_area(coords)
            results['surface_area'] = area
            results['surface_area_method'] = method

            logger.info("Geometric analysis completed successfully")
            return results

        except Exception as e:
            logger.error(f"Geometric analysis failed: {str(e)}")
            return {'error': str(e)}

    @staticmethod
    def _atom_count_surface_area(n_atoms: int) -> float:
        """SA = 4 * pi * r^2 * N_atoms * 0.7"""
        return float(4 * np.pi * (FALLBACK_ATOMIC_RADIUS ** 2) * n_atoms * FALLBACK_PACKING_FACTOR)

    def _convex_hull_surface_area(self, coords: np.ndarray):
        """
        Area of the convex hull enclosing all atomic coordinates (SciPy/Qhull).

        If a hull cannot be constructed (fewer than four points or degenerate,
        e.g. coplanar, geometry) the atom-count approximation is returned.
        """

        if len(coords) < 4:
            return self._atom_count_surface_area(len(coords)), 'atom-count approximation'

        try:
            hull = ConvexHull(coords)
            return float(hull.area), 'convex hull'
        except Exception:
            return self._atom_count_surface_area(len(coords)), 'atom-count approximation'
