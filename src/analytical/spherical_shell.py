"""Degenerate benchmark solver: Uniform ferromagnetic spherical shell in a uniform field.

Used in Phase 2 & Phase 3 as the closed-form validation baseline before moving to
high-aspect-ratio prolate spheroidal shells.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class SphericalShellSolver:
    """Analytical magnetostatic model for a concentric spherical shell (radii R1 < R2)."""

    outer_radius_r2: float
    thickness_d: float
    relative_permeability: float

    @property
    def inner_radius_r1(self) -> float:
        r1 = self.outer_radius_r2 - self.thickness_d
        if r1 <= 0:
            raise ValueError("Inner radius R1 must be positive.")
        return r1

    def solve_induced_field(
        self,
        points_xyz: np.ndarray,
        b0_vector_nT: np.ndarray,
    ) -> np.ndarray:
        """Compute induced magnetic anomaly (dBx, dBy, dBz) in nT at query points (N, 3).

        TODO(Phase-2): Implement three-region spherical Laplace boundary solution
        (interior cavity r < R1, shell wall R1 <= r <= R2, exterior dipole field r > R2).
        """
        raise NotImplementedError(
            "Phase-2 task: implement concentric spherical shell analytical field solver."
        )
