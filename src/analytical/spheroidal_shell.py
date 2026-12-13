"""Core analytical model: Confocal prolate spheroidal ferromagnetic shell in a uniform field.

Prolate spheroidal coordinate convention (major axis aligned with submarine x-axis):
    x = f * xi * eta
    y = f * sqrt((xi^2 - 1) * (1 - eta^2)) * cos(phi)
    z = f * sqrt((xi^2 - 1) * (1 - eta^2)) * sin(phi)
where:
    xi  in [1, +inf)   : radial-like confocal spheroid coordinate (cosh(mu))
    eta in [-1, 1]     : angular-like hyperboloid coordinate (cos(nu))
    phi in [0, 2*pi)   : azimuthal angle in the y-z transverse plane
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict
import numpy as np


@dataclass
class ConfocalSpheroidalShellSolver:
    """Confocal prolate spheroidal shell magnetostatic solver framework."""

    outer_semi_major_a2: float
    outer_semi_minor_b2: float
    equatorial_thickness_d: float
    relative_permeability: float

    def __post_init__(self) -> None:
        if self.outer_semi_major_a2 <= self.outer_semi_minor_b2:
            raise ValueError("Prolate spheroid requires a2 > b2.")
        if not (0.0 < self.equatorial_thickness_d < self.outer_semi_minor_b2):
            raise ValueError("Equatorial thickness d must satisfy 0 < d < b2.")

    @property
    def focal_distance_f(self) -> float:
        """Semi-focal distance f = sqrt(a2^2 - b2^2)."""
        return float(np.sqrt(self.outer_semi_major_a2**2 - self.outer_semi_minor_b2**2))

    @property
    def inner_semi_minor_b1(self) -> float:
        """Confocal inner spheroid semi-minor axis matched at the equator (eta = 0)."""
        return self.outer_semi_minor_b2 - self.equatorial_thickness_d

    @property
    def inner_semi_major_a1(self) -> float:
        """Confocal inner spheroid semi-major axis a1 = sqrt(f^2 + b1^2)."""
        return float(np.sqrt(self.focal_distance_f**2 + self.inner_semi_minor_b1**2))

    @property
    def xi_outer(self) -> float:
        """Outer spheroid radial coordinate xi_2 = a2 / f."""
        return self.outer_semi_major_a2 / self.focal_distance_f

    @property
    def xi_inner(self) -> float:
        """Inner confocal spheroid radial coordinate xi_1 = a1 / f."""
        return self.inner_semi_major_a1 / self.focal_distance_f

    def geometry_summary(self) -> Dict[str, float]:
        """Return derived confocal geometry parameters for sync with COMSOL / Ansys."""
        return {
            "a2_outer_m": self.outer_semi_major_a2,
            "b2_outer_m": self.outer_semi_minor_b2,
            "a1_inner_confocal_m": self.inner_semi_major_a1,
            "b1_inner_confocal_m": self.inner_semi_minor_b1,
            "focal_distance_f_m": self.focal_distance_f,
            "xi_1_inner": self.xi_inner,
            "xi_2_outer": self.xi_outer,
            "equatorial_thickness_m": self.equatorial_thickness_d,
            "polar_thickness_m": self.outer_semi_major_a2 - self.inner_semi_major_a1,
        }

    def cartesian_to_spheroidal(self, points_xyz: np.ndarray) -> np.ndarray:
        """Convert Cartesian ship coordinates (x, y, z) to (xi, eta, phi).

        Uses exact closed-form distance sum/difference to the two foci (+f, 0, 0) and (-f, 0, 0).
        """
        pts = np.atleast_2d(points_xyz).astype(float)
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        f = self.focal_distance_f
        rho_sq = y**2 + z**2

        r1 = np.sqrt((x + f) ** 2 + rho_sq)
        r2 = np.sqrt((x - f) ** 2 + rho_sq)

        xi = np.maximum((r1 + r2) / (2.0 * f), 1.0)
        eta = np.clip((r1 - r2) / (2.0 * f), -1.0, 1.0)
        phi = np.mod(np.arctan2(z, y), 2.0 * np.pi)
        return np.column_stack([xi, eta, phi])

    def solve_induced_field(
        self,
        points_xyz: np.ndarray,
        b0_ship_nT: np.ndarray,
    ) -> np.ndarray:
        """Compute 3D induced magnetic anomaly (dBx, dBy, dBz) in nT at query points (N, 3).

        TODO(Phase-2):
        1. Solve 4x4 boundary linear system for longitudinal magnetization (m = 0, Bx0).
        2. Solve 4x4 boundary linear system for transverse magnetization (m = 1, By0 & Bz0).
        3. Evaluate exterior scalar potential gradient -mu0 * grad(Phi_ind) in (xi, eta, phi)
           and project onto Cartesian unit vectors.
        """
        raise NotImplementedError(
            "Phase-2 task: implement Legendre P_1 / Q_1 boundary solver for confocal spheroidal shell."
        )
