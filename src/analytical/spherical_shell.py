"""Degenerate benchmark solver: Uniform ferromagnetic spherical shell in a uniform field.

Solves the exact 3-region magnetostatic Laplace boundary-value problem for a concentric
ferromagnetic spherical shell (inner radius R1, outer radius R2, relative permeability mu_r)
immersed in a uniform background geomagnetic field B0.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict
import numpy as np


@dataclass
class SphericalShellSolver:
    """Analytical magnetostatic model for a concentric spherical shell (radii R1 < R2)."""

    outer_radius_r2: float
    thickness_d: float
    relative_permeability: float

    def __post_init__(self) -> None:
        if self.outer_radius_r2 <= 0:
            raise ValueError("Outer radius R2 must be positive.")
        if not (0.0 <= self.thickness_d < self.outer_radius_r2):
            raise ValueError("Thickness d must satisfy 0 <= d < R2.")
        if self.relative_permeability < 1.0:
            raise ValueError("Relative permeability mu_r must be >= 1.0.")

    @property
    def inner_radius_r1(self) -> float:
        return self.outer_radius_r2 - self.thickness_d

    def boundary_coefficients(self) -> Dict[str, float]:
        """Compute normalized 3-region scalar potential coefficients for unit field B0 = 1.

        With Phi(r) = u(r) * (b0_hat . r_hat) and background potential Phi_0 = -B0 * r * cos(theta):
          - Region 1 (r < R1):       Phi^(1) = A * r * cos(theta)
          - Region 2 (R1 <= r <= R2): Phi^(2) = (B * r + C / r^2) * cos(theta)
          - Region 3 (r > R2):       Phi^(3) = (-r + alpha / r^2) * B0 * cos(theta)
        """
        r1 = self.inner_radius_r1
        r2 = self.outer_radius_r2
        mu_r = self.relative_permeability
        q3 = (r1 / r2) ** 3

        denom = (2.0 * mu_r + 1.0) * (mu_r + 2.0) - 2.0 * ((mu_r - 1.0) ** 2) * q3
        alpha_dipole = (r2**3) * (2.0 * mu_r + 1.0) * (mu_r - 1.0) * (1.0 - q3) / denom
        b_coeff = -3.0 * (2.0 * mu_r + 1.0) / denom
        c_coeff = ((mu_r - 1.0) / (2.0 * mu_r + 1.0)) * (r1**3) * b_coeff
        a_coeff = -9.0 * mu_r / denom

        return {
            "A_cavity": float(a_coeff),
            "B_shell": float(b_coeff),
            "C_shell_m3": float(c_coeff),
            "alpha_dipole_m3": float(alpha_dipole),
            "cavity_shielding_factor": float(-a_coeff),
        }

    def solve_induced_field(
        self,
        points_xyz: np.ndarray,
        b0_vector_nT: np.ndarray,
    ) -> np.ndarray:
        """Compute induced magnetic anomaly (dBx, dBy, dBz) in nT at query points (N, 3).

        Supports points in all three regions (cavity r < R1, shell wall R1 <= r <= R2,
        and exterior space r > R2). In all regions, dB = B_total - B0.
        """
        pts = np.atleast_2d(points_xyz).astype(float)
        b0 = np.asarray(b0_vector_nT, dtype=float).reshape(3)

        coeffs = self.boundary_coefficients()
        r1 = self.inner_radius_r1
        r2 = self.outer_radius_r2
        mu_r = self.relative_permeability

        r_norm = np.linalg.norm(pts, axis=1)
        delta_b = np.zeros_like(pts)

        # 1. Exterior space (r > R2): exact dipole anomaly
        mask_ext = r_norm >= r2
        if np.any(mask_ext):
            p_ext = pts[mask_ext]
            r_ext = r_norm[mask_ext][:, None]
            r_hat = p_ext / r_ext
            b0_dot_rhat = np.sum(r_hat * b0[None, :], axis=1, keepdims=True)
            alpha = coeffs["alpha_dipole_m3"]
            delta_b[mask_ext] = alpha * (3.0 * b0_dot_rhat * r_hat - b0[None, :]) / (r_ext**3)

        # 2. Shell wall (R1 <= r < R2): B = -mu_r * grad(Phi^(2))
        mask_shell = (r_norm >= r1) & (r_norm < r2)
        if np.any(mask_shell):
            p_sh = pts[mask_shell]
            r_sh = r_norm[mask_shell][:, None]
            r_hat = p_sh / r_sh
            b0_dot_rhat = np.sum(r_hat * b0[None, :], axis=1, keepdims=True)
            b_c = coeffs["B_shell"]
            c_c = coeffs["C_shell_m3"]
            b_total_sh = mu_r * (
                -b_c * b0[None, :] + c_c * (3.0 * b0_dot_rhat * r_hat - b0[None, :]) / (r_sh**3)
            )
            delta_b[mask_shell] = b_total_sh - b0[None, :]

        # 3. Interior cavity (r < R1): uniform shielded field B = -A * B0
        mask_cav = r_norm < r1
        if np.any(mask_cav):
            a_c = coeffs["A_cavity"]
            b_total_cav = -a_c * b0[None, :]
            delta_b[mask_cav] = b_total_cav - b0[None, :]

        return delta_b
