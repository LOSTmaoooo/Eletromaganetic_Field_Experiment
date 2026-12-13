"""Core analytical model: Confocal prolate spheroidal ferromagnetic shell in a uniform field.

Solves the exact 3D magnetostatic Laplace boundary-value problem in prolate spheroidal
coordinates (xi, eta, phi) with major axis aligned along the submarine x-axis:
    x = f * xi * eta
    y = f * sqrt((xi^2 - 1) * (1 - eta^2)) * cos(phi)
    z = f * sqrt((xi^2 - 1) * (1 - eta^2)) * sin(phi)

By linear superposition, an arbitrary uniform background field B0 = (Bx0, By0, Bz0) is
decomposed into:
  1. Longitudinal axisymmetric magnetization (m = 0, excited by Bx0);
  2. Transverse orthogonal magnetizations (m = 1, excited by By0 and Bz0).

Exterior induced potential is evaluated via a singularity-free Cartesian-Spheroidal representation:
    Phi_ind(x, y, z) = D_x * F_L(xi) * x + F_T(xi) * (D_y * y + D_z * z)
which is C^infinity smooth everywhere outside the outer hull (including along the x-axis).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple
import numpy as np


def _q1_and_derivatives(xi: np.ndarray | float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate Legendre function of the second kind Q_1(xi), Q_1'(xi), and Q_1''(xi) for xi > 1."""
    xi_arr = np.asarray(xi, dtype=float)
    log_term = np.log((xi_arr + 1.0) / (xi_arr - 1.0))
    xi2_m1 = xi_arr**2 - 1.0

    q1 = 0.5 * xi_arr * log_term - 1.0
    dq1 = 0.5 * log_term - xi_arr / xi2_m1
    ddq1 = (2.0 * q1 - 2.0 * xi_arr * dq1) / xi2_m1
    return q1, dq1, ddq1


def _transverse_radial_basis(xi: float) -> Tuple[float, float, float, float]:
    """Evaluate m=1 radial basis functions p_11(xi), p_11'(xi), q_11(xi), q_11'(xi) at scalar xi > 1.

    p_11(xi) = sqrt(xi^2 - 1)
    q_11(xi) = sqrt(xi^2 - 1) * Q_1'(xi)
    """
    s = float(np.sqrt(xi**2 - 1.0))
    q1, dq1, _ = _q1_and_derivatives(xi)
    q1_f = float(q1)
    dq1_f = float(dq1)

    p11 = s
    dp11 = xi / s
    q11 = s * dq1_f
    dq11 = (2.0 * q1_f - xi * dq1_f) / s
    return p11, dp11, q11, dq11


@dataclass
class ConfocalSpheroidalShellSolver:
    """Exact analytical magnetostatic solver for a confocal prolate spheroidal shell."""

    outer_semi_major_a2: float
    outer_semi_minor_b2: float
    equatorial_thickness_d: float
    relative_permeability: float

    def __post_init__(self) -> None:
        if self.outer_semi_major_a2 <= self.outer_semi_minor_b2:
            raise ValueError("Prolate spheroid requires a2 > b2.")
        if not (0.0 <= self.equatorial_thickness_d < self.outer_semi_minor_b2):
            raise ValueError("Equatorial thickness d must satisfy 0 <= d < b2.")
        if self.relative_permeability < 1.0:
            raise ValueError("Relative permeability mu_r must be >= 1.0.")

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
        """Convert Cartesian ship coordinates (x, y, z) to (xi, eta, phi)."""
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

    def _solve_longitudinal_unit_system(self) -> Tuple[float, float, float, float]:
        """Solve 4x4 boundary linear system for unit longitudinal field Bx0 = 1."""
        if self.equatorial_thickness_d == 0.0 or self.relative_permeability == 1.0:
            return -self.focal_distance_f, -self.focal_distance_f, 0.0, 0.0

        xi1 = self.xi_inner
        xi2 = self.xi_outer
        mu_r = self.relative_permeability
        f = self.focal_distance_f

        q1_1, dq1_1, _ = _q1_and_derivatives(xi1)
        q1_2, dq1_2, _ = _q1_and_derivatives(xi2)
        q1_1, dq1_1 = float(q1_1), float(dq1_1)
        q1_2, dq1_2 = float(q1_2), float(dq1_2)

        p1_1, dp1_1 = xi1, 1.0
        p1_2, dp1_2 = xi2, 1.0

        mat = np.array(
            [
                [p1_1, -p1_1, -q1_1, 0.0],
                [dp1_1, -mu_r * dp1_1, -mu_r * dq1_1, 0.0],
                [0.0, p1_2, q1_2, -q1_2],
                [0.0, mu_r * dp1_2, mu_r * dq1_2, -dq1_2],
            ],
            dtype=float,
        )
        rhs = np.array([0.0, 0.0, -f * p1_2, -f * dp1_2], dtype=float)
        a0, b0, c0, d0 = np.linalg.solve(mat, rhs)
        return float(a0), float(b0), float(c0), float(d0)

    def _solve_transverse_unit_system(self) -> Tuple[float, float, float, float]:
        """Solve 4x4 boundary linear system for unit transverse field By0 = 1 (or Bz0 = 1)."""
        if self.equatorial_thickness_d == 0.0 or self.relative_permeability == 1.0:
            return -self.focal_distance_f, -self.focal_distance_f, 0.0, 0.0

        xi1 = self.xi_inner
        xi2 = self.xi_outer
        mu_r = self.relative_permeability
        f = self.focal_distance_f

        p11_1, dp11_1, q11_1, dq11_1 = _transverse_radial_basis(xi1)
        p11_2, dp11_2, q11_2, dq11_2 = _transverse_radial_basis(xi2)

        mat = np.array(
            [
                [p11_1, -p11_1, -q11_1, 0.0],
                [dp11_1, -mu_r * dp11_1, -mu_r * dq11_1, 0.0],
                [0.0, p11_2, q11_2, -q11_2],
                [0.0, mu_r * dp11_2, mu_r * dq11_2, -dq11_2],
            ],
            dtype=float,
        )
        rhs = np.array([0.0, 0.0, -f * p11_2, -f * dp11_2], dtype=float)
        a1, b1, c1, d1 = np.linalg.solve(mat, rhs)
        return float(a1), float(b1), float(c1), float(d1)

    def effective_dipole_polarizability_m3(self) -> Dict[str, float]:
        """Return far-field equivalent magnetic dipole polarizabilities (alpha_x, alpha_y, alpha_z).

        As r -> inf (xi -> r / f):
          - D0_unit * F_L(xi) * x  -> (D0_unit * f^2 / 3) * x / r^3
          - D1_unit * F_T(xi) * y  -> (-2 * D1_unit * f^2 / 3) * y / r^3
        So Phi_ind -> (alpha_x * Bx0 * x + alpha_y * By0 * y + alpha_z * Bz0 * z) / r^3.
        """
        _, _, _, d0_u = self._solve_longitudinal_unit_system()
        _, _, _, d1_u = self._solve_transverse_unit_system()
        f2 = self.focal_distance_f**2
        alpha_l = d0_u * f2 / 3.0
        alpha_t = -2.0 * d1_u * f2 / 3.0
        return {
            "alpha_longitudinal_m3": float(alpha_l),
            "alpha_transverse_m3": float(alpha_t),
            "anisotropy_ratio": float(alpha_l / alpha_t) if abs(alpha_t) > 0 else np.inf,
        }

    def solve_induced_field(
        self,
        points_xyz: np.ndarray,
        b0_ship_nT: np.ndarray,
    ) -> np.ndarray:
        """Compute exact 3D induced magnetic anomaly (dBx, dBy, dBz) in nT at query points (N, 3).

        Supports exterior space (xi >= xi_2), shell wall (xi_1 <= xi < xi_2), and
        interior cavity (1 <= xi < xi_1).
        """
        pts = np.atleast_2d(points_xyz).astype(float)
        b0 = np.asarray(b0_ship_nT, dtype=float).reshape(3)

        a0_u, b0_u, c0_u, d0_u = self._solve_longitudinal_unit_system()
        a1_u, b1_u, c1_u, d1_u = self._solve_transverse_unit_system()

        f = self.focal_distance_f
        xi1 = self.xi_inner
        xi2 = self.xi_outer
        mu_r = self.relative_permeability

        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        rho_sq = y**2 + z**2
        r1 = np.sqrt((x + f) ** 2 + rho_sq)
        r2 = np.sqrt((x - f) ** 2 + rho_sq)
        xi = np.maximum((r1 + r2) / (2.0 * f), 1.0)

        delta_b = np.zeros_like(pts)

        # Helper: evaluate gradient of [c_L * F_L(xi) * x + F_T(xi) * (c_Ty * y + c_Tz * z)]
        def _grad_q_potential(
            x_s: np.ndarray,
            y_s: np.ndarray,
            z_s: np.ndarray,
            xi_s: np.ndarray,
            c_l: float,
            c_ty: float,
            c_tz: float,
        ) -> np.ndarray:
            q1, dq1, ddq1 = _q1_and_derivatives(xi_s)
            f_l = q1 / (f * xi_s)
            df_l = (xi_s * dq1 - q1) / (f * (xi_s**2))
            f_t = dq1 / f
            df_t = ddq1 / f

            xi2_s = xi_s**2
            xi2_m1 = xi2_s - 1.0
            denom = xi_s * ((x_s**2) / (xi2_s**2) + (y_s**2 + z_s**2) / (xi2_m1**2))
            grad_xi = np.column_stack(
                [
                    x_s / (xi2_s * denom),
                    y_s / (xi2_m1 * denom),
                    z_s / (xi2_m1 * denom),
                ]
            )

            dphi_dxi = c_l * df_l * x_s + df_t * (c_ty * y_s + c_tz * z_s)
            base_vec = np.column_stack(
                [
                    np.full_like(x_s, c_l) * f_l,
                    np.full_like(y_s, c_ty) * f_t,
                    np.full_like(z_s, c_tz) * f_t,
                ]
            )
            return base_vec + dphi_dxi[:, None] * grad_xi

        # 1. Exterior region (xi >= xi_2): dB = -grad(Phi_ind)
        mask_ext = xi >= xi2
        if np.any(mask_ext):
            grad_phi_ind = _grad_q_potential(
                x[mask_ext],
                y[mask_ext],
                z[mask_ext],
                xi[mask_ext],
                c_l=d0_u * b0[0],
                c_ty=d1_u * b0[1],
                c_tz=d1_u * b0[2],
            )
            delta_b[mask_ext] = -grad_phi_ind

        # 2. Shell wall (xi_1 <= xi < xi_2): B_tot = -mu_r * grad(Phi^(2)), dB = B_tot - B0
        mask_sh = (xi >= xi1) & (xi < xi2)
        if np.any(mask_sh):
            grad_q_sh = _grad_q_potential(
                x[mask_sh],
                y[mask_sh],
                z[mask_sh],
                xi[mask_sh],
                c_l=c0_u * b0[0],
                c_ty=c1_u * b0[1],
                c_tz=c1_u * b0[2],
            )
            grad_p_sh = np.column_stack(
                [
                    np.full(np.sum(mask_sh), (b0_u / f) * b0[0]),
                    np.full(np.sum(mask_sh), (b1_u / f) * b0[1]),
                    np.full(np.sum(mask_sh), (b1_u / f) * b0[2]),
                ]
            )
            b_tot_sh = -mu_r * (grad_p_sh + grad_q_sh)
            delta_b[mask_sh] = b_tot_sh - b0[None, :]

        # 3. Interior cavity (1 <= xi < xi_1): uniform shielded field!
        mask_cav = xi < xi1
        if np.any(mask_cav):
            b_tot_cav = np.array(
                [
                    -(a0_u / f) * b0[0],
                    -(a1_u / f) * b0[1],
                    -(a1_u / f) * b0[2],
                ],
                dtype=float,
            )
            delta_b[mask_cav] = b_tot_cav[None, :] - b0[None, :]

        return delta_b
