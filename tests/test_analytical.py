"""Rigorous mathematical verification tests for spherical and prolate spheroidal solvers."""

from __future__ import annotations

import numpy as np

from src.analytical.spherical_shell import SphericalShellSolver
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver


def test_spherical_shell_limits_and_continuity() -> None:
    b0 = np.array([35355.34, -12000.0, 35355.34])

    # 1. Zero thickness -> zero anomaly
    s_zero = SphericalShellSolver(outer_radius_r2=5.0, thickness_d=0.0, relative_permeability=200.0)
    pts = np.array([[0.0, 0.0, 9.0], [10.0, -4.0, 7.0]])
    np.testing.assert_allclose(s_zero.solve_induced_field(pts, b0), 0.0, atol=1e-12)

    # 2. Solid sphere limit (d -> R2) dipole alpha = R2^3 * (mu_r - 1) / (mu_r + 2)
    mu_r = 150.0
    r2 = 5.0
    s_solid = SphericalShellSolver(outer_radius_r2=r2, thickness_d=r2 - 1e-9, relative_permeability=mu_r)
    alpha_expected = (r2**3) * (mu_r - 1.0) / (mu_r + 2.0)
    np.testing.assert_allclose(
        s_solid.boundary_coefficients()["alpha_dipole_m3"],
        alpha_expected,
        rtol=1e-10,
    )

    # 3. Interface continuity of normal B and tangential H across r = R2
    shell = SphericalShellSolver(outer_radius_r2=5.0, thickness_d=0.05, relative_permeability=200.0)
    n_hat = np.array([0.6, -0.48, 0.64])  # unit normal
    eps = 1e-7
    p_in = (5.0 - eps) * n_hat
    p_out = (5.0 + eps) * n_hat

    b_in = b0 + shell.solve_induced_field(p_in, b0)[0]
    b_out = b0 + shell.solve_induced_field(p_out, b0)[0]
    h_in = b_in / 200.0
    h_out = b_out

    # Normal B continuous: B_in . n == B_out . n
    np.testing.assert_allclose(np.dot(b_in, n_hat), np.dot(b_out, n_hat), rtol=1e-5)
    # Tangential H continuous: H_in x n == H_out x n
    np.testing.assert_allclose(np.cross(h_in, n_hat), np.cross(h_out, n_hat), rtol=1e-5)


def test_spheroidal_converges_to_spherical_shell() -> None:
    """When a2 -> b2, confocal prolate spheroidal shell must match concentric spherical shell."""
    r2 = 5.0
    d = 0.05
    mu_r = 200.0
    b0 = np.array([30000.0, 15000.0, 40000.0])

    sph = SphericalShellSolver(outer_radius_r2=r2, thickness_d=d, relative_permeability=mu_r)
    prolate = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=r2 * (1.0 + 1e-5),
        outer_semi_minor_b2=r2,
        equatorial_thickness_d=d,
        relative_permeability=mu_r,
    )

    query_pts = np.array(
        [
            [0.0, 0.0, 9.0],
            [8.0, 3.0, 7.0],
            [-12.0, 0.0, 0.0],  # On the x-axis (tests pole singularity-free evaluation!)
            [0.5, -0.5, 1.0],   # Inside interior cavity!
        ]
    )
    db_sph = sph.solve_induced_field(query_pts, b0)
    db_pro = prolate.solve_induced_field(query_pts, b0)
    np.testing.assert_allclose(db_pro, db_sph, rtol=2e-4, atol=1e-2)


def test_spheroidal_div_curl_free_and_boundary_continuity() -> None:
    """Verify div(dB) = 0, curl(dB) = 0 (including on x-axis), and B_n / H_t continuity at xi_2."""
    solver = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=40.0,
        outer_semi_minor_b2=4.5,
        equatorial_thickness_d=0.04,
        relative_permeability=200.0,
    )
    b0 = np.array([25000.0, 18000.0, 35000.0])

    # Check div(dB) = 0 and curl(dB) = 0 at both off-axis and on-axis points
    for p0 in [np.array([15.0, 3.0, 9.0]), np.array([48.0, 0.0, 0.0])]:
        h = 1e-5
        jac = np.zeros((3, 3))
        for axis in range(3):
            dp = np.zeros(3)
            dp[axis] = h
            f_plus = solver.solve_induced_field(p0 + dp, b0)[0]
            f_minus = solver.solve_induced_field(p0 - dp, b0)[0]
            jac[:, axis] = (f_plus - f_minus) / (2.0 * h)

        div_db = np.trace(jac)
        curl_db = np.array([jac[2, 1] - jac[1, 2], jac[0, 2] - jac[2, 0], jac[1, 0] - jac[0, 1]])
        assert abs(div_db) < 1e-5
        np.testing.assert_allclose(curl_db, 0.0, atol=1e-5)

    # Check interface continuity of B_n and H_t across outer spheroidal surface xi = xi_2
    f = solver.focal_distance_f
    xi2 = solver.xi_outer
    eta_test = 0.45
    phi_test = 0.9
    eps = 1e-11

    def _pt(xi_val: float) -> np.ndarray:
        rho = f * np.sqrt((xi_val**2 - 1.0) * (1.0 - eta_test**2))
        return np.array([f * xi_val * eta_test, rho * np.cos(phi_test), rho * np.sin(phi_test)])

    p_surf = _pt(xi2)
    # Normal to ellipsoid x^2/a2^2 + (y^2+z^2)/b2^2 = 1
    grad_surf = np.array(
        [
            p_surf[0] / (solver.outer_semi_major_a2**2),
            p_surf[1] / (solver.outer_semi_minor_b2**2),
            p_surf[2] / (solver.outer_semi_minor_b2**2),
        ]
    )
    n_hat = grad_surf / np.linalg.norm(grad_surf)

    b_in = b0 + solver.solve_induced_field(_pt(xi2 - eps), b0)[0]
    b_out = b0 + solver.solve_induced_field(_pt(xi2 + eps), b0)[0]
    h_in = b_in / 200.0
    h_out = b_out

    np.testing.assert_allclose(np.dot(b_in, n_hat), np.dot(b_out, n_hat), rtol=1e-5)
    np.testing.assert_allclose(np.cross(h_in, n_hat), np.cross(h_out, n_hat), rtol=1e-5)
