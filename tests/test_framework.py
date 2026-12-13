"""Unit tests verifying framework configuration, coordinate transforms, and confocal geometry."""

from __future__ import annotations

import numpy as np

from src.config_loader import load_parameters
from src.geomagnetic import background_field_in_ship_frame, ned_to_ship_rotation_matrix
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver
from src.evaluation.metrics import compare_magnetic_fields


def test_load_default_parameters() -> None:
    params = load_parameters()
    assert params.geometry.outer_semi_major_a == 40.0
    assert params.geometry.outer_semi_minor_b == 4.5
    assert params.material.shell_relative_permeability == 200.0


def test_rotation_matrix_orthogonality_and_field_norm() -> None:
    params = load_parameters()
    r_mat = ned_to_ship_rotation_matrix(heading_deg=37.0, pitch_deg=5.0, roll_deg=-3.0)
    np.testing.assert_allclose(r_mat @ r_mat.T, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(np.linalg.det(r_mat), 1.0, atol=1e-12)

    b0_ship = background_field_in_ship_frame(params.geomagnetic)
    np.testing.assert_allclose(
        np.linalg.norm(b0_ship),
        params.geomagnetic.total_intensity_nT,
        rtol=1e-12,
    )


def test_confocal_spheroidal_coordinates_roundtrip() -> None:
    solver = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=40.0,
        outer_semi_minor_b2=4.5,
        equatorial_thickness_d=0.04,
        relative_permeability=200.0,
    )
    assert solver.xi_outer > solver.xi_inner > 1.0

    # Test Cartesian -> Prolate Spheroidal -> Cartesian consistency
    test_pts = np.array([
        [0.0, 0.0, 9.0],
        [25.0, 6.0, 9.0],
        [-40.0, 0.0, 0.0],  # Aft pole on outer shell
    ])
    sph = solver.cartesian_to_spheroidal(test_pts)
    xi, eta, phi = sph[:, 0], sph[:, 1], sph[:, 2]
    f = solver.focal_distance_f
    rho = f * np.sqrt(np.maximum((xi**2 - 1.0) * (1.0 - eta**2), 0.0))

    x_rec = f * xi * eta
    y_rec = rho * np.cos(phi)
    z_rec = rho * np.sin(phi)
    np.testing.assert_allclose(np.column_stack([x_rec, y_rec, z_rec]), test_pts, atol=1e-10)


def test_error_metrics() -> None:
    ref = np.array([[100.0, 0.0, -200.0], [50.0, -50.0, 100.0]])
    metrics = compare_magnetic_fields(ref, ref)
    assert metrics.rmse_nT == 0.0
    assert metrics.relative_l2_error == 0.0
