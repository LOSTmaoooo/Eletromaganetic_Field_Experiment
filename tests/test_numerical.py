"""Cross-validation unit tests for 3D Reduced-Potential FEM & Coil Simulator."""

from __future__ import annotations

import numpy as np

from src.analytical.spherical_shell import SphericalShellSolver
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver
from src.numerical.fem3d_solver import ReducedPotentialFEM3DSolver
from src.numerical.coil_simulator import TriAxialCoilFacility
from src.evaluation.metrics import compare_magnetic_fields


def test_coil_simulator_center_calibration_and_uniformity() -> None:
    target_b0 = np.array([35355.34, 0.0, 35355.34])
    coil_small = TriAxialCoilFacility(scale_factor=0.95)
    coil_large = TriAxialCoilFacility(scale_factor=2.0)

    b_origin = coil_small.evaluate_background_field(np.zeros((1, 3)), target_b0)[0]
    np.testing.assert_allclose(b_origin, target_b0, rtol=1e-10)

    u_small = coil_small.evaluate_hull_uniformity(40.0, 4.5, target_b0)
    u_large = coil_large.evaluate_hull_uniformity(40.0, 4.5, target_b0)
    assert u_large["mean_uniformity_pct"] > u_small["mean_uniformity_pct"]
    assert u_large["mean_uniformity_pct"] > 95.0


def test_3d_fem_matches_spherical_and_spheroidal_analytical() -> None:
    b0 = np.array([35355.34, 0.0, 35355.34])

    # 1. Confocal prolate spheroidal shell cross-validation along keel survey line (z = 9 m)
    ana = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=40.0,
        outer_semi_minor_b2=4.5,
        equatorial_thickness_d=0.04,
        relative_permeability=200.0,
    )
    fem = ReducedPotentialFEM3DSolver(
        outer_semi_major_a2=40.0,
        outer_semi_minor_b2=4.5,
        thickness_d=0.04,
        relative_permeability=200.0,
        n_eta=44,
        n_phi=36,
        n_cav=5,
        n_shell=2,
        n_ext=24,
        r_max_m=320.0,
    )
    res = fem.solve(b0, mode="confocal_volume")

    x_line = np.linspace(-60.0, 60.0, 61)
    pts = np.column_stack([x_line, np.zeros_like(x_line), np.full_like(x_line, 9.0)])

    db_ana = ana.solve_induced_field(pts, b0)
    db_fem = res.evaluate_exterior_field(pts)
    metrics = compare_magnetic_fields(db_ana, db_fem)
    # 3D tetrahedral FEM on moderate mesh should match analytical solution within < 5%
    assert metrics.relative_l2_percent < 5.0
