"""Analytical magnetostatic solvers for ferromagnetic shells in a uniform geomagnetic field."""

from src.analytical.spherical_shell import SphericalShellSolver
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver

__all__ = ["SphericalShellSolver", "ConfocalSpheroidalShellSolver"]
