"""I/O interfaces for reading COMSOL Multiphysics and Ansys Maxwell field exports."""

from src.simulation_io.comsol_parser import MagneticFieldDataset, load_simulation_csv

__all__ = ["MagneticFieldDataset", "load_simulation_csv"]
