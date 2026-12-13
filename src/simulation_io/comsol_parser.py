"""Standardized parser for COMSOL / Ansys exported magnetic field CSV / TXT files.

Standard column schema (see docs/simulation_guide.md):
    x_m, y_m, z_m, dBx_nT, dBy_nT, dBz_nT
Optional extra columns:
    Bx_total_nT, By_total_nT, Bz_total_nT
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd


REQUIRED_COLUMNS = ("x_m", "y_m", "z_m", "dBx_nT", "dBy_nT", "dBz_nT")


@dataclass(frozen=True)
class MagneticFieldDataset:
    """Container for 3D spatial coordinates and induced magnetic anomaly vectors."""

    points_xyz_m: np.ndarray       # Shape (N, 3) in meters
    delta_b_nT: np.ndarray         # Shape (N, 3) in nanoTesla (dBx, dBy, dBz)
    source_label: str = "FEM"

    @property
    def delta_b_magnitude_nT(self) -> np.ndarray:
        """Norm of the induced magnetic anomaly vector |dB| in nT."""
        return np.linalg.norm(self.delta_b_nT, axis=1)


def load_simulation_csv(file_path: str | Path, source_label: str = "COMSOL") -> MagneticFieldDataset:
    """Load standardized CSV exported from COMSOL Multiphysics or Ansys Maxwell.

    Lines starting with '%' (COMSOL header comments) or '#' are automatically skipped.
    """
    path = Path(file_path)
    df = pd.read_csv(path, comment="%")
    missing = [col for col in REQUIRED_COLUMNS if col not in df.columns]
    if missing:
        raise ValueError(
            f"Simulation export '{path.name}' is missing required columns {missing}. "
            f"Expected columns: {REQUIRED_COLUMNS}"
        )

    points = df[["x_m", "y_m", "z_m"]].to_numpy(dtype=float)
    delta_b = df[["dBx_nT", "dBy_nT", "dBz_nT"]].to_numpy(dtype=float)
    return MagneticFieldDataset(points_xyz_m=points, delta_b_nT=delta_b, source_label=source_label)
