"""Standardized parser for COMSOL Multiphysics 6.4 and Ansys Maxwell exported field CSVs.

Supports three formats seamlessly:
1. Standardized project CSV schema:
       x_m, y_m, z_m, dBx_nT, dBy_nT, dBz_nT
2. Raw COMSOL 6.4 Spreadsheet export (`%` header comments + 6 numeric columns: X, Y, Z, dBx, dBy, dBz)
3. Raw COMSOL 6.4 `% Grid` + `% Data` structured grid export.
"""

from __future__ import annotations

from dataclasses import dataclass
from io import StringIO
from pathlib import Path
from typing import List
import numpy as np
import pandas as pd


REQUIRED_COLUMNS = ("x_m", "y_m", "z_m", "dBx_nT", "dBy_nT", "dBz_nT")


@dataclass(frozen=True)
class MagneticFieldDataset:
    """Container for 3D spatial coordinates and induced magnetic anomaly vectors."""

    points_xyz_m: np.ndarray       # Shape (N, 3) in meters
    delta_b_nT: np.ndarray         # Shape (N, 3) in nanoTesla (dBx, dBy, dBz)
    source_label: str = "COMSOL 6.4"

    @property
    def delta_b_magnitude_nT(self) -> np.ndarray:
        """Norm of the induced magnetic anomaly vector |dB| in nT."""
        return np.linalg.norm(self.delta_b_nT, axis=1)


def _parse_comsol_grid_format(lines: List[str], source_label: str) -> MagneticFieldDataset:
    """Parse COMSOL `% Grid` + `% Data` multi-block export."""
    idx_grid = next(i for i, ln in enumerate(lines) if ln.strip().startswith("% Grid"))
    gx = np.fromstring(lines[idx_grid + 1], sep=",", dtype=float)
    gy = np.fromstring(lines[idx_grid + 2], sep=",", dtype=float)
    gz = np.fromstring(lines[idx_grid + 3], sep=",", dtype=float)

    XX, YY, ZZ = np.meshgrid(gx, gy, gz, indexing="ij")
    # Note: COMSOL orders grid points with X fastest, then Y, then Z
    pts_list = []
    for zv in gz:
        for yv in gy:
            for xv in gx:
                pts_list.append([xv, yv, zv])
    points = np.array(pts_list, dtype=float)
    n_pts = len(points)

    data_blocks: List[np.ndarray] = []
    i = idx_grid + 4
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("% Data"):
            # Skip comment header line(s) right after % Data
            i += 1
            while i < len(lines) and lines[i].strip().startswith("%"):
                i += 1
            vals: List[float] = []
            while i < len(lines) and not lines[i].strip().startswith("%"):
                row_vals = np.fromstring(lines[i], sep=",", dtype=float)
                vals.extend(row_vals.tolist())
                i += 1
            data_blocks.append(np.array(vals, dtype=float))
        else:
            i += 1

    if len(data_blocks) < 3 or any(len(b) != n_pts for b in data_blocks[:3]):
        raise ValueError(f"Malformed COMSOL % Grid export (expected 3 blocks of {n_pts} values).")

    delta_b = np.column_stack(data_blocks[:3])
    return MagneticFieldDataset(points_xyz_m=points, delta_b_nT=delta_b, source_label=source_label)


def load_simulation_csv(file_path: str | Path, source_label: str = "COMSOL 6.4") -> MagneticFieldDataset:
    """Load standardized CSV or raw COMSOL 6.4 spreadsheet / grid export."""
    path = Path(file_path)
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    lines = [ln for ln in raw_text.splitlines() if ln.strip()]

    if any(ln.strip().startswith("% Grid") for ln in lines[:25]):
        return _parse_comsol_grid_format(lines, source_label=source_label)

    non_comment_lines = [ln for ln in lines if not ln.lstrip().startswith(("%", "#"))]
    if not non_comment_lines:
        raise ValueError(f"Simulation file '{path.name}' contains no data rows.")

    first_row = non_comment_lines[0]
    first_tokens = [tok.strip() for tok in first_row.split(",")]

    # Case 1: Named header CSV
    try:
        float(first_tokens[0])
        has_header = False
    except ValueError:
        has_header = True

    csv_buf = StringIO("\n".join(non_comment_lines))
    if has_header:
        df = pd.read_csv(csv_buf)
        missing = [col for col in REQUIRED_COLUMNS if col not in df.columns]
        if missing:
            raise ValueError(
                f"Simulation export '{path.name}' is missing required columns {missing}. "
                f"Expected columns: {REQUIRED_COLUMNS}"
            )
        points = df[["x_m", "y_m", "z_m"]].to_numpy(dtype=float)
        delta_b = df[["dBx_nT", "dBy_nT", "dBz_nT"]].to_numpy(dtype=float)
    else:
        # Case 2: Raw COMSOL 6.4 Spreadsheet export (6 numeric columns: X, Y, Z, expr1, expr2, expr3)
        arr = np.loadtxt(csv_buf, delimiter=",", dtype=float)
        arr = np.atleast_2d(arr)
        if arr.shape[1] < 6:
            raise ValueError(
                f"Raw COMSOL spreadsheet '{path.name}' has {arr.shape[1]} columns; expected >= 6."
            )
        points = arr[:, :3]
        delta_b = arr[:, 3:6]

    return MagneticFieldDataset(points_xyz_m=points, delta_b_nT=delta_b, source_label=source_label)
