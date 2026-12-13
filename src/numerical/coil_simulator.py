"""3D Tri-axial Rectangular Coil Array Simulator (Biot-Savart Law).

Models the non-uniform simulated geomagnetic background field produced by a 3D rectangular
coil facility around a submarine hull, corresponding to the core research scenario of the
reference paper: 《地磁模拟法测量舰船感应磁场的数值模拟》.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np


def _biot_savart_segment(
    points_xyz: np.ndarray,
    p1: np.ndarray,
    p2: np.ndarray,
) -> np.ndarray:
    """Compute B / (mu0 * I / (4*pi)) at points (N, 3) for a straight wire segment p1 -> p2."""
    r1 = points_xyz - p1[None, :]
    r2 = points_xyz - p2[None, :]
    n1 = np.linalg.norm(r1, axis=1, keepdims=True)
    n2 = np.linalg.norm(r2, axis=1, keepdims=True)

    cross_12 = np.cross(r1, r2)
    denom = n1 * n2 * (n1 * n2 + np.sum(r1 * r2, axis=1, keepdims=True))
    denom = np.where(np.abs(denom) < 1e-18, 1e-18, denom)
    return cross_12 * (n1 + n2) / denom


def _biot_savart_rect_loop(
    points_xyz: np.ndarray,
    axis: int,
    pos: float,
    span_u: float,
    span_v: float,
) -> np.ndarray:
    """Compute dimensionless Biot-Savart field of a rectangular loop perpendicular to `axis`."""
    hu, hv = 0.5 * span_u, 0.5 * span_v
    corners_2d = [(-hu, -hv), (hu, -hv), (hu, hv), (-hu, hv)]
    corners_3d: List[np.ndarray] = []
    for u, v in corners_2d:
        c = np.zeros(3, dtype=float)
        if axis == 0:      # Loop in y-z plane at x = pos
            c[:] = [pos, u, v]
        elif axis == 1:    # Loop in z-x plane at y = pos
            c[:] = [v, pos, u]
        else:              # Loop in x-y plane at z = pos
            c[:] = [u, v, pos]
        corners_3d.append(c)

    b_sum = np.zeros_like(points_xyz, dtype=float)
    for k in range(4):
        b_sum += _biot_savart_segment(points_xyz, corners_3d[k], corners_3d[(k + 1) % 4])
    return b_sum


@dataclass
class TriAxialCoilFacility:
    """Tri-axial 4-coil rectangular Merritt-type geomagnetic simulation array.

    scale_factor controls the ratio of coil facility dimensions to the submarine size
    (2*a2 = 80 m, 2*b2 = 9 m). Larger scale_factor yields higher spatial field uniformity.
    """

    hull_length_m: float = 80.0
    hull_diameter_m: float = 9.0
    scale_factor: float = 1.35

    @property
    def dimensions_xyz_m(self) -> Tuple[float, float, float]:
        lx = self.scale_factor * self.hull_length_m * 1.25
        ly = self.scale_factor * self.hull_length_m * 0.72
        lz = self.scale_factor * self.hull_length_m * 0.72
        return float(lx), float(ly), float(lz)

    def _unit_axis_field(self, points_xyz: np.ndarray, axis: int) -> np.ndarray:
        """Compute uncalibrated field from a 4-loop Merritt-spaced coil set along `axis`."""
        lx, ly, lz = self.dimensions_xyz_m
        if axis == 0:
            # Longitudinal X-coils: 4 Merritt-spaced loops along x
            offsets_weights = [
                (-0.5055 * lx, 1.0),
                (-0.1281 * lx, 0.4235),
                (0.1281 * lx, 0.4235),
                (0.5055 * lx, 1.0),
            ]
            su, sv = ly, lz
        elif axis == 1:
            # Transverse Y-coils: optimal 2D rectangular Helmholtz pair (tan 30 deg = 1/sqrt(3))
            h_y = 0.5 * lz / np.sqrt(3.0)
            offsets_weights = [(-h_y, 1.0), (h_y, 1.0)]
            su, sv = lz, lx * 1.15
        else:
            # Vertical Z-coils: elongated rectangular Helmholtz pair (h_z = W_y / sqrt(3))
            h_z = 0.5 * ly / np.sqrt(3.0)
            offsets_weights = [(-h_z, 1.0), (h_z, 1.0)]
            su, sv = lx * 1.15, ly
        b_total = np.zeros_like(points_xyz, dtype=float)
        for pos, weight in offsets_weights:
            b_total += weight * _biot_savart_rect_loop(points_xyz, axis, pos, su, sv)
        return b_total

    def evaluate_background_field(
        self,
        points_xyz: np.ndarray,
        target_b0_center_nT: np.ndarray,
    ) -> np.ndarray:
        """Evaluate calibrated 3D coil magnetic field B_coil(r) in nT matching target B0 at origin."""
        pts = np.atleast_2d(points_xyz).astype(float)
        origin = np.zeros((1, 3), dtype=float)
        target = np.asarray(target_b0_center_nT, dtype=float).reshape(3)

        # Build 3x3 calibration response matrix at origin (diagonal by symmetry)
        basis_origin = np.zeros((3, 3), dtype=float)
        for ax in range(3):
            basis_origin[:, ax] = self._unit_axis_field(origin, ax)[0]
        gains = np.linalg.solve(basis_origin, target)

        b_pts = np.zeros_like(pts, dtype=float)
        for ax in range(3):
            if abs(gains[ax]) > 1e-14:
                b_pts += gains[ax] * self._unit_axis_field(pts, ax)
        return b_pts

    def evaluate_hull_uniformity(
        self,
        semi_major_a: float,
        semi_minor_b: float,
        target_b0_center_nT: np.ndarray,
    ) -> Dict[str, float]:
        """Compute spatial field uniformity (%) over the submarine hull volume/surface."""
        # Sample representative points throughout the submarine hull surface & interior
        x_s = np.linspace(-0.98 * semi_major_a, 0.98 * semi_major_a, 41)
        angles = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)

        pts_list = []
        for xv in x_s:
            rad = semi_minor_b * np.sqrt(max(1.0 - (xv / semi_major_a) ** 2, 0.0))
            for ang in angles:
                pts_list.append([xv, rad * np.cos(ang), rad * np.sin(ang)])
        hull_pts = np.array(pts_list, dtype=float)

        b_coil = self.evaluate_background_field(hull_pts, target_b0_center_nT)
        b0 = np.asarray(target_b0_center_nT, dtype=float).reshape(1, 3)
        b0_norm = float(np.linalg.norm(b0))

        rel_dev = np.linalg.norm(b_coil - b0, axis=1) / max(b0_norm, 1e-12)
        mean_uniformity_pct = float((1.0 - np.mean(rel_dev)) * 100.0)
        min_uniformity_pct = float((1.0 - np.max(rel_dev)) * 100.0)

        return {
            "scale_factor": self.scale_factor,
            "mean_uniformity_pct": mean_uniformity_pct,
            "min_uniformity_pct": min_uniformity_pct,
            "rms_deviation_pct": float(np.sqrt(np.mean(rel_dev**2)) * 100.0),
        }
