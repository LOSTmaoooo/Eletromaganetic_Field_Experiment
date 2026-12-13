"""Geomagnetic background field decomposition and ship attitude coordinate transforms.

Coordinate systems:
1. Geographic NED frame (X_g: North, Y_g: East, Z_g: Vertically Downward).
2. Ship-fixed frame (x: Bow/Longitudinal major axis, y: Starboard, z: Keel/Downward).
"""

from __future__ import annotations

import numpy as np
from src.config_loader import GeomagneticConfig


def geomagnetic_ned_vector(
    total_intensity_nT: float,
    inclination_deg: float,
    declination_deg: float = 0.0,
) -> np.ndarray:
    """Compute uniform geomagnetic background vector B0 in Geographic NED frame (nT)."""
    inc = np.deg2rad(inclination_deg)
    dec = np.deg2rad(declination_deg)

    b_horizontal = total_intensity_nT * np.cos(inc)
    b_north = b_horizontal * np.cos(dec)
    b_east = b_horizontal * np.sin(dec)
    b_down = total_intensity_nT * np.sin(inc)
    return np.array([b_north, b_east, b_down], dtype=float)


def ned_to_ship_rotation_matrix(
    heading_deg: float,
    pitch_deg: float = 0.0,
    roll_deg: float = 0.0,
) -> np.ndarray:
    """Construct orthogonal rotation matrix R_ship_from_ned using Z-Y-X Euler angles.

    - heading_deg (psi): yaw about Down axis (0 = North, 90 = East)
    - pitch_deg (theta): pitch about Starboard axis
    - roll_deg (phi): roll about Bow axis
    """
    psi = np.deg2rad(heading_deg)
    theta = np.deg2rad(pitch_deg)
    phi = np.deg2rad(roll_deg)

    cz, sz = np.cos(psi), np.sin(psi)
    cy, sy = np.cos(theta), np.sin(theta)
    cx, sx = np.cos(phi), np.sin(phi)

    r_z = np.array([[cz, sz, 0.0], [-sz, cz, 0.0], [0.0, 0.0, 1.0]])
    r_y = np.array([[cy, 0.0, -sy], [0.0, 1.0, 0.0], [sy, 0.0, cy]])
    r_x = np.array([[1.0, 0.0, 0.0], [0.0, cx, sx], [0.0, -sx, cx]])
    return r_x @ r_y @ r_z


def background_field_in_ship_frame(cfg: GeomagneticConfig) -> np.ndarray:
    """Project geographic geomagnetic vector B0 into submarine body-fixed axes (Bx0, By0, Bz0)."""
    b_ned = geomagnetic_ned_vector(
        total_intensity_nT=cfg.total_intensity_nT,
        inclination_deg=cfg.inclination_deg,
        declination_deg=cfg.declination_deg,
    )
    r_mat = ned_to_ship_rotation_matrix(
        heading_deg=cfg.heading_deg,
        pitch_deg=cfg.pitch_deg,
        roll_deg=cfg.roll_deg,
    )
    return r_mat @ b_ned
