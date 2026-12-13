"""Unified configuration loader for analytical and FEM simulation modules."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List
import yaml


@dataclass(frozen=True)
class SphericalBenchmarkConfig:
    outer_radius_r2: float
    thickness_d: float

    @property
    def inner_radius_r1(self) -> float:
        return self.outer_radius_r2 - self.thickness_d


@dataclass(frozen=True)
class GeometryConfig:
    outer_semi_major_a: float
    outer_semi_minor_b: float
    equatorial_thickness_d: float
    spherical_benchmark: SphericalBenchmarkConfig


@dataclass(frozen=True)
class MaterialConfig:
    shell_relative_permeability: float
    medium_relative_permeability: float


@dataclass(frozen=True)
class GeomagneticConfig:
    total_intensity_nT: float
    inclination_deg: float
    declination_deg: float
    heading_deg: float
    pitch_deg: float = 0.0
    roll_deg: float = 0.0


@dataclass(frozen=True)
class ProjectParameters:
    geometry: GeometryConfig
    material: MaterialConfig
    geomagnetic: GeomagneticConfig
    observation: Dict[str, Any]
    parametric_scans: Dict[str, List[float]]


def get_default_config_path() -> Path:
    """Return absolute path to configs/default_params.yaml."""
    return Path(__file__).resolve().parent.parent / "configs" / "default_params.yaml"


def load_parameters(config_path: str | Path | None = None) -> ProjectParameters:
    """Load and validate project physical & geometric parameters from YAML."""
    path = Path(config_path) if config_path is not None else get_default_config_path()
    with path.open("r", encoding="utf-8") as f:
        raw = yaml.safe_load(f)

    geom_raw = raw["geometry"]
    sph_raw = geom_raw["spherical_benchmark"]

    if geom_raw["outer_semi_major_a"] <= geom_raw["outer_semi_minor_b"]:
        raise ValueError("Prolate spheroid requires outer_semi_major_a > outer_semi_minor_b.")
    if geom_raw["equatorial_thickness_d"] <= 0 or geom_raw["equatorial_thickness_d"] >= geom_raw["outer_semi_minor_b"]:
        raise ValueError("equatorial_thickness_d must satisfy 0 < d < outer_semi_minor_b.")

    geometry = GeometryConfig(
        outer_semi_major_a=float(geom_raw["outer_semi_major_a"]),
        outer_semi_minor_b=float(geom_raw["outer_semi_minor_b"]),
        equatorial_thickness_d=float(geom_raw["equatorial_thickness_d"]),
        spherical_benchmark=SphericalBenchmarkConfig(
            outer_radius_r2=float(sph_raw["outer_radius_r2"]),
            thickness_d=float(sph_raw["thickness_d"]),
        ),
    )

    mat_raw = raw["material"]
    material = MaterialConfig(
        shell_relative_permeability=float(mat_raw["shell_relative_permeability"]),
        medium_relative_permeability=float(mat_raw["medium_relative_permeability"]),
    )

    geo_raw = raw["geomagnetic"]
    geomagnetic = GeomagneticConfig(
        total_intensity_nT=float(geo_raw["total_intensity_nT"]),
        inclination_deg=float(geo_raw["inclination_deg"]),
        declination_deg=float(geo_raw["declination_deg"]),
        heading_deg=float(geo_raw["heading_deg"]),
        pitch_deg=float(geo_raw.get("pitch_deg", 0.0)),
        roll_deg=float(geo_raw.get("roll_deg", 0.0)),
    )

    return ProjectParameters(
        geometry=geometry,
        material=material,
        geomagnetic=geomagnetic,
        observation=raw.get("observation", {}),
        parametric_scans=raw.get("parametric_scans", {}),
    )
