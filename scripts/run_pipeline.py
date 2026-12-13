"""Main command-line pipeline entrypoint for Project 6."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

# Ensure project root is importable when executed directly
PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.config_loader import load_parameters
from src.geomagnetic import background_field_in_ship_frame
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver


def run_environment_check(config_path: str | None = None) -> None:
    """Validate configuration, print derived confocal geometry & ship-frame geomagnetic field."""
    params = load_parameters(config_path)
    b0_ship = background_field_in_ship_frame(params.geomagnetic)

    solver = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=params.geometry.outer_semi_major_a,
        outer_semi_minor_b2=params.geometry.outer_semi_minor_b,
        equatorial_thickness_d=params.geometry.equatorial_thickness_d,
        relative_permeability=params.material.shell_relative_permeability,
    )
    geom_info = solver.geometry_summary()

    print("=" * 72)
    print(" Project 6 Framework Self-Check: Submarine Spheroidal Shell & FEM")
    print("=" * 72)
    print("[1] Derived Confocal Spheroidal Shell Parameters (sync with COMSOL):")
    for key, val in geom_info.items():
        print(f"    - {key:25s}: {val:.6f}")

    print("\n[2] Material & Geomagnetic Background in Ship-Fixed Frame:")
    print(f"    - Relative permeability mu_r : {params.material.shell_relative_permeability:.1f}")
    print(f"    - Heading / Inclination (deg): {params.geomagnetic.heading_deg:.1f} / {params.geomagnetic.inclination_deg:.1f}")
    print(
        f"    - B0_ship (Bx0, By0, Bz0) nT : "
        f"({b0_ship[0]:.2f}, {b0_ship[1]:.2f}, {b0_ship[2]:.2f})"
    )
    print("=" * 72)
    print("Status: Framework check PASSED. Ready for Phase-2 analytical & Phase-3 FEM implementation.")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Submarine Spatial Magnetic Field Research Pipeline (Topic 6)"
    )
    parser.add_argument(
        "--mode",
        choices=["check", "all"],
        default="check",
        help="Execution stage: 'check' validates config; 'all' runs full simulations & figures.",
    )
    parser.add_argument(
        "--config",
        type=str,
        default=None,
        help="Optional path to custom YAML parameter file.",
    )
    args = parser.parse_args()

    if args.mode == "check":
        run_environment_check(args.config)
    elif args.mode == "all":
        from scripts.run_all_experiments import main as run_all_main
        run_all_main()


if __name__ == "__main__":
    main()
