"""Master experiment runner for Project 6: executes all benchmarks, FEM cross-validations,
parametric sensitivity scans, sail perturbation, and coil uniformity simulations.

Outputs:
- Standardized CSV datasets in `simulation/exported_data/`
- Quantitative JSON report in `simulation/exported_data/experiment_summary.json`
- 8 publication-quality 300-DPI academic figures in `paper/figures/`
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.config_loader import GeomagneticConfig, load_parameters
from src.geomagnetic import background_field_in_ship_frame
from src.analytical.spherical_shell import SphericalShellSolver
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver
from src.numerical.fem3d_solver import ReducedPotentialFEM3DSolver, SailConfig
from src.numerical.coil_simulator import TriAxialCoilFacility
from src.evaluation.metrics import compare_magnetic_fields


def configure_matplotlib_chinese() -> None:
    """Configure Matplotlib for crisp Chinese + mathematical academic figures on Windows."""
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 10.5
    plt.rcParams["axes.titlesize"] = 11.5
    plt.rcParams["axes.labelsize"] = 10.5
    plt.rcParams["figure.dpi"] = 150


def save_csv_dataset(
    out_path: Path,
    pts: np.ndarray,
    db_fem: np.ndarray,
    db_ana: np.ndarray | None = None,
) -> None:
    """Save standardized magnetic field CSV matching docs/simulation_guide.md schema."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "x_m": np.round(pts[:, 0], 5),
        "y_m": np.round(pts[:, 1], 5),
        "z_m": np.round(pts[:, 2], 5),
        "dBx_nT": np.round(db_fem[:, 0], 4),
        "dBy_nT": np.round(db_fem[:, 1], 4),
        "dBz_nT": np.round(db_fem[:, 2], 4),
        "dB_norm_nT": np.round(np.linalg.norm(db_fem, axis=1), 4),
    }
    if db_ana is not None:
        data["dBx_ana_nT"] = np.round(db_ana[:, 0], 4)
        data["dBy_ana_nT"] = np.round(db_ana[:, 1], 4)
        data["dBz_ana_nT"] = np.round(db_ana[:, 2], 4)
        data["dB_ana_norm_nT"] = np.round(np.linalg.norm(db_ana, axis=1), 4)
    pd.DataFrame(data).to_csv(out_path, index=False)


def generate_fig01_geometry_and_mesh(
    a2: float,
    b2: float,
    d: float,
    fem_res,
    fig_dir: Path,
) -> None:
    """Fig 01: Submarine spheroidal shell + sail schematic, confocal thickness & FEM mesh."""
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8))

    # Panel (a): Physical geometry & survey lines schematic in x-z longitudinal plane
    ax = axes[0]
    hull_outer = Ellipse((0, 0), width=2 * a2, height=2 * b2, edgecolor="#1f4e79", facecolor="#d0e1f9", lw=2.0, label="共焦长椭球耐压壳体")
    ax.add_patch(hull_outer)
    # Dorsal sail (z is downward, so plotted with inverted z-axis so dorsal -z is visually UP!)
    sail_rect = Rectangle((6.0, -7.8), width=9.0, height=3.5, edgecolor="#8b0000", facecolor="#f4cccc", lw=1.6, label="指挥台围壳 (扩展模型)")
    ax.add_patch(sail_rect)

    ax.axhline(9.0, color="#2ca02c", ls="--", lw=1.8, label="龙骨下方主测线 (z = +9.0 m)")
    ax.axhline(-10.5, color="#ff7f0e", ls="-.", lw=1.5, label="背部上方浅水测线 (z = -10.5 m)")
    ax.annotate(
        "地磁场 B0 (I=45°)",
        xy=(0.0, -2.0),
        xytext=(-32.0, -13.0),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=2.0),
        fontsize=10.5,
        color="#d62728",
        fontweight="bold",
    )
    ax.set_xlim(-55, 55)
    ax.set_ylim(16, -16)  # Invert z so +z (keel/depth) points downward
    ax.set_xlabel("纵向坐标 x (m) [指向艇艏]")
    ax.set_ylabel("垂向坐标 z (m) [向下为正]")
    ax.set_title("(a) 潜艇椭球壳/围壳物理模型与空间测线布置")
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(loc="lower left", fontsize=9)

    # Panel (b): Confocal spheroidal body-fitted mesh cross-section (y=0 plane) + thickness inset
    ax2 = axes[1]
    xi_g = fem_res.xi_grid
    eta_g = fem_res.eta_grid
    f = fem_res.focal_distance_f
    for xv in xi_g[::2]:
        if xv > 2.2:
            continue
        xs = f * xv * eta_g
        zs = f * np.sqrt(max(xv**2 - 1.0, 0.0)) * np.sqrt(np.maximum(1.0 - eta_g**2, 0.0))
        ax2.plot(xs, zs, color="#4a7ebb", lw=0.65, alpha=0.75)
        ax2.plot(xs, -zs, color="#4a7ebb", lw=0.65, alpha=0.75)
    for ev in eta_g[::2]:
        xi_sub = xi_g[xi_g <= 2.2]
        xs = f * xi_sub * ev
        zs = f * np.sqrt(np.maximum(xi_sub**2 - 1.0, 0.0)) * np.sqrt(max(1.0 - ev**2, 0.0))
        ax2.plot(xs, zs, color="#7f7f7f", lw=0.5, alpha=0.6)
        ax2.plot(xs, -zs, color="#7f7f7f", lw=0.5, alpha=0.6)

    # Highlight hull contour
    xs_h = a2 * eta_g
    zs_h = b2 * np.sqrt(np.maximum(1.0 - eta_g**2, 0.0))
    ax2.plot(xs_h, zs_h, color="#d62728", lw=2.0, label=r"壳体外表面 ($\xi = \xi_2$)")
    ax2.plot(xs_h, -zs_h, color="#d62728", lw=2.0)
    ax2.set_xlim(-60, 60)
    ax2.set_ylim(28, -28)
    ax2.set_xlabel("纵向坐标 x (m)")
    ax2.set_ylabel("垂向坐标 z (m)")
    ax2.set_title("(b) 长椭球贴体三维有限元网格剖面 (近场局部)")
    ax2.grid(True, ls=":", alpha=0.5)
    ax2.legend(loc="upper right", fontsize=9)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig01_geometry_and_mesh.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    t_start = time.perf_counter()
    configure_matplotlib_chinese()

    params = load_parameters()
    fig_dir = PROJECT_ROOT / "paper" / "figures"
    csv_dir = PROJECT_ROOT / "simulation" / "exported_data"
    fig_dir.mkdir(parents=True, exist_ok=True)
    csv_dir.mkdir(parents=True, exist_ok=True)

    summary: dict = {}

    a2 = params.geometry.outer_semi_major_a
    b2 = params.geometry.outer_semi_minor_b
    d = params.geometry.equatorial_thickness_d
    mu_r = params.material.shell_relative_permeability

    # ==========================================================================
    # Experiment 1: Degenerate Concentric Spherical Shell Benchmark + Mesh Convergence
    # ==========================================================================
    print("[Exp 1/6] Running Spherical Shell Benchmark & 3D FEM Mesh Convergence...")
    r2_sph = params.geometry.spherical_benchmark.outer_radius_r2
    d_sph = params.geometry.spherical_benchmark.thickness_d
    b0_base = background_field_in_ship_frame(params.geomagnetic)

    sph_ana = SphericalShellSolver(outer_radius_r2=r2_sph, thickness_d=d_sph, relative_permeability=mu_r)
    x_sph = np.linspace(-25.0, 25.0, 101)
    pts_sph = np.column_stack([x_sph, np.zeros_like(x_sph), np.full_like(x_sph, 9.0)])
    db_sph_ana = sph_ana.solve_induced_field(pts_sph, b0_base)

    mesh_levels = [
        ("粗糙网格", 20, 16, 4, 14),
        ("中等网格", 32, 24, 5, 20),
        ("精细网格", 48, 36, 6, 28),
        ("加密网格", 60, 48, 7, 34),
    ]
    conv_records = []
    db_sph_fem_fine = None
    for label, n_e, n_p, n_c, n_x in mesh_levels:
        fem_s = ReducedPotentialFEM3DSolver(
            outer_semi_major_a2=r2_sph * 1.0002,
            outer_semi_minor_b2=r2_sph,
            thickness_d=d_sph,
            relative_permeability=mu_r,
            n_eta=n_e,
            n_phi=n_p,
            n_cav=n_c,
            n_shell=2,
            n_ext=n_x,
            r_max_m=150.0,
        )
        res_s = fem_s.solve(b0_base, mode="confocal_volume")
        db_s = res_s.evaluate_exterior_field(pts_sph)
        m_s = compare_magnetic_fields(db_sph_ana, db_s)
        conv_records.append(
            {
                "mesh_level": label,
                "dofs": res_s.dof_count,
                "cg_iters": res_s.cg_iterations,
                "rmse_nT": round(m_s.rmse_nT, 4),
                "rel_l2_pct": round(m_s.relative_l2_percent, 4),
            }
        )
        db_sph_fem_fine = db_s

    summary["spherical_benchmark_convergence"] = conv_records
    save_csv_dataset(csv_dir / "01_spherical_benchmark_z9m.csv", pts_sph, db_sph_fem_fine, db_sph_ana)

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
    axes[0].plot(x_sph, db_sph_ana[:, 0], "-", lw=2.0, color="#1f77b4", label="球壳严格解析解 ΔBx")
    axes[0].plot(x_sph, db_sph_fem_fine[:, 0], "--", lw=1.8, color="#d62728", label="三维有限元解 ΔBx")
    axes[0].plot(x_sph, db_sph_ana[:, 2], "-", lw=2.0, color="#2ca02c", label="球壳严格解析解 ΔBz")
    axes[0].plot(x_sph, db_sph_fem_fine[:, 2], ":", lw=2.2, color="#ff7f0e", label="三维有限元解 ΔBz")
    axes[0].set_xlabel("测线坐标 x (m) [y=0, z=9 m]")
    axes[0].set_ylabel("感应磁异常 (nT)")
    axes[0].set_title("(a) 均匀球壳测线磁异常三分量对比")
    axes[0].grid(True, ls=":", alpha=0.6)
    axes[0].legend(fontsize=8.5)

    err_norm_sph = np.linalg.norm(db_sph_fem_fine - db_sph_ana, axis=1)
    axes[1].plot(x_sph, np.linalg.norm(db_sph_ana, axis=1), lw=2.0, color="#1f4e79", label="解析解总模量 |ΔB|")
    axes[1].plot(x_sph, np.linalg.norm(db_sph_fem_fine, axis=1), "--", lw=1.8, color="#e31a1c", label="有限元总模量 |ΔB|")
    ax1_twin = axes[1].twinx()
    ax1_twin.fill_between(x_sph, 0, err_norm_sph, color="#9467bd", alpha=0.22, label="逐点绝对误差 ||e||")
    ax1_twin.set_ylabel("逐点误差模量 (nT)", color="#9467bd")
    axes[1].set_xlabel("测线坐标 x (m)")
    axes[1].set_ylabel("总磁异常 |ΔB| (nT)")
    axes[1].set_title(f"(b) 总异常与残差 (相对L2误差 = {conv_records[-1]['rel_l2_pct']:.2f}%)")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(loc="upper right", fontsize=8.5)

    dofs_arr = [r["dofs"] for r in conv_records]
    errs_arr = [r["rel_l2_pct"] for r in conv_records]
    axes[2].loglog(dofs_arr, errs_arr, "o-", lw=2.0, ms=7, color="#d62728")
    for r in conv_records:
        axes[2].annotate(f"{r['rel_l2_pct']:.2f}%", (r["dofs"], r["rel_l2_pct"]), textcoords="offset points", xytext=(4, 6), fontsize=8.5)
    axes[2].set_xlabel("三维有限元自由度数 (DOFs)")
    axes[2].set_ylabel("相对 L2 误差 (%)")
    axes[2].set_title("(c) 三维有限元网格无关性(收敛性)曲线")
    axes[2].grid(True, which="both", ls=":", alpha=0.6)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig02_spherical_benchmark_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # Experiment 2: Confocal Prolate Spheroidal Shell vs 3D Confocal FEM vs Thin-Shell BC FEM
    # ==========================================================================
    print("[Exp 2/6] Running Submarine Prolate Spheroidal Shell Cross-Validation...")
    ana_sub = ConfocalSpheroidalShellSolver(
        outer_semi_major_a2=a2,
        outer_semi_minor_b2=b2,
        equatorial_thickness_d=d,
        relative_permeability=mu_r,
    )
    summary["confocal_geometry"] = ana_sub.geometry_summary()
    summary["dipole_polarizability_m3"] = ana_sub.effective_dipole_polarizability_m3()

    fem_sub = ReducedPotentialFEM3DSolver(
        outer_semi_major_a2=a2,
        outer_semi_minor_b2=b2,
        thickness_d=d,
        relative_permeability=mu_r,
        n_eta=52,
        n_phi=40,
        n_cav=5,
        n_shell=2,
        n_ext=28,
        r_max_m=340.0,
    )

    # Solve both North heading (0 deg) and Oblique heading (45 deg, excites all 3 components!)
    cfg_oblique = GeomagneticConfig(
        total_intensity_nT=50000.0,
        inclination_deg=45.0,
        declination_deg=0.0,
        heading_deg=45.0,
    )
    b0_oblique = background_field_in_ship_frame(cfg_oblique)

    res_north_confocal = fem_sub.solve(b0_base, mode="confocal_volume")
    res_oblique_confocal = fem_sub.solve(b0_oblique, mode="confocal_volume")
    res_oblique_shielding = fem_sub.solve(b0_oblique, mode="shielding_bc")

    generate_fig01_geometry_and_mesh(a2, b2, d, res_north_confocal, fig_dir)

    x_long = np.linspace(-80.0, 80.0, 161)
    pts_long = np.column_stack([x_long, np.zeros_like(x_long), np.full_like(x_long, 9.0)])
    y_trans = np.linspace(-40.0, 40.0, 161)
    pts_trans = np.column_stack([np.zeros_like(y_trans), y_trans, np.full_like(y_trans, 9.0)])

    # North baseline datasets
    db_north_ana = ana_sub.solve_induced_field(pts_long, b0_base)
    db_north_fem = res_north_confocal.evaluate_exterior_field(pts_long)
    m_north = compare_magnetic_fields(db_north_ana, db_north_fem)
    save_csv_dataset(csv_dir / "02_baseline_north_longitudinal_z9m.csv", pts_long, db_north_fem, db_north_ana)

    # Oblique 45 deg datasets (longitudinal + transverse)
    db_obl_long_ana = ana_sub.solve_induced_field(pts_long, b0_oblique)
    db_obl_long_conf = res_oblique_confocal.evaluate_exterior_field(pts_long)
    db_obl_long_shld = res_oblique_shielding.evaluate_exterior_field(pts_long)

    db_obl_trans_ana = ana_sub.solve_induced_field(pts_trans, b0_oblique)
    db_obl_trans_conf = res_oblique_confocal.evaluate_exterior_field(pts_trans)
    db_obl_trans_shld = res_oblique_shielding.evaluate_exterior_field(pts_trans)

    m_obl_conf = compare_magnetic_fields(db_obl_long_ana, db_obl_long_conf)
    m_obl_shld = compare_magnetic_fields(db_obl_long_ana, db_obl_long_shld)
    m_trans_conf = compare_magnetic_fields(db_obl_trans_ana, db_obl_trans_conf)

    save_csv_dataset(csv_dir / "03_oblique45_longitudinal_z9m.csv", pts_long, db_obl_long_conf, db_obl_long_ana)
    save_csv_dataset(csv_dir / "04_oblique45_transverse_z9m.csv", pts_trans, db_obl_trans_conf, db_obl_trans_ana)

    summary["spheroidal_cross_validation"] = {
        "dofs_confocal_volume": res_oblique_confocal.dof_count,
        "dofs_shielding_bc": res_oblique_shielding.dof_count,
        "north_longitudinal_rel_l2_pct": round(m_north.relative_l2_percent, 4),
        "north_longitudinal_rmse_nT": round(m_north.rmse_nT, 4),
        "oblique45_longitudinal_confocal_rel_l2_pct": round(m_obl_conf.relative_l2_percent, 4),
        "oblique45_longitudinal_confocal_rmse_nT": round(m_obl_conf.rmse_nT, 4),
        "oblique45_longitudinal_uniform_shielding_diff_pct": round(m_obl_shld.relative_l2_percent, 4),
        "oblique45_transverse_confocal_rel_l2_pct": round(m_trans_conf.relative_l2_percent, 4),
    }

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.2))
    comp_info = [
        (0, "纵向磁异常分量 ΔBx (nT)"),
        (1, "横向磁异常分量 ΔBy (nT)"),
        (2, "垂向磁异常分量 ΔBz (nT)"),
    ]
    for idx, ylabel in comp_info:
        ax = axes.flat[idx]
        ax.plot(x_long, db_obl_long_ana[:, idx], "-", lw=2.1, color="#1f4e79", label="共焦椭球壳严格解析解")
        ax.plot(x_long, db_obl_long_conf[:, idx], "--", lw=1.8, color="#d62728", label="三维实体薄壳有限元 (共焦)")
        ax.plot(x_long, db_obl_long_shld[:, idx], "-.", lw=1.6, color="#2ca02c", label="磁屏蔽薄层边界有限元 (等厚 d=40mm)")
        ax.set_xlabel("纵向测线坐标 x (m) [y=0, z=9 m]")
        ax.set_ylabel(ylabel)
        ax.set_title(f"({chr(97+idx)}) 航向 ψ=45° 龙骨下方纵向测线 {ylabel.split()[0]}")
        ax.grid(True, ls=":", alpha=0.6)
        ax.legend(fontsize=8.5, loc="best")

    ax3 = axes[1, 1]
    ax3.plot(y_trans, np.linalg.norm(db_obl_trans_ana, axis=1), "-", lw=2.1, color="#1f4e79", label="严格解析解 |ΔB|")
    ax3.plot(y_trans, np.linalg.norm(db_obl_trans_conf, axis=1), "--", lw=1.8, color="#d62728", label="三维共焦实体有限元 |ΔB|")
    ax3.plot(y_trans, db_obl_trans_ana[:, 1], "-", lw=1.7, color="#9467bd", label="严格解析解 ΔBy")
    ax3.plot(y_trans, db_obl_trans_conf[:, 1], ":", lw=2.0, color="#ff7f0e", label="三维共焦实体有限元 ΔBy")
    ax3.set_xlabel("横向测线坐标 y (m) [x=0, z=9 m]")
    ax3.set_ylabel("感应磁异常 (nT)")
    ax3.set_title("(d) 航向 ψ=45° 舯部正下方横向测线对比")
    ax3.grid(True, ls=":", alpha=0.6)
    ax3.legend(fontsize=8.5, loc="best")

    fig.tight_layout()
    fig.savefig(fig_dir / "fig03_spheroidal_longitudinal_transverse_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # Experiment 3: 2D Horizontal Observation Plane (z = 9.0 m) Contour Maps
    # ==========================================================================
    print("[Exp 3/6] Computing 2D Horizontal Plane (z = 9.0 m) Spatial Magnetic Anomaly Maps...")
    xg = np.linspace(-75.0, 75.0, 101)
    yg = np.linspace(-35.0, 35.0, 51)
    XX, YY = np.meshgrid(xg, yg)
    pts_plane = np.column_stack([XX.ravel(), YY.ravel(), np.full(XX.size, 9.0)])

    db_plane_ana = ana_sub.solve_induced_field(pts_plane, b0_oblique)
    db_plane_fem = res_oblique_confocal.evaluate_exterior_field(pts_plane)
    m_plane = compare_magnetic_fields(db_plane_ana, db_plane_fem)
    summary["spheroidal_cross_validation"]["plane_z9m_rel_l2_pct"] = round(m_plane.relative_l2_percent, 4)
    summary["spheroidal_cross_validation"]["plane_z9m_rmse_nT"] = round(m_plane.rmse_nT, 4)
    save_csv_dataset(csv_dir / "05_oblique45_plane_z9m.csv", pts_plane, db_plane_fem, db_plane_ana)

    fig, axes = plt.subplots(2, 3, figsize=(15.2, 7.6), sharex=True, sharey=True)
    maps = [
        (db_plane_ana[:, 0].reshape(XX.shape), "(a) 解析解 ΔBx (nT)", "RdBu_r"),
        (db_plane_ana[:, 1].reshape(XX.shape), "(b) 解析解 ΔBy (nT)", "RdBu_r"),
        (db_plane_ana[:, 2].reshape(XX.shape), "(c) 解析解 ΔBz (nT)", "RdBu_r"),
        (np.linalg.norm(db_plane_ana, axis=1).reshape(XX.shape), "(d) 解析解总磁异常 |ΔB| (nT)", "viridis"),
        (np.linalg.norm(db_plane_fem, axis=1).reshape(XX.shape), "(e) 三维有限元总磁异常 |ΔB| (nT)", "viridis"),
        (np.linalg.norm(db_plane_fem - db_plane_ana, axis=1).reshape(XX.shape), "(f) 解析-有限元残差分布 ||e|| (nT)", "magma"),
    ]
    for ax, (grid_val, title_str, cmap_name) in zip(axes.flat, maps):
        cf = ax.contourf(XX, YY, grid_val, levels=22, cmap=cmap_name)
        hull_proj = Ellipse((0, 0), width=2 * a2, height=2 * b2, edgecolor="white" if cmap_name != "RdBu_r" else "black", facecolor="none", ls="--", lw=1.2)
        ax.add_patch(hull_proj)
        fig.colorbar(cf, ax=ax, shrink=0.88)
        ax.set_title(title_str)
        ax.set_aspect("equal")

    for ax in axes[1, :]:
        ax.set_xlabel("纵向坐标 x (m)")
    for ax in axes[:, 0]:
        ax.set_ylabel("横向坐标 y (m)")

    fig.suptitle("潜艇下方 z = 9.0 m 水平观测面空间磁场分布与有限元残差 (ψ = 45°, I = 45°)", fontsize=12.5, y=1.01)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig04_horizontal_plane_anomaly_maps.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # Experiment 4: Multi-Factor Parametric Scans (Heading, Inclination, mu_r, Aspect, Depth)
    # ==========================================================================
    print("[Exp 4/6] Running Multi-Factor Parametric Scans (Attitude, Material, Depth)...")
    headings = [0.0, 30.0, 45.0, 60.0, 90.0]
    inclinations = [0.0, 30.0, 45.0, 60.0, 90.0]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2))
    heading_peaks = {}
    for h_deg in headings:
        b0_h = background_field_in_ship_frame(
            GeomagneticConfig(50000.0, 45.0, 0.0, h_deg)
        )
        db_h = ana_sub.solve_induced_field(pts_long, b0_h)
        axes[0, 0].plot(x_long, db_h[:, 0], lw=1.7, label=f"ψ = {h_deg:.0f}°")
        axes[0, 1].plot(x_long, np.linalg.norm(db_h, axis=1), lw=1.7, label=f"ψ = {h_deg:.0f}°")
        heading_peaks[f"heading_{int(h_deg)}deg_max_dB_nT"] = round(float(np.max(np.linalg.norm(db_h, axis=1))), 2)

    axes[0, 0].set_title("(a) 不同航向角 ψ 下龙骨测线纵向分量 ΔBx (I=45°)")
    axes[0, 0].set_xlabel("纵向坐标 x (m)")
    axes[0, 0].set_ylabel("ΔBx (nT)")
    axes[0, 0].grid(True, ls=":", alpha=0.6)
    axes[0, 0].legend(fontsize=8.5)

    axes[0, 1].set_title("(b) 不同航向角 ψ 下龙骨测线总磁异常 |ΔB| (I=45°)")
    axes[0, 1].set_xlabel("纵向坐标 x (m)")
    axes[0, 1].set_ylabel("|ΔB| (nT)")
    axes[0, 1].grid(True, ls=":", alpha=0.6)
    axes[0, 1].legend(fontsize=8.5)

    inc_peaks = {}
    for inc_deg in inclinations:
        b0_i = background_field_in_ship_frame(
            GeomagneticConfig(50000.0, inc_deg, 0.0, 0.0)
        )
        db_i = ana_sub.solve_induced_field(pts_long, b0_i)
        axes[1, 0].plot(x_long, db_i[:, 2], lw=1.7, label=f"I = {inc_deg:.0f}°")
        axes[1, 1].plot(x_long, np.linalg.norm(db_i, axis=1), lw=1.7, label=f"I = {inc_deg:.0f}°")
        inc_peaks[f"inc_{int(inc_deg)}deg_max_dB_nT"] = round(float(np.max(np.linalg.norm(db_i, axis=1))), 2)

    axes[1, 0].set_title("(c) 不同地磁倾角 I 下龙骨测线垂向分量 ΔBz (ψ=0°)")
    axes[1, 0].set_xlabel("纵向坐标 x (m)")
    axes[1, 0].set_ylabel("ΔBz (nT)")
    axes[1, 0].grid(True, ls=":", alpha=0.6)
    axes[1, 0].legend(fontsize=8.5)

    axes[1, 1].set_title("(d) 不同地磁倾角 I 下龙骨测线总磁异常 |ΔB| (ψ=0°)")
    axes[1, 1].set_xlabel("纵向坐标 x (m)")
    axes[1, 1].set_ylabel("|ΔB| (nT)")
    axes[1, 1].grid(True, ls=":", alpha=0.6)
    axes[1, 1].legend(fontsize=8.5)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig05_heading_and_inclination_effects.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    summary["attitude_environment_peaks"] = {**heading_peaks, **inc_peaks}

    # Fig 06: Material permeability mu_r, shell thickness / aspect ratio, and depth 1/r^3 decay
    mu_list = np.array([20, 50, 100, 150, 200, 350, 500, 800, 1200, 2000], dtype=float)
    peak_north_mu = []
    peak_east_mu = []
    b0_north_pure = np.array([50000.0, 0.0, 0.0])
    b0_east_pure = np.array([0.0, 50000.0, 0.0])
    for mv in mu_list:
        s_m = ConfocalSpheroidalShellSolver(a2, b2, d, mv)
        peak_north_mu.append(np.max(np.linalg.norm(s_m.solve_induced_field(pts_long, b0_north_pure), axis=1)))
        peak_east_mu.append(np.max(np.linalg.norm(s_m.solve_induced_field(pts_trans, b0_east_pure), axis=1)))

    aspect_ratios = np.array([3.0, 4.5, 6.0, 7.5, 8.89, 10.5, 12.0])
    peak_aspect = []
    for ar in aspect_ratios:
        s_ar = ConfocalSpheroidalShellSolver(b2 * ar, b2, d, mu_r)
        peak_aspect.append(np.max(np.linalg.norm(s_ar.solve_induced_field(pts_long, b0_base), axis=1)))

    z_depths = np.geomspace(5.5, 220.0, 40)
    peak_exact_z = []
    peak_dipole_z = []
    dip = ana_sub.effective_dipole_polarizability_m3()
    m_vec = np.array(
        [
            dip["alpha_longitudinal_m3"] * b0_base[0],
            dip["alpha_transverse_m3"] * b0_base[1],
            dip["alpha_transverse_m3"] * b0_base[2],
        ]
    )
    for zv in z_depths:
        pts_z = np.column_stack([np.linspace(-2.5 * max(a2, zv), 2.5 * max(a2, zv), 201), np.zeros(201), np.full(201, zv)])
        db_ex = ana_sub.solve_induced_field(pts_z, b0_base)
        peak_exact_z.append(np.max(np.linalg.norm(db_ex, axis=1)))

        r_n = np.linalg.norm(pts_z, axis=1, keepdims=True)
        r_h = pts_z / r_n
        m_dot_r = np.sum(r_h * m_vec[None, :], axis=1, keepdims=True)
        db_dip = (3.0 * m_dot_r * r_h - m_vec[None, :]) / (r_n**3)
        peak_dipole_z.append(np.max(np.linalg.norm(db_dip, axis=1)))

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    axes[0].plot(mu_list, peak_north_mu, "o-", lw=2.0, color="#1f77b4", label="纵向磁化峰值 (Bx0=50μT)")
    axes[0].plot(mu_list, peak_east_mu, "s--", lw=2.0, color="#d62728", label="横向磁化峰值 (By0=50μT)")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("壳体相对磁导率 μr")
    axes[0].set_ylabel("测线磁异常峰值 |ΔB|max (nT)")
    axes[0].set_title("(a) 相对磁导率与纵/横向退磁饱和效应")
    axes[0].grid(True, which="both", ls=":", alpha=0.6)
    axes[0].legend(fontsize=8.5)

    axes[1].plot(aspect_ratios, peak_aspect, "^-", lw=2.0, ms=7, color="#2ca02c")
    axes[1].axvline(a2 / b2, color="#7f7f7f", ls="--", label=f"基准潜艇长细比 ({a2/b2:.2f})")
    axes[1].set_xlabel(r"椭球长细比 $a_2 / b_2$ (固定 $b_2=4.5$ m)")
    axes[1].set_ylabel("龙骨测线磁异常峰值 |ΔB|max (nT)")
    axes[1].set_title("(b) 潜艇长细比对空间感应磁场峰值的影响")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(fontsize=8.5)

    axes[2].loglog(z_depths / b2, peak_exact_z, "-", lw=2.2, color="#1f4e79", label="椭球壳严格解析解")
    axes[2].loglog(z_depths / b2, peak_dipole_z, "--", lw=1.9, color="#e31a1c", label=r"远场等效单磁偶极子 ($\propto 1/r^3$)")
    axes[2].axvline(a2 / b2, color="#9467bd", ls=":", lw=1.5, label=r"近/远场分界深度 ($z \approx a_2$)")
    axes[2].set_xlabel(r"无量纲测量深度 $z / b_2$")
    axes[2].set_ylabel("平面最大磁异常 |ΔB|max (nT)")
    axes[2].set_title("(c) 深度衰减特性：近场多极畸变 vs 远场偶极律")
    axes[2].grid(True, which="both", ls=":", alpha=0.6)
    axes[2].legend(fontsize=8.5)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig06_material_aspect_depth_sensitivity.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # Experiment 5: Engineering Extension 1 - Dorsal Sail (Conning Tower) 3D FEM Perturbation
    # ==========================================================================
    print("[Exp 5/6] Running 3D FEM Submarine + Dorsal Sail Superstructure Perturbation...")
    res_hull_only = fem_sub.solve(b0_base, mode="shielding_bc")
    res_with_sail = fem_sub.solve(b0_base, mode="submarine_sail", sail_config=SailConfig())

    pts_keel = np.column_stack([x_long, np.zeros_like(x_long), np.full_like(x_long, 9.0)])
    pts_dorsal = np.column_stack([x_long, np.zeros_like(x_long), np.full_like(x_long, -10.5)])

    db_keel_hull = res_hull_only.evaluate_exterior_field(pts_keel)
    db_keel_sail = res_with_sail.evaluate_exterior_field(pts_keel)

    db_dorsal_hull = res_hull_only.evaluate_exterior_field(pts_dorsal)
    db_dorsal_sail = res_with_sail.evaluate_exterior_field(pts_dorsal)

    keel_sail_diff_pct = (
        np.linalg.norm(db_keel_sail - db_keel_hull) / np.linalg.norm(db_keel_hull) * 100.0
    )
    dorsal_sail_diff_pct = (
        np.linalg.norm(db_dorsal_sail - db_dorsal_hull) / np.linalg.norm(db_dorsal_hull) * 100.0
    )
    summary["sail_superstructure_effect"] = {
        "keel_z9m_relative_perturbation_pct": round(float(keel_sail_diff_pct), 3),
        "keel_z9m_max_local_diff_nT": round(float(np.max(np.linalg.norm(db_keel_sail - db_keel_hull, axis=1))), 3),
        "dorsal_z_minus10p5m_relative_perturbation_pct": round(float(dorsal_sail_diff_pct), 3),
        "dorsal_z_minus10p5m_max_local_diff_nT": round(float(np.max(np.linalg.norm(db_dorsal_sail - db_dorsal_hull, axis=1))), 3),
    }
    save_csv_dataset(csv_dir / "06_submarine_with_sail_keel_z9m.csv", pts_keel, db_keel_sail, db_keel_hull)

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.6))
    axes[0].plot(x_long, np.linalg.norm(db_keel_hull, axis=1), "-", lw=2.0, color="#1f4e79", label="纯椭球耐压壳体 |ΔB|")
    axes[0].plot(x_long, np.linalg.norm(db_keel_sail, axis=1), "--", lw=1.9, color="#d62728", label="带指挥台围壳潜艇 |ΔB|")
    ax0_t = axes[0].twinx()
    ax0_t.plot(x_long, np.linalg.norm(db_keel_sail - db_keel_hull, axis=1), ":", lw=1.8, color="#2ca02c", label="围壳引起的增量 |δB|")
    ax0_t.set_ylabel("围壳扰动增量 |δB| (nT)", color="#2ca02c")
    axes[0].axvspan(6.0, 15.0, color="#f4cccc", alpha=0.35, label="围壳纵向位置区间")
    axes[0].set_xlabel("纵向坐标 x (m)")
    axes[0].set_ylabel("龙骨下方总磁异常 |ΔB| (nT)")
    axes[0].set_title(f"(a) 龙骨下方测线 (z = +9.0 m, 整体扰动 {keel_sail_diff_pct:.2f}%)")
    axes[0].grid(True, ls=":", alpha=0.6)
    axes[0].legend(loc="upper left", fontsize=8.5)

    axes[1].plot(x_long, np.linalg.norm(db_dorsal_hull, axis=1), "-", lw=2.0, color="#1f4e79", label="纯椭球耐压壳体 |ΔB|")
    axes[1].plot(x_long, np.linalg.norm(db_dorsal_sail, axis=1), "--", lw=1.9, color="#d62728", label="带指挥台围壳潜艇 |ΔB|")
    axes[1].fill_between(
        x_long,
        np.linalg.norm(db_dorsal_hull, axis=1),
        np.linalg.norm(db_dorsal_sail, axis=1),
        color="#ff7f0e",
        alpha=0.25,
        label="围壳近场畸变区",
    )
    axes[1].axvspan(6.0, 15.0, color="#f4cccc", alpha=0.35)
    axes[1].set_xlabel("纵向坐标 x (m)")
    axes[1].set_ylabel("背部上方总磁异常 |ΔB| (nT)")
    axes[1].set_title(f"(b) 背部上方浅水测线 (z = -10.5 m, 整体扰动 {dorsal_sail_diff_pct:.2f}%)")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(loc="upper left", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig07_sail_superstructure_perturbation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # Experiment 6: Engineering Extension 2 - Geomagnetic Simulation Coil Uniformity Study
    # ==========================================================================
    print("[Exp 6/6] Running 3D Coil Facility Geomagnetic Uniformity vs Measurement Accuracy...")
    fem_coil_solver = ReducedPotentialFEM3DSolver(
        outer_semi_major_a2=a2,
        outer_semi_minor_b2=b2,
        thickness_d=d,
        relative_permeability=mu_r,
        n_eta=48,
        n_phi=36,
        n_cav=5,
        n_shell=2,
        n_ext=26,
        r_max_m=320.0,
    )
    res_ideal_unif = fem_coil_solver.solve(b0_base, mode="shielding_bc")
    db_ideal_keel = res_ideal_unif.evaluate_exterior_field(pts_keel)

    coil_scales = [0.56, 0.65, 0.76, 0.88, 1.02, 1.25, 1.60, 2.05]
    coil_records = []
    sample_profiles = {}

    x_axis_hull = np.column_stack([np.linspace(-a2, a2, 81), np.zeros(81), np.zeros(81)])
    b_axis_profiles = {}

    for sc in coil_scales:
        facility = TriAxialCoilFacility(hull_length_m=2 * a2, hull_diameter_m=2 * b2, scale_factor=sc)
        u_info = facility.evaluate_hull_uniformity(a2, b2, b0_base)
        res_c = fem_coil_solver.solve(
            lambda pts, fac=facility: fac.evaluate_background_field(pts, b0_base),
            mode="shielding_bc",
        )
        db_c = res_c.evaluate_exterior_field(pts_keel)
        m_c = compare_magnetic_fields(db_ideal_keel, db_c)
        acc_pct = max(0.0, 100.0 - m_c.relative_l2_percent)

        rec = {
            "coil_scale_factor": sc,
            "coil_Lx_m": round(facility.dimensions_xyz_m[0], 1),
            "mean_uniformity_pct": round(u_info["mean_uniformity_pct"], 2),
            "min_uniformity_pct": round(u_info["min_uniformity_pct"], 2),
            "induced_field_accuracy_pct": round(acc_pct, 2),
            "rel_l2_error_pct": round(m_c.relative_l2_percent, 2),
            "rmse_nT": round(m_c.rmse_nT, 2),
        }
        coil_records.append(rec)
        if sc in (0.56, 0.88, 2.05):
            sample_profiles[sc] = (u_info["mean_uniformity_pct"], db_c)
            b_axis_profiles[sc] = (
                u_info["mean_uniformity_pct"],
                facility.evaluate_background_field(x_axis_hull, b0_base),
            )

    summary["coil_uniformity_study"] = coil_records
    pd.DataFrame(coil_records).to_csv(csv_dir / "07_coil_uniformity_accuracy_scan.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4))
    axes[0].axhline(np.linalg.norm(b0_base) / 1000.0, color="black", ls="-", lw=1.6, label="理想均匀地磁场 (50.0 μT)")
    for sc, (u_pct, b_ax) in b_axis_profiles.items():
        axes[0].plot(x_axis_hull[:, 0], np.linalg.norm(b_ax, axis=1) / 1000.0, lw=1.8, label=f"κ={sc:.2f} (均匀度 {u_pct:.1f}%)")
    axes[0].set_xlabel("艇体轴向位置 x (m)")
    axes[0].set_ylabel("模拟背景场模量 |B_coil| (μT)")
    axes[0].set_title("(a) 不同尺寸线圈阵列轴向模拟地磁场分布")
    axes[0].grid(True, ls=":", alpha=0.6)
    axes[0].legend(fontsize=8.2)

    axes[1].plot(x_long, db_ideal_keel[:, 2], "-", lw=2.2, color="black", label="理想均匀场感应 ΔBz")
    colors_c = {0.56: "#d62728", 0.88: "#1f77b4", 2.05: "#2ca02c"}
    styles_c = {0.56: "--", 0.88: "-.", 2.05: ":"}
    for sc, (u_pct, db_c) in sample_profiles.items():
        axes[1].plot(x_long, db_c[:, 2], styles_c[sc], lw=1.9, color=colors_c[sc], label=f"模拟场均匀度 {u_pct:.1f}%")
    axes[1].set_xlabel("龙骨测线坐标 x (m)")
    axes[1].set_ylabel("垂向感应磁异常 ΔBz (nT)")
    axes[1].set_title("(b) 不同场均匀度下的潜艇感应磁场对比")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(fontsize=8.2)

    u_vals = [r["mean_uniformity_pct"] for r in coil_records]
    acc_vals = [r["induced_field_accuracy_pct"] for r in coil_records]
    axes[2].plot(u_vals, acc_vals, "o-", lw=2.2, ms=7, color="#1f4e79")
    axes[2].axhline(90.0, color="#d62728", ls="--", lw=1.3, label="90% 工程测量精度阈值")
    axes[2].axvline(91.0, color="#2ca02c", ls=":", lw=1.5, label="~91% 经济均匀度拐点")
    axes[2].set_xlabel("模拟地磁场空间平均均匀度 (%)")
    axes[2].set_ylabel("潜艇感应磁场测量精度 (%)")
    axes[2].set_title("(c) 地磁模拟均匀度与感应场测量精度关系")
    axes[2].grid(True, ls=":", alpha=0.6)
    axes[2].legend(fontsize=8.2, loc="lower right")

    fig.tight_layout()
    fig.savefig(fig_dir / "fig08_coil_uniformity_simulation_study.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    summary["total_runtime_seconds"] = round(time.perf_counter() - t_start, 2)
    with (csv_dir / "experiment_summary.json").open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("=" * 72)
    print(f"ALL 6 EXPERIMENTS & 8 FIGURES COMPLETED IN {summary['total_runtime_seconds']}s!")
    print(f"Summary saved to: {csv_dir / 'experiment_summary.json'}")
    print("=" * 72)


if __name__ == "__main__":
    main()
