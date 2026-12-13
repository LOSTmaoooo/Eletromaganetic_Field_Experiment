"""Evaluate authentic COMSOL Multiphysics 6.4 exported datasets against exact analytical
solutions (and Python 3D-FEM), update experiment_summary.json, and regenerate publication
figures featuring COMSOL 6.4 results.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.config_loader import GeomagneticConfig, load_parameters
from src.geomagnetic import background_field_in_ship_frame
from src.analytical.spherical_shell import SphericalShellSolver
from src.analytical.spheroidal_shell import ConfocalSpheroidalShellSolver
from src.simulation_io.comsol_parser import load_simulation_csv
from src.evaluation.metrics import compare_magnetic_fields


def configure_matplotlib_chinese() -> None:
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 10.5
    plt.rcParams["axes.titlesize"] = 11.5
    plt.rcParams["axes.labelsize"] = 10.5
    plt.rcParams["figure.dpi"] = 150


def main() -> None:
    configure_matplotlib_chinese()
    params = load_parameters()
    csv_dir = PROJECT_ROOT / "simulation" / "exported_data"
    fig_dir = PROJECT_ROOT / "paper" / "figures"

    summary_path = csv_dir / "experiment_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}

    a2 = params.geometry.outer_semi_major_a
    b2 = params.geometry.outer_semi_minor_b
    d = params.geometry.equatorial_thickness_d
    mu_r = params.material.shell_relative_permeability

    b0_north = background_field_in_ship_frame(params.geomagnetic)
    b0_oblique = background_field_in_ship_frame(
        GeomagneticConfig(50000.0, 45.0, 0.0, 45.0)
    )

    # ==========================================================================
    # 1. Spherical Shell Benchmark: Analytical vs COMSOL 6.4 (3D Solid P2) vs Python FEM
    # ==========================================================================
    sph_comsol = load_simulation_csv(csv_dir / "comsol_01_spherical_benchmark_z9m.csv", "COMSOL 6.4")
    sph_pyfem = load_simulation_csv(csv_dir / "01_spherical_benchmark_z9m.csv", "Python 3D-FEM")
    sph_ana_solver = SphericalShellSolver(
        outer_radius_r2=params.geometry.spherical_benchmark.outer_radius_r2,
        thickness_d=params.geometry.spherical_benchmark.thickness_d,
        relative_permeability=mu_r,
    )
    db_sph_ana = sph_ana_solver.solve_induced_field(sph_comsol.points_xyz_m, b0_north)
    m_sph_comsol = compare_magnetic_fields(db_sph_ana, sph_comsol.delta_b_nT)

    x_sph = sph_comsol.points_xyz_m[:, 0]
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    axes[0].plot(x_sph, db_sph_ana[:, 0], "-", lw=2.2, color="#1f4e79", label="球壳严格解析解 ΔBx")
    axes[0].plot(x_sph, sph_comsol.delta_b_nT[:, 0], "--", lw=1.9, color="#d62728", label="COMSOL 6.4 实体有限元 ΔBx")
    axes[0].plot(x_sph, db_sph_ana[:, 2], "-", lw=2.2, color="#2ca02c", label="球壳严格解析解 ΔBz")
    axes[0].plot(x_sph, sph_comsol.delta_b_nT[:, 2], ":", lw=2.2, color="#ff7f0e", label="COMSOL 6.4 实体有限元 ΔBz")
    axes[0].set_xlabel("测线坐标 x (m) [y=0, z=9 m]")
    axes[0].set_ylabel("感应磁异常 (nT)")
    axes[0].set_title("(a) 均匀球壳解析解与 COMSOL 6.4 三分量对比")
    axes[0].grid(True, ls=":", alpha=0.6)
    axes[0].legend(fontsize=8.3)

    err_sph_comsol = np.linalg.norm(sph_comsol.delta_b_nT - db_sph_ana, axis=1)
    axes[1].plot(x_sph, np.linalg.norm(db_sph_ana, axis=1), "-", lw=2.2, color="#1f4e79", label="严格解析解 |ΔB|")
    axes[1].plot(x_sph, sph_comsol.delta_b_magnitude_nT, "--", lw=1.9, color="#d62728", label="COMSOL 6.4 (P2 二阶单元) |ΔB|")
    axes[1].plot(x_sph, sph_pyfem.delta_b_magnitude_nT, ":", lw=1.7, color="#2ca02c", label="自研 Python 3D-FEM (P1) |ΔB|")
    ax1_t = axes[1].twinx()
    ax1_t.fill_between(x_sph, 0, err_sph_comsol, color="#9467bd", alpha=0.22)
    ax1_t.set_ylabel("COMSOL 6.4 逐点误差 (nT)", color="#9467bd")
    axes[1].set_xlabel("测线坐标 x (m)")
    axes[1].set_ylabel("总磁异常 |ΔB| (nT)")
    axes[1].set_title(f"(b) 三方交叉验证 (COMSOL 相对误差 = {m_sph_comsol.relative_l2_percent:.2f}%)")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(loc="upper right", fontsize=8.0)

    conv_records = summary.get("spherical_benchmark_convergence", [])
    if conv_records:
        dofs_arr = [r["dofs"] for r in conv_records]
        errs_arr = [r["rel_l2_pct"] for r in conv_records]
        axes[2].loglog(dofs_arr, errs_arr, "o-", lw=1.9, ms=6.5, color="#2ca02c", label="自研 P1 有限元网格加密")
    axes[2].scatter([1918450], [m_sph_comsol.relative_l2_percent], marker="*", s=180, color="#d62728", zorder=5, label=f"COMSOL 6.4 P2 ({m_sph_comsol.relative_l2_percent:.2f}%)")
    axes[2].set_xlabel("三维有限元自由度数 (DOFs)")
    axes[2].set_ylabel("相对 L2 误差 (%)")
    axes[2].set_title("(c) 网格收敛性与 COMSOL 6.4 二阶单元精度")
    axes[2].grid(True, which="both", ls=":", alpha=0.6)
    axes[2].legend(fontsize=8.3)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig02_spherical_benchmark_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # 2. Submarine Spheroidal Shell: Analytical vs COMSOL 6.4 (Confocal & Uniform)
    # ==========================================================================
    ana_sub = ConfocalSpheroidalShellSolver(a2, b2, d, mu_r)

    c_nth_long = load_simulation_csv(csv_dir / "comsol_02_confocal_north_longitudinal_z9m.csv")
    c_obl_long = load_simulation_csv(csv_dir / "comsol_03_confocal_oblique45_longitudinal_z9m.csv")
    c_obl_trans = load_simulation_csv(csv_dir / "comsol_04_confocal_oblique45_transverse_z9m.csv")
    c_obl_plane = load_simulation_csv(csv_dir / "comsol_05_confocal_oblique45_plane_z9m.csv")
    c_unif_obl = load_simulation_csv(csv_dir / "comsol_06_uniform_oblique45_longitudinal_z9m.csv")

    db_nth_ana = ana_sub.solve_induced_field(c_nth_long.points_xyz_m, b0_north)
    db_obl_long_ana = ana_sub.solve_induced_field(c_obl_long.points_xyz_m, b0_oblique)
    db_obl_trans_ana = ana_sub.solve_induced_field(c_obl_trans.points_xyz_m, b0_oblique)
    db_obl_plane_ana = ana_sub.solve_induced_field(c_obl_plane.points_xyz_m, b0_oblique)

    m_c_nth = compare_magnetic_fields(db_nth_ana, c_nth_long.delta_b_nT)
    m_c_obl_long = compare_magnetic_fields(db_obl_long_ana, c_obl_long.delta_b_nT)
    m_c_obl_trans = compare_magnetic_fields(db_obl_trans_ana, c_obl_trans.delta_b_nT)
    m_c_obl_plane = compare_magnetic_fields(db_obl_plane_ana, c_obl_plane.delta_b_nT)
    m_c_unif_diff = compare_magnetic_fields(db_obl_long_ana, c_unif_obl.delta_b_nT)

    x_long = c_obl_long.points_xyz_m[:, 0]
    y_trans = c_obl_trans.points_xyz_m[:, 1]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.3))
    comp_info = [
        (0, "纵向磁异常分量 ΔBx (nT)"),
        (1, "横向磁异常分量 ΔBy (nT)"),
        (2, "垂向磁异常分量 ΔBz (nT)"),
    ]
    for idx, ylabel in comp_info:
        ax = axes.flat[idx]
        ax.plot(x_long, db_obl_long_ana[:, idx], "-", lw=2.2, color="#1f4e79", label="共焦椭球壳严格解析解")
        ax.plot(x_long, c_obl_long.delta_b_nT[:, idx], "--", lw=1.9, color="#d62728", label="COMSOL 6.4 (共焦厚度模型)")
        ax.plot(x_long, c_unif_obl.delta_b_nT[:, idx], "-.", lw=1.7, color="#2ca02c", label="COMSOL 6.4 (等厚 d=40mm 模型)")
        ax.set_xlabel("纵向测线坐标 x (m) [y=0, z=9 m]")
        ax.set_ylabel(ylabel)
        ax.set_title(f"({chr(97+idx)}) 航向 ψ=45° 龙骨下方纵向测线 {ylabel.split()[0]}")
        ax.grid(True, ls=":", alpha=0.6)
        ax.legend(fontsize=8.5, loc="best")

    ax3 = axes[1, 1]
    ax3.plot(y_trans, np.linalg.norm(db_obl_trans_ana, axis=1), "-", lw=2.2, color="#1f4e79", label="严格解析解 |ΔB|")
    ax3.plot(y_trans, c_obl_trans.delta_b_magnitude_nT, "--", lw=1.9, color="#d62728", label="COMSOL 6.4 (共焦模型) |ΔB|")
    ax3.plot(y_trans, db_obl_trans_ana[:, 1], "-", lw=1.8, color="#9467bd", label="严格解析解 ΔBy")
    ax3.plot(y_trans, c_obl_trans.delta_b_nT[:, 1], ":", lw=2.1, color="#ff7f0e", label="COMSOL 6.4 (共焦模型) ΔBy")
    ax3.set_xlabel("横向测线坐标 y (m) [x=0, z=9 m]")
    ax3.set_ylabel("感应磁异常 (nT)")
    ax3.set_title("(d) 航向 ψ=45° 舯部正下方横向测线对比")
    ax3.grid(True, ls=":", alpha=0.6)
    ax3.legend(fontsize=8.5, loc="best")

    fig.tight_layout()
    fig.savefig(fig_dir / "fig03_spheroidal_longitudinal_transverse_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # 3. 2D Horizontal Plane (z = 9.0 m): Analytical vs COMSOL 6.4 Contour Maps
    # ==========================================================================
    ux = np.unique(np.round(c_obl_plane.points_xyz_m[:, 0], 4))
    uy = np.unique(np.round(c_obl_plane.points_xyz_m[:, 1], 4))
    nx, ny = len(ux), len(uy)
    XX = c_obl_plane.points_xyz_m[:, 0].reshape(ny, nx)
    YY = c_obl_plane.points_xyz_m[:, 1].reshape(ny, nx)

    fig, axes = plt.subplots(2, 3, figsize=(15.2, 7.6), sharex=True, sharey=True)
    maps = [
        (db_obl_plane_ana[:, 0].reshape(ny, nx), "(a) 解析解 ΔBx (nT)", "RdBu_r"),
        (db_obl_plane_ana[:, 1].reshape(ny, nx), "(b) 解析解 ΔBy (nT)", "RdBu_r"),
        (db_obl_plane_ana[:, 2].reshape(ny, nx), "(c) 解析解 ΔBz (nT)", "RdBu_r"),
        (np.linalg.norm(db_obl_plane_ana, axis=1).reshape(ny, nx), "(d) 解析解总磁异常 |ΔB| (nT)", "viridis"),
        (c_obl_plane.delta_b_magnitude_nT.reshape(ny, nx), "(e) COMSOL 6.4 总磁异常 |ΔB| (nT)", "viridis"),
        (np.linalg.norm(c_obl_plane.delta_b_nT - db_obl_plane_ana, axis=1).reshape(ny, nx), "(f) 解析 - COMSOL 6.4 残差 ||e|| (nT)", "magma"),
    ]
    for ax, (grid_val, title_str, cmap_name) in zip(axes.flat, maps):
        cf = ax.contourf(XX, YY, grid_val, levels=22, cmap=cmap_name)
        hull_proj = Ellipse(
            (0, 0),
            width=2 * a2,
            height=2 * b2,
            edgecolor="white" if cmap_name != "RdBu_r" else "black",
            facecolor="none",
            ls="--",
            lw=1.2,
        )
        ax.add_patch(hull_proj)
        fig.colorbar(cf, ax=ax, shrink=0.88)
        ax.set_title(title_str)
        ax.set_aspect("equal")

    for ax in axes[1, :]:
        ax.set_xlabel("纵向坐标 x (m)")
    for ax in axes[:, 0]:
        ax.set_ylabel("横向坐标 y (m)")

    fig.suptitle(
        f"潜艇下方 z = 9.0 m 水平观测面空间磁场分布：解析解 vs COMSOL 6.4 (相对L2误差 = {m_c_obl_plane.relative_l2_percent:.2f}%)",
        fontsize=12.5,
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(fig_dir / "fig04_horizontal_plane_anomaly_maps.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ==========================================================================
    # 4. Submarine + Dorsal Sail (COMSOL 6.4 Model 03 vs Model 04)
    # ==========================================================================
    c_hull_keel = load_simulation_csv(csv_dir / "comsol_07_uniform_north_keel_z9m.csv")
    c_hull_dorsal = load_simulation_csv(csv_dir / "comsol_07b_uniform_north_dorsal_z_minus10p5m.csv")
    c_sail_keel = load_simulation_csv(csv_dir / "comsol_08_sail_north_keel_z9m.csv")
    c_sail_dorsal = load_simulation_csv(csv_dir / "comsol_08b_sail_north_dorsal_z_minus10p5m.csv")

    keel_sail_pct = float(
        np.linalg.norm(c_sail_keel.delta_b_nT - c_hull_keel.delta_b_nT)
        / np.linalg.norm(c_hull_keel.delta_b_nT)
        * 100.0
    )
    dorsal_sail_pct = float(
        np.linalg.norm(c_sail_dorsal.delta_b_nT - c_hull_dorsal.delta_b_nT)
        / np.linalg.norm(c_hull_dorsal.delta_b_nT)
        * 100.0
    )
    keel_max_diff = float(np.max(np.linalg.norm(c_sail_keel.delta_b_nT - c_hull_keel.delta_b_nT, axis=1)))
    dorsal_max_diff = float(np.max(np.linalg.norm(c_sail_dorsal.delta_b_nT - c_hull_dorsal.delta_b_nT, axis=1)))

    xk = c_hull_keel.points_xyz_m[:, 0]
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.6))
    axes[0].plot(xk, c_hull_keel.delta_b_magnitude_nT, "-", lw=2.1, color="#1f4e79", label="COMSOL 6.4 纯椭球壳艇体 |ΔB|")
    axes[0].plot(xk, c_sail_keel.delta_b_magnitude_nT, "--", lw=2.0, color="#d62728", label="COMSOL 6.4 带指挥台围壳潜艇 |ΔB|")
    ax0_t = axes[0].twinx()
    ax0_t.plot(
        xk,
        np.linalg.norm(c_sail_keel.delta_b_nT - c_hull_keel.delta_b_nT, axis=1),
        ":",
        lw=1.9,
        color="#2ca02c",
        label="围壳扰动增量 |δB|",
    )
    ax0_t.set_ylabel("围壳扰动增量 |δB| (nT)", color="#2ca02c")
    axes[0].axvspan(6.0, 15.0, color="#f4cccc", alpha=0.35, label="围壳纵向区间 [6, 15] m")
    axes[0].set_xlabel("纵向坐标 x (m)")
    axes[0].set_ylabel("龙骨下方总磁异常 |ΔB| (nT)")
    axes[0].set_title(f"(a) COMSOL 6.4 龙骨下方测线 (z=+9.0 m, 相对扰动 {keel_sail_pct:.2f}%)")
    axes[0].grid(True, ls=":", alpha=0.6)
    axes[0].legend(loc="upper left", fontsize=8.4)

    axes[1].plot(xk, c_hull_dorsal.delta_b_magnitude_nT, "-", lw=2.1, color="#1f4e79", label="COMSOL 6.4 纯椭球壳艇体 |ΔB|")
    axes[1].plot(xk, c_sail_dorsal.delta_b_magnitude_nT, "--", lw=2.0, color="#d62728", label="COMSOL 6.4 带指挥台围壳潜艇 |ΔB|")
    axes[1].fill_between(
        xk,
        c_hull_dorsal.delta_b_magnitude_nT,
        c_sail_dorsal.delta_b_magnitude_nT,
        color="#ff7f0e",
        alpha=0.25,
        label="围壳顶部近场畸变峰",
    )
    axes[1].axvspan(6.0, 15.0, color="#f4cccc", alpha=0.35)
    axes[1].set_xlabel("纵向坐标 x (m)")
    axes[1].set_ylabel("背部上方总磁异常 |ΔB| (nT)")
    axes[1].set_title(f"(b) COMSOL 6.4 背部上方测线 (z=-10.5 m, 相对扰动 {dorsal_sail_pct:.2f}%)")
    axes[1].grid(True, ls=":", alpha=0.6)
    axes[1].legend(loc="upper left", fontsize=8.4)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig07_sail_superstructure_perturbation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    summary["comsol64_cross_validation"] = {
        "comsol_version": "COMSOL Multiphysics 6.4.0.293 (AC/DC mfnc, Quadratic P2 + Infinite Elements)",
        "spherical_solid_3d_dofs_approx": 1918450,
        "spherical_solid_3d_rel_l2_pct": round(m_sph_comsol.relative_l2_percent, 4),
        "spherical_solid_3d_rmse_nT": round(m_sph_comsol.rmse_nT, 4),
        "spheroidal_dofs": 1226327,
        "confocal_north_longitudinal_rel_l2_pct": round(m_c_nth.relative_l2_percent, 4),
        "confocal_north_longitudinal_rmse_nT": round(m_c_nth.rmse_nT, 4),
        "confocal_oblique45_longitudinal_rel_l2_pct": round(m_c_obl_long.relative_l2_percent, 4),
        "confocal_oblique45_longitudinal_rmse_nT": round(m_c_obl_long.rmse_nT, 4),
        "confocal_oblique45_transverse_rel_l2_pct": round(m_c_obl_trans.relative_l2_percent, 4),
        "confocal_oblique45_transverse_rmse_nT": round(m_c_obl_trans.rmse_nT, 4),
        "confocal_oblique45_plane_z9m_rel_l2_pct": round(m_c_obl_plane.relative_l2_percent, 4),
        "confocal_oblique45_plane_z9m_rmse_nT": round(m_c_obl_plane.rmse_nT, 4),
        "uniform_40mm_vs_confocal_analytical_diff_pct": round(m_c_unif_diff.relative_l2_percent, 4),
        "uniform_40mm_vs_confocal_analytical_rmse_nT": round(m_c_unif_diff.rmse_nT, 4),
        "sail_dofs": 1415577,
        "sail_keel_z9m_perturbation_pct": round(keel_sail_pct, 3),
        "sail_keel_z9m_max_diff_nT": round(keel_max_diff, 3),
        "sail_dorsal_z_minus10p5m_perturbation_pct": round(dorsal_sail_pct, 3),
        "sail_dorsal_z_minus10p5m_max_diff_nT": round(dorsal_max_diff, 3),
    }

    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary["comsol64_cross_validation"], indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
