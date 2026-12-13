"""Publication-style plotting interfaces for submarine spatial magnetic field analysis."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def plot_line_profile_comparison(
    coord_m: np.ndarray,
    b_analytical_nT: np.ndarray,
    b_fem_nT: np.ndarray | None = None,
    axis_label: str = "x (m)",
    save_path: str | Path | None = None,
) -> plt.Figure:
    """Plot 3-component induced magnetic anomaly (dBx, dBy, dBz) and |dB| along a survey line."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    comp_names = [r"$\Delta B_x$ (nT)", r"$\Delta B_y$ (nT)", r"$\Delta B_z$ (nT)", r"$|\Delta \mathbf{B}|$ (nT)"]

    ana_mag = np.linalg.norm(b_analytical_nT, axis=1)
    ana_series = [b_analytical_nT[:, 0], b_analytical_nT[:, 1], b_analytical_nT[:, 2], ana_mag]

    fem_series = None
    if b_fem_nT is not None:
        fem_mag = np.linalg.norm(b_fem_nT, axis=1)
        fem_series = [b_fem_nT[:, 0], b_fem_nT[:, 1], b_fem_nT[:, 2], fem_mag]

    for idx, ax in enumerate(axes.flat):
        ax.plot(coord_m, ana_series[idx], label="Analytical (Spheroidal Shell)", linewidth=1.8)
        if fem_series is not None:
            ax.plot(coord_m, fem_series[idx], "--", label="FEM (COMSOL/Ansys)", linewidth=1.5)
        ax.set_ylabel(comp_names[idx])
        ax.grid(True, linestyle=":", alpha=0.6)
        ax.legend(loc="best", fontsize=9)

    axes[1, 0].set_xlabel(axis_label)
    axes[1, 1].set_xlabel(axis_label)
    fig.tight_layout()

    if save_path is not None:
        out = Path(save_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=300, bbox_inches="tight")
    return fig


def plot_horizontal_anomaly_map(
    x_grid_m: np.ndarray,
    y_grid_m: np.ndarray,
    field_2d_nT: np.ndarray,
    title: str = r"Horizontal Magnetic Anomaly $|\Delta \mathbf{B}|$ (nT)",
    save_path: str | Path | None = None,
) -> plt.Figure:
    """Plot 2D contour distribution of spatial magnetic anomaly on a horizontal observation plane."""
    fig, ax = plt.subplots(figsize=(9, 4.8))
    contour = ax.contourf(x_grid_m, y_grid_m, field_2d_nT, levels=24, cmap="RdBu_r")
    fig.colorbar(contour, ax=ax, label="Magnetic Anomaly (nT)")
    ax.set_xlabel("Longitudinal x (m)")
    ax.set_ylabel("Transverse y (m)")
    ax.set_title(title)
    ax.set_aspect("equal")
    fig.tight_layout()

    if save_path is not None:
        out = Path(save_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=300, bbox_inches="tight")
    return fig
