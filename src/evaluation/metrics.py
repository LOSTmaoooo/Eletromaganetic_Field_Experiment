"""Error evaluation metrics for cross-validating analytical and FEM solutions."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class FieldComparisonMetrics:
    """Quantitative discrepancy metrics between analytical reference and numerical simulation."""

    rmse_nT: float
    max_abs_error_nT: float
    relative_l2_error: float

    @property
    def relative_l2_percent(self) -> float:
        return 100.0 * self.relative_l2_error


def compare_magnetic_fields(
    b_reference_nT: np.ndarray,
    b_numerical_nT: np.ndarray,
    eps: float = 1e-12,
) -> FieldComparisonMetrics:
    """Compute RMSE, maximum pointwise error, and relative L2 norm error."""
    ref = np.asarray(b_reference_nT, dtype=float)
    num = np.asarray(b_numerical_nT, dtype=float)
    if ref.shape != num.shape:
        raise ValueError(f"Field shape mismatch: reference {ref.shape} vs numerical {num.shape}")

    diff = num - ref
    rmse = float(np.sqrt(np.mean(diff**2)))
    max_abs = float(np.max(np.abs(diff)))
    rel_l2 = float(np.linalg.norm(diff) / max(float(np.linalg.norm(ref)), eps))
    return FieldComparisonMetrics(
        rmse_nT=rmse,
        max_abs_error_nT=max_abs,
        relative_l2_error=rel_l2,
    )
