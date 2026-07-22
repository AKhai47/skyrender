"""Pixel distribution diagnostics for --stats. No network or filesystem concerns."""

from __future__ import annotations

import numpy as np
from astropy.stats import mad_std, sigma_clipped_stats

PERCENTILES = [1, 16, 50, 84, 95, 99, 99.9, 100]


def compute_stats(data: np.ndarray) -> dict:
    """Compute the pixel distribution summary for a cleaned 2D array."""
    pct_values = {p: float(np.percentile(data, p)) for p in PERCENTILES}
    _, sc_median, sc_std = sigma_clipped_stats(data)
    p99 = pct_values[99]
    above_p99 = data > p99

    return {
        "shape": data.shape,
        "dtype": str(data.dtype),
        "min": float(np.min(data)),
        "max": float(np.max(data)),
        "percentiles": pct_values,
        "sigma_clipped_median": float(sc_median),
        "sigma_clipped_std": float(sc_std),
        "mad_std": float(mad_std(data)),
        "count_above_p99": int(above_p99.sum()),
        "fraction_above_p99": float(above_p99.mean()),
    }


def format_stats(stats: dict) -> str:
    """Render a compute_stats() dict as a readable report."""
    pct = stats["percentiles"]
    lines = [
        f"shape: {stats['shape']}   dtype: {stats['dtype']}",
        "",
        "percentiles:",
        f"  min       (0)    : {stats['min']:>14,.2f}",
        f"  1st       pct    : {pct[1]:>14,.2f}",
        f"  16th      pct    : {pct[16]:>14,.2f}",
        f"  median    (50th) : {pct[50]:>14,.2f}",
        f"  84th      pct    : {pct[84]:>14,.2f}",
        f"  95th      pct    : {pct[95]:>14,.2f}",
        f"  99th      pct    : {pct[99]:>14,.2f}",
        f"  99.9th    pct    : {pct[99.9]:>14,.2f}",
        f"  max       (100)  : {stats['max']:>14,.2f}",
        "",
        f"sigma-clipped median: {stats['sigma_clipped_median']:,.2f}   "
        f"sigma-clipped std: {stats['sigma_clipped_std']:,.2f}   "
        f"mad_std: {stats['mad_std']:,.2f}",
        f"pixels above 99th pct: {stats['count_above_p99']:,} "
        f"({stats['fraction_above_p99'] * 100:.2f}%)",
        "",
        f"median -> 99.9th pct span: {pct[99.9] - pct[50]:,.2f}   "
        f"(median -> 99th pct span: {pct[99] - pct[50]:,.2f})",
        "The bigger that first span relative to the second, the more "
        "display range a percentile/zscale interval wastes on a handful "
        "of bright pixels.",
    ]
    return "\n".join(lines)
