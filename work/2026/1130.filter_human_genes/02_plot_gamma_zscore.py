#!/usr/bin/env python3
"""Plot GC content against −MFE with points colored by Gamma-based z-score."""

from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable


EXPERIMENT_DIR = Path(__file__).resolve().parent
GABARAP_TRANSCRIPT = "NM_007278.2"
REQUIRED_COLUMNS = ("gene_name", "transcript", "GC", "free_energy", "gamma_zscore")
ZSCORE_LIMIT = 3.0
ZSCORE_COLORMAP = LinearSegmentedColormap.from_list(
    "blue_gray_red",
    ["#2166AC", "#BDBDBD", "#B2182B"],
)
ZSCORE_NORM = Normalize(vmin=-ZSCORE_LIMIT, vmax=ZSCORE_LIMIT, clip=True)


def load_plot_data(
    input_path: Path,
) -> tuple[pd.DataFrame, int, int, tuple[str, ...]]:
    """Load z-score results and retain rows with valid plot coordinates."""
    if not input_path.is_file():
        raise FileNotFoundError(f"Input TSV not found: {input_path}")

    frame = pd.read_csv(input_path, sep="\t", dtype=str, keep_default_na=False)
    missing_columns = set(REQUIRED_COLUMNS) - set(frame.columns)
    if missing_columns:
        raise ValueError(f"Input is missing required columns: {sorted(missing_columns)}")
    original_columns = tuple(frame.columns)

    frame["_gc"] = pd.to_numeric(frame["GC"], errors="coerce")
    frame["_free_energy"] = pd.to_numeric(frame["free_energy"], errors="coerce")
    frame["_zscore"] = pd.to_numeric(frame["gamma_zscore"], errors="coerce")
    coordinate_valid = (
        np.isfinite(frame["_gc"])
        & np.isfinite(frame["_free_energy"])
        & frame["transcript"].str.strip().ne("")
        & frame["gene_name"].str.strip().ne("")
    )
    excluded_count = int((~coordinate_valid).sum())
    frame = frame.loc[coordinate_valid].copy()
    if frame.empty:
        raise ValueError("No rows have valid gene, transcript, GC, and free_energy values")

    frame["_minus_mfe"] = -frame["_free_energy"]
    frame["_is_gabarap"] = (
        frame["gene_name"].str.strip().str.casefold().eq("gabarap")
        | frame["transcript"].eq(GABARAP_TRANSCRIPT)
    )
    gabarap_count = int(frame["_is_gabarap"].sum())
    if gabarap_count != 1:
        raise ValueError(f"Expected exactly one valid GABARAP row; found {gabarap_count}")

    missing_zscore_count = int((~np.isfinite(frame["_zscore"])).sum())
    return frame, excluded_count, missing_zscore_count, original_columns


def fit_gabarap_curves(frame: pd.DataFrame) -> tuple[np.ndarray, float]:
    """Fit a quadratic and calculate its vertical offset through GABARAP."""
    if frame["_gc"].nunique() < 3:
        raise ValueError("At least three distinct GC values are required to add curves")

    coefficients = np.polyfit(
        frame["_gc"].to_numpy(dtype=float),
        frame["_minus_mfe"].to_numpy(dtype=float),
        deg=2,
    )
    gabarap = frame.loc[frame["_is_gabarap"]].iloc[0]
    fitted_gabarap = float(np.polyval(coefficients, float(gabarap["_gc"])))
    offset = float(gabarap["_minus_mfe"]) - fitted_gabarap
    return coefficients, offset


def plot_data(
    frame: pd.DataFrame,
    output_path: Path,
    curves: tuple[np.ndarray, float] | None = None,
) -> None:
    """Save the z-score-colored GC versus −MFE scatter plot."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    has_zscore = np.isfinite(frame["_zscore"])
    with_zscore = frame.loc[has_zscore]
    without_zscore = frame.loc[~has_zscore]
    gabarap = frame.loc[frame["_is_gabarap"]].iloc[0]

    fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
    ax.scatter(
        with_zscore["_gc"],
        with_zscore["_minus_mfe"],
        c=with_zscore["_zscore"],
        cmap=ZSCORE_COLORMAP,
        norm=ZSCORE_NORM,
        s=24,
        edgecolors="none",
        label="Transcript with gamma_zscore",
        rasterized=True,
    )
    if not without_zscore.empty:
        ax.scatter(
            without_zscore["_gc"],
            without_zscore["_minus_mfe"],
            s=24,
            color="#A0A0A0",
            alpha=0.75,
            edgecolors="none",
            label="Missing gamma_zscore",
            rasterized=True,
        )

    ax.scatter(
        [gabarap["_gc"]],
        [gabarap["_minus_mfe"]],
        s=115,
        facecolors="none",
        edgecolors="#111111",
        linewidths=1.6,
        label="GABARAP",
        zorder=4,
    )
    ax.annotate(
        "GABARAP",
        (gabarap["_gc"], gabarap["_minus_mfe"]),
        xytext=(8, 8),
        textcoords="offset points",
        color="#202020",
        fontsize=10,
        fontweight="bold",
    )

    if curves is not None:
        coefficients, offset = curves
        x_line = np.linspace(
            float(frame["_gc"].min()),
            float(frame["_gc"].max()),
            500,
        )
        trendline = np.polyval(coefficients, x_line)
        ax.plot(
            x_line,
            trendline,
            color="#808080",
            linewidth=2,
            label="Quadratic trendline",
        )
        ax.plot(
            x_line,
            trendline + offset,
            color="#C43C39",
            linestyle="--",
            linewidth=2,
            label="Parallel trendline through GABARAP",
        )

    fig.colorbar(
        ScalarMappable(norm=ZSCORE_NORM, cmap=ZSCORE_COLORMAP),
        ax=ax,
        label="Gamma-based normal score (clipped to ±3)",
    )
    ax.set_xlabel("GC content (%)")
    ax.set_ylabel("Predicted RNA structure strength, −MFE (kcal/mol)")
    ax.set_title(
        "GC Content versus Predicted RNA Structure Strength\n"
        "Colored by Gamma-based Normal Score"
    )
    ax.text(
        0.02,
        0.98,
        f"n = {len(frame):,} transcripts",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=10,
        color="#3F4A56",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 3},
    )
    ax.grid(True, color="#D9DEE5", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False, loc="best")

    temporary_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            suffix=".png", dir=output_path.parent, delete=False
        ) as temporary:
            temporary_path = Path(temporary.name)
        fig.savefig(temporary_path, dpi=300, format="png", facecolor="white")
        os.replace(temporary_path, output_path)
    finally:
        plt.close(fig)
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


def write_filtered_rows(
    frame: pd.DataFrame,
    curves: tuple[np.ndarray, float],
    original_columns: tuple[str, ...],
    output_path: Path,
) -> int:
    """Write above-threshold rows with descending z-scores and missing last."""
    coefficients, offset = curves
    fitted_values = np.polyval(coefficients, frame["_gc"].to_numpy(dtype=float))
    threshold_values = fitted_values + offset
    selected = (
        frame["_minus_mfe"].to_numpy(dtype=float) >= threshold_values
    ) | frame["_is_gabarap"].to_numpy(dtype=bool)
    output = frame.loc[selected].sort_values(
        "_zscore",
        ascending=False,
        na_position="last",
        kind="stable",
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output.loc[:, list(original_columns)].to_csv(
        output_path,
        sep="\t",
        index=False,
        lineterminator="\n",
    )
    return len(output)


def parse_args() -> argparse.Namespace:
    """Parse the required input and optional plot settings."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input_tsv",
        type=Path,
        help="TSV with GC, free_energy, and gamma_zscore",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=EXPERIMENT_DIR / "02_gc_vs_mfe_gamma_zscore.png",
        help="Output plot path (default: %(default)s)",
    )
    parser.add_argument(
        "--filtered-output",
        type=Path,
        default=EXPERIMENT_DIR / "02_genes_on_or_above_gabarap_threshold.tsv",
        help="Filtered TSV path (default: %(default)s)",
    )
    parser.add_argument(
        "--add_curves",
        action="store_true",
        help="Add a quadratic trendline and a parallel curve through GABARAP",
    )
    return parser.parse_args()


def main() -> int:
    """Load z-score results and create the scatter plot."""
    args = parse_args()
    try:
        print(f"Reading input TSV: {args.input_tsv}")
        frame, excluded_count, missing_zscore_count, original_columns = load_plot_data(
            args.input_tsv
        )
        fitted_curves = fit_gabarap_curves(frame)
        visible_curves = fitted_curves if args.add_curves else None
        print(f"Transcripts plotted: {len(frame)}")
        print(f"Rows skipped for invalid plot coordinates: {excluded_count}")
        print(f"Rows shown grey for missing z-scores: {missing_zscore_count}")
        if args.add_curves:
            print("Added quadratic trendline and parallel GABARAP curve")
        print(f"Saving plot: {args.output}")
        plot_data(frame, args.output, visible_curves)
        print(f"Writing filtered TSV: {args.filtered_output}")
        selected_count = write_filtered_rows(
            frame,
            fitted_curves,
            original_columns,
            args.filtered_output,
        )
    except (OSError, ValueError, pd.errors.ParserError, np.linalg.LinAlgError) as error:
        print(f"Plot creation failed: {error}")
        return 1

    print(f"Rows on or above the GABARAP threshold: {selected_count}")
    print(f"Plot saved to: {args.output}")
    print(f"Filtered TSV saved to: {args.filtered_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
