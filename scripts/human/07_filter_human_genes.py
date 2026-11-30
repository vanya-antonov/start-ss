#!/usr/bin/env python3
"""Plot GC content against −MFE and filter genes above a GABARAP threshold."""

from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError as error:
    raise ImportError(
        "matplotlib is required; update the start-ss-scripts environment from scripts-env.yml."
    ) from error


PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENT_DIR = PROJECT_ROOT / "work" / "2026" / "1130.filter_human_genes"
REQUIRED_COLUMNS = ("gene_name", "transcript", "GC", "free_energy")
GABARAP_TRANSCRIPT = "NM_007278.2"


def load_plot_data(input_path: Path) -> tuple[pd.DataFrame, int, tuple[str, ...]]:
    """Load the TSV, retain valid numeric rows, and identify GABARAP."""
    if not input_path.is_file():
        raise FileNotFoundError(f"Input TSV not found: {input_path}")

    frame = pd.read_csv(input_path, sep="\t", dtype=str, keep_default_na=False)
    missing_columns = set(REQUIRED_COLUMNS) - set(frame.columns)
    if missing_columns:
        raise ValueError(f"Input is missing required columns: {sorted(missing_columns)}")
    original_columns = tuple(frame.columns)

    frame["_gc_numeric"] = pd.to_numeric(frame["GC"], errors="coerce")
    frame["_mfe_numeric"] = pd.to_numeric(frame["free_energy"], errors="coerce")
    finite_values = np.isfinite(frame["_gc_numeric"]) & np.isfinite(
        frame["_mfe_numeric"]
    )
    valid = (
        finite_values
        & frame["transcript"].str.strip().ne("")
        & frame["gene_name"].str.strip().ne("")
    )
    invalid_count = int((~valid).sum())
    frame = frame.loc[valid].copy()
    if frame.empty:
        raise ValueError("No rows with valid gene, transcript, GC, and free_energy values")

    frame["_structure_strength"] = -frame["_mfe_numeric"]
    frame["_is_gabarap"] = (
        frame["gene_name"].str.strip().str.casefold().eq("gabarap")
        | frame["transcript"].eq(GABARAP_TRANSCRIPT)
    )
    gabarap_count = int(frame["_is_gabarap"].sum())
    if gabarap_count != 1:
        raise ValueError(f"Expected exactly one valid GABARAP row; found {gabarap_count}")

    return frame, invalid_count, original_columns


def fit_gabarap_threshold(frame: pd.DataFrame) -> tuple[np.ndarray, float, float]:
    """Fit a quadratic and return coefficients and the parallel GABARAP offset."""
    if frame["_gc_numeric"].nunique() < 3:
        raise ValueError("At least three distinct GC values are required for a quadratic fit")

    x_values = frame["_gc_numeric"].to_numpy(dtype=float)
    y_values = frame["_structure_strength"].to_numpy(dtype=float)
    coefficients = np.polyfit(x_values, y_values, deg=2)

    gabarap = frame.loc[frame["_is_gabarap"]].iloc[0]
    gabarap_gc = float(gabarap["_gc_numeric"])
    gabarap_strength = float(gabarap["_structure_strength"])
    offset = gabarap_strength - float(np.polyval(coefficients, gabarap_gc))
    return coefficients, offset, gabarap_gc


def plot_data(
    frame: pd.DataFrame,
    coefficients: np.ndarray,
    offset: float,
    output_path: Path,
) -> None:
    """Plot the data, quadratic fit, and GABARAP-parallel threshold curve."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    other = frame.loc[~frame["_is_gabarap"]]
    gabarap = frame.loc[frame["_is_gabarap"]]
    x_line = np.linspace(
        float(frame["_gc_numeric"].min()),
        float(frame["_gc_numeric"].max()),
        500,
    )
    trendline = np.polyval(coefficients, x_line)

    fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
    ax.scatter(
        other["_gc_numeric"],
        other["_structure_strength"],
        s=24,
        color="#718096",
        alpha=0.58,
        edgecolors="none",
        label="Other MANE Select transcripts",
        rasterized=True,
    )
    ax.scatter(
        gabarap["_gc_numeric"],
        gabarap["_structure_strength"],
        s=75,
        color="#C43C39",
        edgecolors="white",
        linewidths=0.8,
        label="GABARAP",
        zorder=4,
    )
    gabarap_row = gabarap.iloc[0]
    ax.annotate(
        "GABARAP",
        (gabarap_row["_gc_numeric"], gabarap_row["_structure_strength"]),
        xytext=(8, 8),
        textcoords="offset points",
        color="#A52A2A",
        fontsize=10,
        fontweight="bold",
    )
    ax.plot(x_line, trendline, color="#808080", linewidth=2, label="Quadratic trendline")
    ax.plot(
        x_line,
        trendline + offset,
        color="#C43C39",
        linestyle="--",
        linewidth=2,
        label="Trendline through GABARAP",
    )

    ax.set_xlabel("GC content (%)")
    ax.set_ylabel("Predicted RNA structure strength, −MFE (kcal/mol)")
    ax.set_title("GC Content versus Predicted RNA Structure Strength\nHuman MANE Select Transcripts")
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
    coefficients: np.ndarray,
    offset: float,
    original_columns: tuple[str, ...],
    output_path: Path,
) -> int:
    """Write original input columns for rows on or above the threshold curve."""
    fitted_values = np.polyval(coefficients, frame["_gc_numeric"].to_numpy(dtype=float))
    threshold_values = fitted_values + offset
    selected = (frame["_structure_strength"].to_numpy(dtype=float) >= threshold_values) | (
        frame["_is_gabarap"].to_numpy(dtype=bool)
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output = frame.loc[selected, list(original_columns)].copy()
    output = output.replace("", "-")
    output.to_csv(output_path, sep="\t", index=False, lineterminator="\n")
    return len(output)


def parse_args() -> argparse.Namespace:
    """Parse required input and optional output paths."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_tsv", type=Path, help="TSV containing gene, transcript, GC, and MFE")
    parser.add_argument(
        "--plot-output",
        type=Path,
        default=EXPERIMENT_DIR / "01_gc_vs_mfe_gabarap_threshold.png",
        help="Output plot path (default: %(default)s)",
    )
    parser.add_argument(
        "--filtered-output",
        type=Path,
        default=EXPERIMENT_DIR / "01_genes_on_or_above_gabarap_threshold.tsv",
        help="Output TSV path (default: %(default)s)",
    )
    return parser.parse_args()


def main() -> int:
    """Create the comparison plot and filtered TSV."""
    args = parse_args()
    try:
        print(f"Reading input TSV: {args.input_tsv}")
        frame, invalid_count, original_columns = load_plot_data(args.input_tsv)
        print(f"Fitting quadratic trendline to {len(frame)} valid transcripts")
        coefficients, offset, _ = fit_gabarap_threshold(frame)
        print(f"Saving plot: {args.plot_output}")
        plot_data(frame, coefficients, offset, args.plot_output)
        print(f"Writing filtered TSV: {args.filtered_output}")
        selected_count = write_filtered_rows(
            frame,
            coefficients,
            offset,
            original_columns,
            args.filtered_output,
        )
    except (OSError, ValueError, pd.errors.ParserError, np.linalg.LinAlgError) as error:
        print(f"Gene filtering failed: {error}")
        return 1

    print(f"Valid transcripts fitted: {len(frame)}")
    print(f"Rows skipped for missing or non-numeric values: {invalid_count}")
    print(f"Genes on or above the GABARAP threshold: {selected_count}")
    gabarap = frame.loc[frame["_is_gabarap"]].iloc[0]
    print(
        f"GABARAP ({gabarap['transcript']}): GC={gabarap['_gc_numeric']:.1f}%, "
        f"-MFE={gabarap['_structure_strength']:.2f} kcal/mol"
    )
    print(f"Plot saved to: {args.plot_output}")
    print(f"Filtered TSV saved to: {args.filtered_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
