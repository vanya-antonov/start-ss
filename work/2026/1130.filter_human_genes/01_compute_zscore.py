#!/usr/bin/env python3
"""Compute Gamma-based normal scores for −MFE within each GC group.

For every distinct valid GC value, fit a shape-scale Gamma distribution by
maximum likelihood to positive −MFE values with the location fixed at zero.
Each row's −MFE is transformed through that Gamma CDF and the standard normal
inverse CDF. This is a Gamma-based normal-score transformation, not conventional
standardization by the mean and standard deviation.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gamma, norm


LOG = logging.getLogger("compute_zscore")
MIN_POSITIVE_OBSERVATIONS = 10
CDF_CLIP_EPSILON = 1e-12
REQUIRED_COLUMNS = ("GC", "free_energy")
OUTPUT_COLUMNS = ("gamma_shape", "gamma_scale", "gamma_zscore")


def load_input(input_path: Path) -> tuple[pd.DataFrame, tuple[str, ...]]:
    """Load a TSV as text while preserving its original values and column order."""
    if not input_path.is_file():
        raise FileNotFoundError(f"Input TSV not found: {input_path}")

    frame = pd.read_csv(input_path, sep="\t", dtype=str, keep_default_na=False)
    missing_columns = set(REQUIRED_COLUMNS) - set(frame.columns)
    if missing_columns:
        raise ValueError(f"Input is missing required columns: {sorted(missing_columns)}")
    original_columns = tuple(frame.columns)
    if set(original_columns) & set(OUTPUT_COLUMNS):
        raise ValueError(
            "Input already contains output column(s): "
            + ", ".join(sorted(set(original_columns) & set(OUTPUT_COLUMNS)))
        )

    LOG.info("Input rows: %s", f"{len(frame):,}")
    return frame, original_columns


def compute_gamma_scores(frame: pd.DataFrame) -> tuple[pd.DataFrame, int, int]:
    """Fit Gamma distributions by GC and append parameters and normal scores.

    Rows with invalid GC values have no group fit. Rows with invalid or negative
    −MFE values retain NaN scores; zero −MFE values are evaluated at the fitted
    distribution's CDF at zero. Groups with fewer than the configured minimum
    positive observations, or a failed/non-finite fit, receive NaN parameters
    and scores for all their rows.
    """
    result = frame.copy()
    gc_values = pd.to_numeric(result["GC"], errors="coerce").to_numpy(dtype=float)
    free_energy = pd.to_numeric(result["free_energy"], errors="coerce").to_numpy(dtype=float)
    minus_mfe = -free_energy

    valid_gc = np.isfinite(gc_values)
    valid_free_energy = np.isfinite(free_energy)
    valid_for_cdf = valid_free_energy & np.isfinite(minus_mfe) & (minus_mfe >= 0)
    result["gamma_shape"] = "NaN"
    result["gamma_scale"] = "NaN"
    result["gamma_zscore"] = "NaN"

    gc_group_count = int(np.unique(gc_values[valid_gc]).size)
    LOG.info("Distinct valid GC groups: %s", f"{gc_group_count:,}")
    LOG.info(
        "Rows with invalid GC: %s; invalid free_energy: %s; negative −MFE: %s",
        f"{int((~valid_gc).sum()):,}",
        f"{int((~valid_free_energy).sum()):,}",
        f"{int((valid_free_energy & (minus_mfe < 0)).sum()):,}",
    )

    successful_fits = 0
    failed_or_skipped_fits = 0
    for gc_value in np.unique(gc_values[valid_gc]):
        group_mask = valid_gc & (gc_values == gc_value)
        positive_mask = group_mask & valid_free_energy & (minus_mfe > 0)
        positive_values = minus_mfe[positive_mask]
        group_label = f"GC={gc_value:g}"

        if len(positive_values) < MIN_POSITIVE_OBSERVATIONS:
            LOG.warning(
                "%s has %d positive −MFE observations; need at least %d. "
                "Leaving its Gamma results as NaN.",
                group_label,
                len(positive_values),
                MIN_POSITIVE_OBSERVATIONS,
            )
            failed_or_skipped_fits += 1
            continue

        try:
            shape, _, scale = gamma.fit(positive_values, floc=0)
        except (ValueError, RuntimeError, FloatingPointError, np.linalg.LinAlgError) as error:
            LOG.warning("Gamma fit failed for %s: %s", group_label, error)
            failed_or_skipped_fits += 1
            continue

        if not np.isfinite(shape) or not np.isfinite(scale) or shape <= 0 or scale <= 0:
            LOG.warning(
                "Gamma fit for %s returned invalid parameters (shape=%r, scale=%r).",
                group_label,
                shape,
                scale,
            )
            failed_or_skipped_fits += 1
            continue

        result.loc[group_mask, "gamma_shape"] = f"{shape:.12g}"
        result.loc[group_mask, "gamma_scale"] = f"{scale:.12g}"
        score_mask = group_mask & valid_for_cdf
        if score_mask.any():
            probabilities = gamma.cdf(
                minus_mfe[score_mask],
                a=shape,
                loc=0,
                scale=scale,
            )
            probabilities = np.clip(
                probabilities,
                CDF_CLIP_EPSILON,
                1.0 - CDF_CLIP_EPSILON,
            )
            zscores = norm.ppf(probabilities)
            result.loc[score_mask, "gamma_zscore"] = [
                f"{zscore:.12g}" for zscore in zscores
            ]
        successful_fits += 1

    LOG.info("Successful Gamma fits: %s", f"{successful_fits:,}")
    LOG.info("Failed or skipped Gamma fits: %s", f"{failed_or_skipped_fits:,}")
    return result, successful_fits, failed_or_skipped_fits


def output_path_for(input_path: Path) -> Path:
    """Return the stage-01 output path beside a stage-00 input."""
    input_name = input_path.name
    if input_name.startswith("00_"):
        input_name = input_name[3:]
    return input_path.with_name(f"01_{input_name}")


def write_output(
    frame: pd.DataFrame,
    original_columns: tuple[str, ...],
    output_path: Path,
) -> None:
    """Write original columns followed by the three Gamma result columns."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = [*original_columns, *OUTPUT_COLUMNS]
    frame.to_csv(
        output_path,
        sep="\t",
        index=False,
        columns=columns,
        lineterminator="\n",
    )


def parse_args() -> argparse.Namespace:
    """Parse the required input TSV path."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input_tsv",
        type=Path,
        help="Stage-00 input TSV, for example 00_mane_start_codon_structure.tsv",
    )
    return parser.parse_args()


def main() -> int:
    """Run grouped Gamma fitting and write the stage-01 TSV."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    args = parse_args()
    output_path = output_path_for(args.input_tsv)
    try:
        frame, original_columns = load_input(args.input_tsv)
        result, _, _ = compute_gamma_scores(frame)
        write_output(result, original_columns, output_path)
    except (OSError, ValueError, pd.errors.ParserError) as error:
        LOG.error("Z-score calculation failed: %s", error)
        return 1

    LOG.info("Output file: %s", output_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
