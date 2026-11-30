# Filter human genes

## Introduction

Fit a quadratic trendline to human MANE Select transcript GC content and
predicted −MFE. Highlight GABARAP and select transcripts on or above a parallel
curve passing through it.

## Data

Copy the input from the repository root:

```sh
mkdir -p work/2026/1130.filter_human_genes
cp results/human/05_mane_start_codon_structure.tsv work/2026/1130.filter_human_genes/00_mane_start_codon_structure.tsv
```

## Commands

Activate the project scripts environment from the repository root:

```sh
mamba activate start-ss-scripts
```

### Step 1. Compute Gamma-based normal scores

Fit a zero-location Gamma distribution to positive −MFE values within each GC
group. The output preserves every input row and column, then appends the fitted
shape and scale and the Gamma-based normal score. Groups with fewer than 10
positive values or failed fits receive `NaN` for all three appended columns.
Invalid GC rows receive `NaN` throughout; rows with invalid or negative −MFE
retain `NaN` scores. Zero −MFE is evaluated at the fitted CDF at zero. CDF
probabilities are clipped to `[1e-12, 1 − 1e-12]` before the inverse normal
transformation.

```sh
python work/2026/1130.filter_human_genes/01_compute_zscore.py work/2026/1130.filter_human_genes/00_mane_start_codon_structure.tsv
```

The output is `01_mane_start_codon_structure.tsv` beside the input. SciPy is
included in `scripts-env.yml` for Gamma fitting, CDF evaluation, and the inverse
normal CDF.

### Step 2. Plot Gamma-based normal scores

Plot GC content against −MFE, coloring points blue for negative scores, grey
near zero or when the score is missing, and red for positive scores. The color
scale is clipped symmetrically at ±3. Add the quadratic trendline and the
parallel curve through GABARAP with `--add_curves`.

```sh
python work/2026/1130.filter_human_genes/02_plot_gamma_zscore.py work/2026/1130.filter_human_genes/01_mane_start_codon_structure.tsv --add_curves
```

The plot and filtered TSV are written beside the script as
`02_gc_vs_mfe_gamma_zscore.png` and
`02_genes_on_or_above_gabarap_threshold.tsv`. The TSV uses the same on-or-above
GABARAP threshold as script 07 and is sorted by `gamma_zscore` descending;
missing z-scores are retained at the end. Use `--output` or
`--filtered-output` to choose different paths. The TSV filter is applied even
when `--add_curves` is omitted; that option controls only whether the curves are
drawn on the plot.

## Results

GC content versus −MFE, with points colored by Gamma-based normal score.

![GC content versus −MFE colored by Gamma-based normal score](02_gc_vs_mfe_gamma_zscore.png)
