#!/usr/bin/env python3
"""
visualize_stats.py
------------------
Reads the CSV produced by calculate_read_stats.py and generates:
  1. GC Content distribution  (histogram + KDE)
  2. Read Length distribution  (histogram + KDE)
  3. Mean Quality Score distribution (histogram + KDE)

Also prints summary statistics (mean, median, std, min, max) for
all three metrics to stdout and saves them to a text file.
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")          # non-interactive backend for pipeline use
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.stats import gaussian_kde


# ── Colour palette ────────────────────────────────────────────
PALETTE = {
    "gc":      "#4C9BE8",    # cool blue
    "length":  "#57C785",    # fresh green
    "quality": "#E8834C",    # warm orange
    "kde":     "#1A1A2E",    # near-black for KDE overlay
    "bg":      "#F7F9FC",
    "grid":    "#DDE3EE",
}

FIGSIZE  = (10, 5)
DPI      = 150
BINS     = 60


# ── Plotting helpers ──────────────────────────────────────────

def _add_kde(ax, data, color):
    """Overlay a smoothed KDE curve on an existing axes."""
    data = data.dropna()
    if len(data) < 2:
        return
    kde  = gaussian_kde(data, bw_method="scott")
    xmin, xmax = data.min(), data.max()
    xs   = np.linspace(xmin, xmax, 300)
    # Scale KDE to histogram counts
    ys   = kde(xs) * len(data) * (xmax - xmin) / BINS
    ax.plot(xs, ys, color=color, linewidth=2.5, label="KDE")


def _style_ax(ax, title, xlabel):
    """Apply consistent style to an axes object."""
    ax.set_facecolor(PALETTE["bg"])
    ax.set_title(title, fontsize=13, fontweight="bold", pad=10)
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel("Number of Reads", fontsize=11)
    ax.grid(axis="y", color=PALETTE["grid"], linewidth=0.8, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=9)


def plot_gc_content(df: pd.DataFrame, outdir: str, sample: str):
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor(PALETTE["bg"])

    ax.hist(df["gc_content_pct"], bins=BINS, color=PALETTE["gc"],
            alpha=0.75, edgecolor="white", linewidth=0.4,
            label="GC Content", zorder=2)
    _add_kde(ax, df["gc_content_pct"], PALETTE["kde"])

    # Mark mean & median
    mean_val   = df["gc_content_pct"].mean()
    median_val = df["gc_content_pct"].median()
    ax.axvline(mean_val,   color="#D62828", linestyle="--",
               linewidth=1.8, label=f"Mean: {mean_val:.1f}%")
    ax.axvline(median_val, color="#7B2D8B", linestyle=":",
               linewidth=1.8, label=f"Median: {median_val:.1f}%")

    _style_ax(ax, f"GC Content Distribution – {sample}", "GC Content (%)")
    plt.tight_layout()
    out = os.path.join(outdir, f"{sample}_gc_content.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[PLOT] Saved: {out}")
    return out


def plot_read_lengths(df: pd.DataFrame, outdir: str, sample: str):
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor(PALETTE["bg"])

    # Log-spaced bins suit long-read length distributions well
    lengths = df["read_length"].dropna()
    log_bins = np.logspace(np.log10(max(lengths.min(), 1)),
                           np.log10(lengths.max()), BINS)
    ax.hist(lengths, bins=log_bins, color=PALETTE["length"],
            alpha=0.75, edgecolor="white", linewidth=0.4,
            label="Read Length", zorder=2)
    ax.set_xscale("log")

    mean_val   = lengths.mean()
    median_val = lengths.median()
    ax.axvline(mean_val,   color="#D62828", linestyle="--",
               linewidth=1.8, label=f"Mean: {mean_val:,.0f} bp")
    ax.axvline(median_val, color="#7B2D8B", linestyle=":",
               linewidth=1.8, label=f"Median: {median_val:,.0f} bp")

    _style_ax(ax, f"Read Length Distribution – {sample}", "Read Length (bp, log scale)")
    plt.tight_layout()
    out = os.path.join(outdir, f"{sample}_read_lengths.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[PLOT] Saved: {out}")
    return out


def plot_quality_scores(df: pd.DataFrame, outdir: str, sample: str):
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor(PALETTE["bg"])

    ax.hist(df["mean_quality_score"], bins=BINS, color=PALETTE["quality"],
            alpha=0.75, edgecolor="white", linewidth=0.4,
            label="Mean Quality", zorder=2)
    _add_kde(ax, df["mean_quality_score"], PALETTE["kde"])

    # Q7 and Q10 thresholds are common for long reads
    ax.axvline(7,  color="#888888", linestyle=":", linewidth=1.5, label="Q7 threshold")
    ax.axvline(10, color="#555555", linestyle=":", linewidth=1.5, label="Q10 threshold")

    mean_val   = df["mean_quality_score"].mean()
    median_val = df["mean_quality_score"].median()
    ax.axvline(mean_val,   color="#D62828", linestyle="--",
               linewidth=1.8, label=f"Mean: {mean_val:.2f}")
    ax.axvline(median_val, color="#7B2D8B", linestyle=":",
               linewidth=1.8, label=f"Median: {median_val:.2f}")

    _style_ax(ax, f"Mean Quality Score Distribution – {sample}", "Mean Phred Quality Score")
    plt.tight_layout()
    out = os.path.join(outdir, f"{sample}_quality_scores.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[PLOT] Saved: {out}")
    return out


# ── Summary statistics ────────────────────────────────────────

def compute_summary(df: pd.DataFrame, sample: str, outdir: str) -> str:
    cols = {
        "gc_content_pct":     "GC Content (%)",
        "read_length":        "Read Length (bp)",
        "mean_quality_score": "Mean Quality Score",
    }
    lines = [
        "=" * 55,
        f"  SUMMARY STATISTICS  –  Sample: {sample}",
        f"  Total reads: {len(df):,}",
        "=" * 55,
    ]
    for col, label in cols.items():
        s = df[col].describe()
        lines += [
            f"\n  {label}",
            f"    Mean   : {s['mean']:.4f}",
            f"    Median : {df[col].median():.4f}",
            f"    Std Dev: {s['std']:.4f}",
            f"    Min    : {s['min']:.4f}",
            f"    Max    : {s['max']:.4f}",
            f"    Q25    : {s['25%']:.4f}",
            f"    Q75    : {s['75%']:.4f}",
        ]
    lines.append("\n" + "=" * 55)
    text = "\n".join(lines)
    print(text)

    out = os.path.join(outdir, f"summary_stats_{sample}.txt")
    with open(out, "w") as fh:
        fh.write(text + "\n")
    print(f"[INFO] Summary saved: {out}")
    return out


# ── Main ──────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Generate QC visualisations from read-stats CSV."
    )
    parser.add_argument("--input",  required=True, help="Input CSV from calculate_read_stats.py")
    parser.add_argument("--outdir", required=True, help="Output directory for plots")
    parser.add_argument("--sample", default="sample", help="Sample identifier")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    df = pd.read_csv(args.input)
    required = {"gc_content_pct", "read_length", "mean_quality_score"}
    missing  = required - set(df.columns)
    if missing:
        sys.exit(f"ERROR: Missing columns in CSV: {missing}")

    print(f"[INFO] Loaded {len(df):,} reads from {args.input}")

    plot_gc_content(df,     args.outdir, args.sample)
    plot_read_lengths(df,   args.outdir, args.sample)
    plot_quality_scores(df, args.outdir, args.sample)
    compute_summary(df, args.sample, args.outdir)

    print("[INFO] Visualisation complete.")


if __name__ == "__main__":
    main()
