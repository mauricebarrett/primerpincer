#!/usr/bin/env python3
"""Render main + supplementary benchmark figures from summary.tsv via plotnine.

Outputs:
  - fig1_f1_accuracy.png       (Main Fig 1: 2x2 F1 at +-2 bp, PrimerPincer vs Cutadapt only)
  - fig2_plate_throughput.png  (Main Fig 2: 2x2 96-sample plate throughput in k reads/s, all 4 workflows)
  - fig_s1_boundary_error.png  (Supp Fig S1: 2x2 log10 mean boundary error, PrimerPincer vs Cutadapt only)
  - fig_s2_tolerance_sweep.png (Supp Fig S2: 3x4 F1 across Exact 0 bp, +-2 bp, +-5 bp tolerances)
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DEFAULT_ROOT  # noqa: E402

AMPLICON_LABELS = {
    "16s": "16S rRNA (~1.5 kb)",
    "operon": "16S-ITS-23S Operon (~4.3 kb)",
}
PROFILE_LABELS = {
    "ont_sup": "ONT R10.4.1 SUP (~Q20)",
    "hifi": "PacBio HiFi (~Q27)",
}
DATASET_LABELS = {
    ("16s", "ont_sup"): "16S (~1.5 kb)\nONT R10.4.1 SUP",
    ("16s", "hifi"): "16S (~1.5 kb)\nPacBio HiFi",
    ("operon", "ont_sup"): "Operon (~4.3 kb)\nONT R10.4.1 SUP",
    ("operon", "hifi"): "Operon (~4.3 kb)\nPacBio HiFi",
}
TRIM_SPECS = {
    "primerpincer": ("PrimerPincer", "#0072B2"),
    "cutadapt": ("Cutadapt", "#D55E00"),
}
RUNTIME_SPECS = {
    "primerpincer": ("PrimerPincer (trim only)", "#0072B2", "solid"),
    "primerpincer_qc": ("PrimerPincer (full QC)", "#009E73", "dashed"),
    "cutadapt": ("Cutadapt (trim only)", "#D55E00", "solid"),
    "cutadapt_chopper": ("Cutadapt + Chopper (full QC)", "#CC79A7", "dashed"),
}
TOLERANCE_SPECS = [
    ("f1_tol0", "Exact (0 bp)"),
    ("f1_tol2", "±2 bp (default)"),
    ("f1_tol5", "±5 bp"),
]


def init_headless_mpl() -> None:
    os.environ["MPLBACKEND"] = "Agg"
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-primerpincer")


def plot_theme(w: float, h: float):
    from plotnine import element_blank, element_line, element_rect, element_text, theme, theme_minimal

    return theme_minimal(base_size=10) + theme(
        legend_position="bottom",
        legend_key_width=24,
        axis_line=element_line(color="#333333", size=0.5),
        axis_ticks=element_line(color="#333333", size=0.4),
        panel_border=element_rect(color="#cccccc", fill="none", size=0.5),
        panel_grid_minor=element_blank(),
        strip_text=element_text(weight="bold", size=10),
        figure_size=(w, h),
    )


def render_figures(summary_tsv: Path, out_dir: Path) -> list[Path]:
    init_headless_mpl()
    import pandas as pd
    from plotnine import (
        aes,
        expand_limits,
        facet_grid,
        geom_line,
        geom_point,
        geom_vline,
        ggplot,
        labs,
        scale_color_manual,
        scale_linetype_manual,
        scale_x_continuous,
        scale_y_log10,
    )

    df = pd.read_csv(summary_tsv, sep="\t")
    if df.empty:
        return []

    amp_cats = [AMPLICON_LABELS[k] for k in AMPLICON_LABELS if k in set(df["amplicon"])]
    prof_cats = [PROFILE_LABELS[k] for k in PROFILE_LABELS if k in set(df["profile"])]
    df["amplicon_lbl"] = pd.Categorical(df["amplicon"].map(AMPLICON_LABELS), categories=amp_cats, ordered=True)
    df["profile_lbl"] = pd.Categorical(df["profile"].map(PROFILE_LABELS), categories=prof_cats, ordered=True)
    e_breaks = sorted(df["error_rate"].unique())

    fig_w = 4.2 * max(1, len(prof_cats)) + 1.4
    fig_h = 2.8 * max(1, len(amp_cats)) + 1.4
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []

    def save_plot(plot, filename: str) -> None:
        path = out_dir / filename
        plot.save(str(path), dpi=300, verbose=False)
        print(f"Wrote {path}", flush=True)
        written.append(path)

    # Pure trimmer subset (PrimerPincer vs Cutadapt, excluding QC filter modes)
    trim_df = df[df["tool"].isin(TRIM_SPECS)].copy()
    present_trim = [k for k in TRIM_SPECS if k in set(trim_df["tool"])]
    if not trim_df.empty and present_trim:
        trim_cats = [TRIM_SPECS[k][0] for k in present_trim]
        trim_colors = {TRIM_SPECS[k][0]: TRIM_SPECS[k][1] for k in present_trim}
        trim_df["trimmer_lbl"] = pd.Categorical(
            trim_df["tool"].map(lambda k: TRIM_SPECS[k][0]), categories=trim_cats, ordered=True
        )

        # Main Fig 1: 2x2 F1 accuracy (2 solid lines)
        if "f1" in trim_df.columns and trim_df["f1"].notna().any():
            f1_df = trim_df[trim_df["f1"].notna()].copy()
            f1_df["f1_pct"] = 100.0 * f1_df["f1"]
            save_plot(
                ggplot(f1_df, aes("error_rate", "f1_pct", color="trimmer_lbl", group="trimmer_lbl"))
                + geom_vline(xintercept=0.15, linetype="dotted", color="#666666", size=0.6)
                + geom_line(size=1.1)
                + geom_point(size=2.3)
                + facet_grid("amplicon_lbl ~ profile_lbl")
                + scale_color_manual(values=trim_colors, name="Tool")
                + scale_x_continuous(breaks=e_breaks)
                + labs(x="Maximum primer error rate (-e)", y="F1 score (%)",
                       title="Primer-trimming accuracy across error tolerances (dotted = default e=0.15)")
                + plot_theme(fig_w, fig_h),
                "fig1_f1_accuracy.png",
            )

        # Supp Fig S1: 2x2 log10 mean boundary error (2 solid lines)
        if {"mean_abs_offset_5p", "mean_abs_offset_3p"}.issubset(trim_df.columns) and trim_df["mean_abs_offset_3p"].notna().any():
            b_df = trim_df[trim_df["mean_abs_offset_3p"].notna()].copy()
            b_df["mean_boundary_err_bp"] = (0.5 * (b_df["mean_abs_offset_5p"] + b_df["mean_abs_offset_3p"])).clip(lower=1e-3)
            save_plot(
                ggplot(b_df, aes("error_rate", "mean_boundary_err_bp", color="trimmer_lbl", group="trimmer_lbl"))
                + geom_vline(xintercept=0.15, linetype="dotted", color="#666666", size=0.6)
                + geom_line(size=1.1)
                + geom_point(size=2.3)
                + facet_grid("amplicon_lbl ~ profile_lbl")
                + scale_color_manual(values=trim_colors, name="Tool")
                + scale_x_continuous(breaks=e_breaks)
                + scale_y_log10()
                + labs(x="Maximum primer error rate (-e)", y="Mean boundary error (bp, log scale)",
                       title="Primer/insert boundary error across error tolerances")
                + plot_theme(fig_w, fig_h),
                "fig_s1_boundary_error.png",
            )

        # Supp Fig S2: 3x4 boundary-tolerance sensitivity sweep (Exact 0 bp, +-2 bp, +-5 bp)
        tol_cols = [col for col, _ in TOLERANCE_SPECS]
        if set(tol_cols).issubset(trim_df.columns) and trim_df["f1_tol2"].notna().any():
            t_src = trim_df[trim_df["f1_tol2"].notna()].copy()
            ds_order = [lbl for key, lbl in DATASET_LABELS.items()
                        if any((t_src["amplicon"] == key[0]) & (t_src["profile"] == key[1]))]
            t_src["dataset_lbl"] = [DATASET_LABELS[(a, p)] for a, p in zip(t_src["amplicon"], t_src["profile"])]
            melted = t_src.melt(
                id_vars=["dataset_lbl", "trimmer_lbl", "error_rate"],
                value_vars=tol_cols,
                var_name="tol_col",
                value_name="f1_val",
            )
            melted["tol_lbl"] = pd.Categorical(
                melted["tol_col"].map(dict(TOLERANCE_SPECS)),
                categories=[lbl for _, lbl in TOLERANCE_SPECS],
                ordered=True,
            )
            melted["dataset_lbl"] = pd.Categorical(melted["dataset_lbl"], categories=ds_order, ordered=True)
            melted["f1_pct"] = 100.0 * melted["f1_val"]

            save_plot(
                ggplot(melted, aes("error_rate", "f1_pct", color="trimmer_lbl", group="trimmer_lbl"))
                + geom_vline(xintercept=0.15, linetype="dotted", color="#666666", size=0.6)
                + geom_line(size=1.0)
                + geom_point(size=2.0)
                + facet_grid("tol_lbl ~ dataset_lbl")
                + scale_color_manual(values=trim_colors, name="Tool")
                + scale_x_continuous(breaks=e_breaks)
                + labs(x="Maximum primer error rate (-e)", y="F1 score (%)",
                       title="Sensitivity to boundary-offset tolerance (0, ±2, and ±5 bp)")
                + plot_theme(3.1 * max(1, len(ds_order)) + 1.4, 7.6),
                "fig_s2_tolerance_sweep.png",
            )

    # Main Fig 2: 2x2 96-sample plate throughput (thousand reads/s) across all 4 workflows
    present_rt = [k for k in RUNTIME_SPECS if k in set(df["tool"])]
    if present_rt and "reads_per_s" in df.columns:
        rt_df = df[df["tool"].isin(RUNTIME_SPECS)].copy()
        rt_cats = [RUNTIME_SPECS[k][0] for k in present_rt]
        rt_colors = {RUNTIME_SPECS[k][0]: RUNTIME_SPECS[k][1] for k in present_rt}
        rt_lines = {RUNTIME_SPECS[k][0]: RUNTIME_SPECS[k][2] for k in present_rt}
        rt_df["workflow_lbl"] = pd.Categorical(
            rt_df["tool"].map(lambda k: RUNTIME_SPECS[k][0]), categories=rt_cats, ordered=True
        )
        rt_df["k_reads_per_s"] = rt_df["reads_per_s"] / 1e3
        save_plot(
            ggplot(rt_df, aes("error_rate", "k_reads_per_s", color="workflow_lbl", linetype="workflow_lbl", group="workflow_lbl"))
            + geom_vline(xintercept=0.15, linetype="dotted", color="#666666", size=0.6)
            + geom_line(size=1.0)
            + geom_point(size=2.2)
            + facet_grid("amplicon_lbl ~ profile_lbl", scales="free_y")
            + expand_limits(y=0)
            + scale_color_manual(values=rt_colors, name="Workflow")
            + scale_linetype_manual(values=rt_lines, name="Workflow")
            + scale_x_continuous(breaks=e_breaks)
            + labs(x="Maximum primer error rate (-e)", y="Throughput (thousand reads / s)",
                   title="96-sample plate throughput across error tolerances")
            + plot_theme(fig_w, fig_h),
            "fig2_plate_throughput.png",
        )

    return written


def main() -> None:
    default_dir = DEFAULT_ROOT / "results"
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", type=Path, default=default_dir / "summary.tsv", help="summary.tsv path")
    p.add_argument("-o", "--out-dir", type=Path, default=None, help="output figure dir (default: summary.tsv parent)")
    args = p.parse_args()
    render_figures(args.input, args.out_dir or args.input.parent)


if __name__ == "__main__":
    main()
