"""Plot endpoint KO shares relative to Ctrl, optionally annotating matching DESeq2 runs."""

import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from inc_data import FILTERS, KEY, endpoints, matrices, settings


def statistics(path, output, options):
    """Check sample membership and return a keyed lookup of Wald probabilities."""
    if path is None:
        return {}
    # Older runs also contain pooled tests. Only individual filters are eligible.
    def split_rows(file):
        frame = pd.read_csv(file)
        return frame[frame.fraction.isin(FILTERS)]

    def membership(folder):
        frame = split_rows(folder / "samples.csv")
        return frame.sort_values(list(frame)).reset_index(drop=True)
    if not membership(path).equals(membership(output)):
        raise ValueError("DESeq2 and abundance sample sets differ")
    if not split_rows(path / "diagnostics.csv").status.eq("ok").all():
        raise ValueError("Check failed DESeq2 fits before plotting")
    tests = split_rows(path / "deseq_results.csv")
    if not tests.control.eq(options["control"]).all():
        raise ValueError("Control mismatch")
    lookup = tests.set_index(KEY + ["KO", "treatment"])
    if not lookup.index.is_unique:
        raise ValueError("Duplicate DESeq2 result keys")
    return lookup[options["significance_column"]].to_dict()


def render(base, groups, ref, style, options):
    """Draw one horizontal panel with aligned log2 and original gene share scales."""
    fig, ax = plt.subplots(figsize=style["figsize"])
    ax.axvline(0, color="k", lw=0.6, zorder=1)
    ft = style["ft"]
    for y, (label, vals, fold, p) in enumerate(groups):
        if np.isfinite(fold):
            ax.barh(y, fold, style["barwidth"], color=style["cruise_color"]["G2"])
        offsets = (np.arange(len(vals)) - (len(vals)-1)/2) * style["jit"]
        seen = vals > 0
        ax.scatter(np.log2(vals[seen]/ref), y+offsets[seen], s=style["dotsize"],
                   color=style["dotcolor"], alpha=style["dotalpha"], edgecolors="none", zorder=3)
        if (~seen).any():
            ax.text(-0.04, y, f"n.d.({sum(~seen)})", transform=ax.get_yaxis_transform(),
                    ha="right", va="center", fontsize=ft-1)
        if p < options["alpha"]:
            prefix = "p" if options["significance_column"] == "pvalue" else "padj"
            text = "<0.00005" if p < 0.00005 else f"={p:.4f}"
            ax.text(1.04, y, prefix+text, transform=ax.get_yaxis_transform(),
                    va="center", fontsize=ft-1)
    labels = [g[0] if style["show_treatment_labels"] else "" for g in groups]
    ax.set_yticks(range(len(groups)), labels)
    ax.set_ylim(len(groups)-0.5, -0.5)
    ax.tick_params(axis="y", length=0, labelsize=ft, pad=28 if any(
        (g[1] == 0).any() for g in groups) else 3)
    ax.xaxis.tick_top()
    ax.xaxis.set_major_locator(MaxNLocator(4))
    if style["ticks"]["xticks"]:
        ax.set_xticks(style["ticks"]["xticks"])
    if style["lims"]["x"]:
        ax.set_xlim(style["lims"]["x"])
    bottom = ax.twiny()
    low, high = ax.get_xlim()
    ticks = [v for v in ax.get_xticks() if low <= v <= high]
    bottom.set_xticks(ticks, [f"{ref*2**v:.2g}" for v in ticks],
                      rotation=45, ha="right", rotation_mode="anchor")
    bottom.set_xlim(low, high)
    bottom.xaxis.tick_bottom()
    # twiny resets the primary x-axis position. Restore it after creating the twin.
    ax.tick_params(axis="x", top=True, labeltop=True, bottom=False, labelbottom=False)
    bottom.tick_params(axis="x", top=False, labeltop=False, bottom=True, labelbottom=True)
    for axis in (ax, bottom):
        axis.tick_params(axis="x", labelsize=ft, direction=style["ticks"]["direction"])
        for side in style["spines_invisible"]:
            axis.spines[side].set_visible(False)
    base.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{base}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)


def overview(path, panels, cfg, annotated):
    """Write labeled pages by gene and batch, retaining undefined controls as gaps."""
    style, options = cfg["dict_plot"], cfg["deseq"]
    with PdfPages(path) as pdf:
        for (tax, gene, batch), items in panels.items():
            experiments = list(cfg["dict_rexp_order"])
            fig, axes = plt.subplots(3, len(experiments), figsize=(12, 9), squeeze=False)
            fig.subplots_adjust(left=.10, right=.95, top=.82, bottom=.17, wspace=.72, hspace=.56)
            fig.text(.05, .94, f"{tax}    /    {gene}    /    {batch.upper()}",
                     fontsize=18, weight="bold", color="#15374a")
            fig.text(.05, .898, "Endpoint gene share relative to Ctrl    •    log₂ ratio of means"
                     "    •    Dots show replicates", fontsize=11)
            for j, exp in enumerate(experiments):
                for i, fraction in enumerate(["0.2um", "3um", "combined"]):
                    ax = axes[i, j]
                    groups, ref = items.get((exp, fraction), ([], np.nan))
                    ax.set_title(f"{exp}   /   {fraction.replace('um', ' µm')}", loc="left",
                                 fontsize=11, color="#15374a", weight="bold")
                    if not ref > 0:
                        ax.text(.5, .5, "No positive control mean", ha="center",
                                transform=ax.transAxes, color="#646b70")
                        ax.set_axis_off()
                        continue
                    ax.axvline(0, color="#465664", lw=.8)
                    for y, (label, vals, fold, p) in enumerate(groups):
                        if np.isfinite(fold):
                            ax.barh(y, fold, .62, color=style["cruise_color"]["G2"])
                        seen = vals > 0
                        offset = (np.arange(len(vals)) - (len(vals)-1)/2)*.11
                        ax.scatter(np.log2(vals[seen]/ref), y+offset[seen], s=15,
                                   color="#152b39", alpha=.72, zorder=3)
                        if p < options["alpha"]:
                            ax.text(1.03, y, f"{p:.2g}", transform=ax.get_yaxis_transform(),
                                    va="center", fontsize=9, color="#983e20")
                    labels = [f"{t}  {sum(v > 0)}/{len(v)}" for t,v,_,_ in groups]
                    ax.set_yticks(range(len(labels)), labels)
                    ax.set_ylim(len(labels)-.5, -.5)
                    ax.xaxis.set_major_locator(MaxNLocator(5))
                    ax.tick_params(labelsize=9, length=0, pad=4)
                    ax.spines[:].set_visible(False)
                    ax.set_axisbelow(True)
                    ax.grid(axis="x", color="#e4ebef", lw=.7)
            note = (f"DESeq2 {options['significance_column']} < {options['alpha']} shown at right."
                    if annotated else "No statistical results supplied.")
            fig.text(.05, .09, f"Detected / observed replicates appear beside each treatment.   {note}", fontsize=10)
            fig.text(.05, .055, "Exploratory analysis. Combined bars use summed transcripts per liter. "
                     "Combined panels are descriptive only.", fontsize=10, color="#465664")
            pdf.savefig(fig)
            plt.close(fig)


def main():
    """Compute replicate shares and control-relative bars from normalized Barnacle TPL."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tidy")
    parser.add_argument("--stats", type=Path, help="Directory from run_inc_deseq.py")
    args, cfg = settings(parser)
    out = args.output
    options = cfg["deseq"]
    info, x = matrices(args.tidy or cfg["tidy"], "transcripts_per_liter",
                       endpoints(args.metadata, cfg), out, combine=True, target_genes=cfg["genes"])
    tests = statistics(args.stats, out, options)
    total = x.sum(axis=1)
    if (total <= 0).any():
        raise ValueError("Cannot calculate shares for empty samples")
    reps, bars, panels = [], [], {}
    for gene in cfg["genes"]:
        share = x[gene] / total
        frame = info[KEY + ["SampleID", "treatment"]].assign(
            KO=gene, tpl=x[gene], total_tpl=total, share=share)
        reps.append(frame)
        for key, group in frame.groupby(KEY):
            tax, batch, exp, fraction = key
            ref = group.loc[group.treatment == options["control"], "share"].mean()
            groups = []
            for treatment in cfg["dict_rexp_order"][exp]:
                vals = group.loc[group.treatment == treatment, "share"].to_numpy()
                mean = vals.mean() if len(vals) else np.nan
                fold = np.log2(mean/ref) if ref > 0 and mean > 0 else np.nan
                p = tests.get((*key, gene, treatment), np.nan)
                groups.append((treatment, vals, fold, p))
                bars.append(dict(**dict(zip(KEY, key)), KO=gene, treatment=treatment,
                                 n=len(vals), nd=sum(vals == 0), mean_share=mean,
                                 control_share=ref, log2_ratio=fold, probability=p,
                                 test=options["significance_column"] if args.stats and fraction in FILTERS else "none",
                                 status="ok" if ref > 0 else "undefined_control"))
            panels.setdefault((tax, gene, batch), {})[exp, fraction] = groups, ref
            if ref > 0:
                base = out / "figures" / f"{gene}_bar" / batch / fraction
                render(base / f"horizontal_{exp}_{tax}_{batch}_{fraction}_{gene}_bar",
                       groups, ref, cfg["dict_plot"], options)
            else:
                print("Undefined control, skipped", key, gene)
    overview(out / "overview.pdf", panels, cfg, bool(args.stats))
    pd.concat(reps).to_csv(out / "replicate_abundance.csv", index=False)
    pd.DataFrame(bars).to_csv(out / "fold_changes.csv", index=False)


if __name__ == "__main__":
    main()
