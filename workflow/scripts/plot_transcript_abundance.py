"""Plot exploratory transcript profiles from split-filter Barnacle tables."""

import argparse
import csv
import math
import statistics
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from urllib.parse import quote

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import yaml


def local_time(value, sample):
    """Parse either metadata timestamp format as local wall time or identify the bad sample."""
    for fmt in ("%Y-%m-%d %H:%M:%S", "%m/%d/%y %H:%M"):
        try:
            return datetime.strptime(value or "", fmt)
        except ValueError:
            continue
    raise ValueError(f"Invalid Datetime.local for {sample}: {value!r}")


def settings(path, temporal=False):
    """Read the selected plot settings and return latitude centers only for spatial plots."""
    with path.open() as stream:
        cfg = yaml.safe_load(stream)["transcript_plots"]
    if temporal:
        series = cfg.get("time_series", {})
        if not series.get("enabled"):
            raise ValueError("Enable transcript_plots.time_series in the configuration")
        cfg = {**cfg, **series, "plot_groups": series.get("plot_groups")}
    cfg["temporal"] = temporal
    groups = cfg.get("plot_groups")
    if not isinstance(groups, dict) or not groups:
        raise ValueError(f"Set plot_groups to a nonempty mapping in {path}")
    for name in groups:
        if (not isinstance(name, str) or not name.strip() or name in (".", "..")
                or "/" in name or "\\" in name):
            raise ValueError(f"Invalid plot group directory name: {name!r}")
    for key, items in [("single_copy_genes", cfg.get("single_copy_genes")), *groups.items()]:
        if (not isinstance(items, list) or not items
                or not all(isinstance(x, str) and x.strip() for x in items)
                or len(set(items)) != len(items)):
            raise ValueError(f"Set {key} to a nonempty list of unique labels in {path}")
    # Load each batch once, even if several plots request it.
    cfg["batches"] = list(dict.fromkeys(b for batches in groups.values() for b in batches))
    centers = None
    if not temporal:
        with Path(cfg["centers"]).open() as stream:
            centers = yaml.safe_load(stream) or {}
    for batch in cfg["batches"]:
        prefix = batch.split("-", 1)[0]
        style = cfg.get("styles", {}).get(prefix)
        if not isinstance(style, dict) or not {"color", "lw", "dotsize"} <= style.keys():
            raise ValueError(f"Set color, lw and dotsize for {prefix} in {path}")
        if temporal:
            continue
        lat = centers.get(prefix)
        if type(lat) not in (float, int) or not -90 <= lat <= 90:
            raise ValueError(f"Set a numeric latitude for {prefix} in {cfg['centers']}")
    return cfg, centers


def read_groups(tidy, metadata, gene, cfg):
    """Join CSV paths by sample ID and accumulate selected groups and missing rows."""
    index = defaultdict(list)
    with metadata.open(newline="") as stream:
        for row in csv.DictReader(stream):
            index[row["SampleID"]].append(row)

    groups = {}
    wanted = set(cfg["single_copy_genes"]) | {gene}
    with tidy.open(newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows)
        columns = [header.index(k) for k in
                   ("taxname", "KO", "sample", "rep", "transcripts_per_liter")]
        for number, row in enumerate(rows, 2):
            tax, ko, sample, rep, raw = (row[i] for i in columns)
            key = tax, sample, rep
            if key not in groups:
                fraction = tax.rsplit("_", 1)[-1]
                sid = f"{sample}.{fraction}.{rep}"
                matches = index.get(sid, [])
                # Some small-filter IDs omit their fraction in the metadata.
                if not matches and fraction == "0.2um":
                    matches = [m for m in index.get(f"{sample}.{rep}", [])
                               if float(m["Filter.um"]) == 0.2]
                if len(matches) != 1:
                    raise ValueError(f"{sid}: expected one metadata match, got {len(matches)}")
                meta = matches[0]
                batch = meta["batch_meta_rexpsplit"]
                if batch not in cfg["batches"]:
                    groups[key] = None
                    continue
                lat = float(meta["Latitude.dec"])
                if not -90 <= lat <= 90:
                    raise ValueError(f"Invalid latitude for {sid}")
                groups[key] = dict(tax=tax, sid=meta["SampleID"], batch=batch,
                                   sample=sample, rep=rep,
                                   lat=lat, total=0.0, genes={}, missing=[])
                if cfg.get("temporal") or batch in cfg.get("time_batches", ()):
                    groups[key]["time"] = local_time(meta["Datetime.local"], meta["SampleID"])
            group = groups[key]
            if group is None:
                continue
            if raw.strip().lower() in {"", "na", "nan", "null", "n/a"}:
                group["missing"].append((number, ko))
                value = 0.0
            else:
                value = float(raw)
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid abundance in record {number}: {raw}")
            # Unannotated rows contribute to the total too.
            group["total"] += value
            if ko in wanted:
                genes = group["genes"]
                genes[ko] = genes.get(ko, 0.0) + value
    selected = [g for g in groups.values() if g]
    absent = set(cfg["batches"]) - {g["batch"] for g in selected}
    if absent:
        raise ValueError(f"No samples for configured batches {sorted(absent)}")
    return selected


def combine_fractions(groups):
    """Yield summed groups for matched filters and audit-only records for singletons."""
    pairs = defaultdict(dict)
    for g in groups:
        tax, _, fraction = g["tax"].rpartition("_")
        if fraction in ("0.2um", "3um"):
            pairs[tax, g["batch"], g["sample"], g["rep"]][fraction] = g

    for (tax, _, _, _), pair in pairs.items():
        combined = f"{tax}_combined"
        if len(pair) == 1:
            g = next(iter(pair.values()))
            missing = "3um" if "0.2um" in pair else "0.2um"
            yield dict(g, tax=combined, unpaired=missing)
            continue
        small, large = pair["0.2um"], pair["3um"]
        ids = f"{small['sid']}|{large['sid']}"
        if small.get("time") != large.get("time"):
            raise ValueError(f"Conflicting local timestamps for paired fractions {ids}")
        if small["lat"] != large["lat"]:
            raise ValueError(f"Conflicting latitudes for paired fractions {ids}")
        # Sum each KO before taking the reference median or computing ratios.
        a, b = small["genes"], large["genes"]
        genes = {ko: a.get(ko, 0.0) + b.get(ko, 0.0) for ko in a.keys() | b.keys()}
        yield dict(small, tax=combined, sid=ids, genes=genes,
                   total=small["total"] + large["total"],
                   missing=small["missing"] + large["missing"])


def calculate(groups, gene, refs, centers, writer):
    """Return batch profiles for one taxname and write non-detections to a CSV writer."""
    coordinate = "Datetime.local" if centers is None else "centered_latitude"
    writer.writerow(["taxname", "SampleID", "batch_meta_rexpsplit", "Latitude.dec",
                     coordinate, "target", "metric", "numerator", "denominator",
                     "reason", "KO", "tidy_record"])
    profiles = defaultdict(list)
    for g in groups:
        genes, total = g["genes"], g["total"]
        num = genes.get(gene, 0.0)
        median = statistics.median(genes.get(k, 0.0) for k in refs)
        position = g["time"] if centers is None else g["lat"] - centers[g["batch"].split("-", 1)[0]]
        prefix = [g["tax"], g["sid"], g["batch"], g["lat"], position, gene]
        if "unpaired" in g:
            # No combined numerator or denominator exists for an incomplete pair.
            writer.writerow(prefix + ["both", "", "", f"missing_fraction_{g['unpaired']}", "", ""])
            continue
        for record, ko in g["missing"]:
            writer.writerow(prefix + ["percent", num, total, "missing_input", ko, record])
        for ko in refs:
            if not genes.get(ko):
                writer.writerow(prefix + ["log2_fc", num, median, "undetected_reference", ko, ""])
        for metric, denominator in [("percent", total), ("log2_fc", median)]:
            if not num or not denominator:
                reason = "zero_target" if not num else ""
                if not denominator:
                    reason = (reason + "|zero_denominator").strip("|")
                writer.writerow(prefix + [metric, num, denominator, reason, gene, ""])
        pct = 100 * (num / total) if total else math.nan
        # Difference of logs avoids underflow in small positive ratios.
        fc = math.log2(num) - math.log2(median) if num and median else math.nan
        profiles[g["batch"]].append((position, pct, fc))
    return profiles


def save_fig(bn, exts=("png", "pdf"), dpi=500):
    """Save the current figure at the given basename, formats and resolution."""
    for ext in exts:
        plt.savefig(f"{bn}.{ext}", dpi=dpi, bbox_inches="tight")


def plot(profiles, column, label, cfg, basename):
    """Save replicate dots and means at exact local timestamps or centered latitudes."""
    fig, ax = plt.subplots(figsize=cfg["figsize"])
    temporal = cfg.get("temporal", False)
    for batch in cfg["batches"]:
        style = cfg["styles"][batch.split("-", 1)[0]]
        by_position = defaultdict(list)
        for point in profiles[batch]:
            values = by_position[point[0]]
            if math.isfinite(point[column]):
                values.append(point[column])
        positions = sorted(by_position)
        means = []
        for position in positions:
            values = by_position[position]
            if not values:
                means.append(math.nan)  # Break lines across undefined locations.
            elif column == 1:
                means.append(0 if 0 in values else statistics.geometric_mean(values))
            else:
                # Mean of logs equals log of the geometric mean of positive ratios.
                means.append(statistics.fmean(values))
        line = (positions, means) if temporal else (means, positions)
        x, y = (0, column) if temporal else (column, 0)
        color = cfg.get("colors", {}).get(batch, style["color"])
        ax.plot(*line, color=color, lw=style["lw"], label=batch)
        ax.scatter([p[x] for p in profiles[batch]], [p[y] for p in profiles[batch]],
                   color=color, s=style["dotsize"], zorder=3)
    if temporal:
        ticks = cfg["ticks"]
        hours = ticks["interval_hours"]
        locator = (mdates.AutoDateLocator(maxticks=7) if hours is None
                   else mdates.HourLocator(interval=hours))
        ax.xaxis.set_major_locator(locator)
        ax.xaxis.set_major_formatter(mdates.DateFormatter(ticks["datetime_format"]))
        ax.tick_params(axis="x", labelrotation=ticks["rotation"])
        limits = cfg["lims"]["percent" if column == 1 else "log2_fc"]
        if limits is not None:
            ax.set_ylim(limits)
        if cfg["lims"]["x"] is not None:
            ax.set_xlim([datetime.fromisoformat(str(t)) for t in cfg["lims"]["x"]])
    else:
        ax.set_yticks(cfg["ticks"]["yticks"])
        ax.set_ylim(cfg["lims"]["y"])
        if cfg["lims"]["x"] is not None:
            ax.set_xlim(cfg["lims"]["x"])
    if cfg.get("axis_labels", True):
        ax.set_xlabel("Local date and time" if temporal else label, fontsize=cfg["ft"])
        ax.set_ylabel(label if temporal else "Centered latitude (°)", fontsize=cfg["ft"])
    ax.tick_params(axis="both", labelsize=cfg["ft"], direction=cfg["ticks"]["direction"])
    ax.xaxis.get_offset_text().set_fontsize(cfg["ft"])
    for side in cfg["spines_invisible"]:
        ax.spines[side].set_visible(False)
    ax.legend(fontsize=cfg["ft"], frameon=False, loc="lower left", bbox_to_anchor=(0, 1))
    save_fig(basename, cfg["exts"], cfg["dpi"])
    plt.close(fig)


def main():
    """Load the requested gene and input tables once and export each plot group."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("tidy", "metadata", "outdir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--axis-labels", action=argparse.BooleanOptionalAction, default=True,
                        help="Show x and y axis labels (default). Tick labels stay visible.")
    parser.add_argument("--time-series", action="store_true",
                        help="Only plot time series. By default, also generate latitude plots.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()
    primary, centers = settings(args.config, args.time_series)
    modes = [(primary, centers)]
    if not args.time_series and primary.get("time_series", {}).get("enabled"):
        modes.append(settings(args.config, temporal=True))

    # Share the input scan while requiring timestamps only for temporal batches.
    inputs = primary.copy()
    inputs["batches"] = {b for cfg, _ in modes for b in cfg["batches"]}
    inputs["time_batches"] = {b for cfg, _ in modes if cfg["temporal"] for b in cfg["batches"]}
    inputs["single_copy_genes"] = {ko for cfg, _ in modes for ko in cfg["single_copy_genes"]}
    taxa = defaultdict(list)
    selected = read_groups(args.tidy, args.metadata, args.gene, inputs)
    for group in selected:
        taxa[group["tax"]].append(group)
    for group in combine_fractions(selected):
        taxa[group["tax"]].append(group)
    for cfg, centers in modes:
        cfg["axis_labels"] = args.axis_labels
        root = args.outdir / "time_series" if cfg["temporal"] else args.outdir
        for name, batches in cfg["plot_groups"].items():
            export_group(root / name, args.gene, taxa, dict(cfg, batches=batches), centers)


def export_group(outdir, gene, taxa, cfg, centers):
    """Write each taxon's figures and audit for the ordered batches in this group."""
    outdir.mkdir(parents=True, exist_ok=True)
    for tax, observations in taxa.items():
        groups = [g for g in observations if g["batch"] in cfg["batches"]]
        if not groups:
            continue
        base = outdir / (quote(gene, safe="") + "_" + quote(tax, safe=""))
        metrics = [("percent", "% of total transcripts"), ("log2_fc", "log₂ fold change")]
        audit = Path(f"{base}_non_detections.csv")
        for name, _ in metrics:
            for ext in cfg["exts"]:
                path = Path(f"{base}_{name}.{ext}")
                if path.exists():
                    raise FileExistsError(path)
        with audit.open("x", newline="") as stream:
            profiles = calculate(groups, gene, cfg["single_copy_genes"], centers,
                                 csv.writer(stream))
        if not profiles:
            print(f"No paired fractions for {tax}. See {audit}")
            continue
        for column, (name, label) in enumerate(metrics, 1):
            title = f"{gene} combined" if tax.endswith("_combined") else gene
            plot(profiles, column, f"{title} ({label})", cfg, f"{base}_{name}")


if __name__ == "__main__":
    main()
