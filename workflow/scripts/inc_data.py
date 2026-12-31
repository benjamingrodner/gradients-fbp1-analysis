"""Shared endpoint selection and serial filter pairing for Barnacle experiments."""

from pathlib import Path
import numpy as np
import pandas as pd
import yaml

KEY = ["taxname", "batch", "rexp", "fraction"]
PAIR = ["taxname", "batch", "rexp", "sample", "rep"]
FILTERS = ["0.2um", "3um"]


def settings(parser):
    """Parse shared CLI options, load experiment settings and create a fresh output directory."""
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    plots = yaml.safe_load(args.config.read_text())["transcript_plots"]
    cfg = plots["inc"]
    cfg["genes"] = plots["genes"]
    args.metadata = args.metadata or cfg["metadata"]
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        parser.error("Choose an empty output directory to avoid mixing runs")
    return args, cfg


def endpoints(path, cfg):
    """Map sample IDs to unique endpoint records and validate the configured treatments."""
    m = pd.read_csv(path, dtype=str, keep_default_na=False)
    batches = {b: group for group, bs in cfg["plot_groups"].items() for b in bs}
    m = m[m.batch_meta_rexpsplit.isin(batches)
          & ~m["Incubation.time"].isin(cfg["deseq"]["exclude_timepoints"])].copy()
    m["batch"] = m.batch_meta_rexpsplit.map(batches)
    m["rexp"] = m.batch_meta_rexpsplit.str.rsplit("-", n=1).str[-1]
    m["treatment"] = m.Treatment.str.split(".").str[-1]
    m["fraction"] = m["Filter.um"].astype(float).map({0.2: FILTERS[0], 3: FILTERS[1]})
    m["rep"] = m.SampleID.str.rsplit(".", n=1).str[-1]
    m["sample"] = m.SampleID.str.replace(r"(?:\.(?:0\.2|3)um)?\.[^.]+$", "", regex=True)
    if m.fraction.isna().any() or m.duplicated(["sample", "rep", "fraction"]).any():
        raise ValueError("Invalid filter or ambiguous metadata sample")
    for b in batches:
        part = m[m.batch_meta_rexpsplit == b]
        order = cfg["dict_rexp_order"][b.rsplit("-", 1)[1]]
        if part["Incubation.time"].nunique() != 1 or set(part.treatment) != set(order):
            raise ValueError(f"Check endpoints and configured treatment order for {b}")
    return m


def matrices(path, column, meta, output, recover=False, combine=False, target_genes=()):
    """Return aligned sample information and KO values optionally including paired TPL sums."""
    keys = ["sample", "rep", "fraction"]
    parts = []
    samples = set(meta["sample"])
    for chunk in pd.read_csv(path, chunksize=200000, dtype=str, keep_default_na=False):
        chunk = chunk[chunk["sample"].isin(samples)].copy()
        if chunk.empty:
            continue
        chunk[["taxname", "fraction"]] = chunk.taxname.str.rsplit("_", n=1, expand=True)
        parts.append(chunk)
    if not parts:
        raise ValueError("No endpoint samples matched")
    data = pd.concat(parts, ignore_index=True)
    info = data[["taxname", *keys]].drop_duplicates().merge(
        meta, on=keys, how="outer", validate="many_to_one", indicator=True)
    if (info._merge != "both").any():
        info[info._merge != "both"].to_csv(output / "unmatched.csv", index=False)
        if (info._merge == "left_only").any():
            raise ValueError("Unmatched input samples, see unmatched.csv")
        print("Metadata samples missing from input, see unmatched.csv")
        info = info[info._merge == "both"].reset_index(drop=True)
    info.index.name = "row"
    data = data.merge(info.reset_index()[["row", "taxname", *keys]],
                      on=["taxname", *keys], validate="many_to_one")
    missing = data[column].str.lower().isin(["", "na", "nan", "null", "n/a"])
    if missing.any():
        data.loc[missing, ["taxname", *keys, "KO"]].to_csv(output / "missing_values.csv", index=False)
        # Match the Barnacle non-detection convention for sparse KO tables.
        data.loc[missing, column] = "0"
    values = pd.to_numeric(data[column], errors="coerce")
    if (~np.isfinite(values) | (values < 0)).any():
        raise ValueError(f"Missing or invalid {column} at endpoint")
    data[column] = values
    # The blank annotation contributes to total TPL, but is never tested as a gene.
    x = data.pivot_table(index="row", columns="KO", values=column,
                         aggfunc="sum", fill_value=0).reindex(info.index)
    if target_genes:
        # Inspect original rows before zero filling obscures absent versus observed-zero KOs.
        absent = []
        for tax, rows in data.groupby("taxname"):
            for gene in sorted(set(target_genes) - set(rows["KO"])):
                print(f"{tax}: absent gene {gene}, treating as non-detected (0 TPL)")
                absent.append((tax, gene))
        pd.DataFrame(absent, columns=["taxname", "KO"]).to_csv(
            output / "absent_genes.csv", index=False)
        for gene in target_genes:
            if gene not in x:
                x[gene] = 0.0
    if recover:
        # Undo scaling separately for each filter before rounding.
        factors = pd.to_numeric(info["NORM_FACTOR"])
        if not (np.isfinite(factors) & (factors > 0)).all():
            raise ValueError("Missing or invalid normalization factor")
        x = x.div(factors, axis=0)
        info[["SampleID", "NORM_FACTOR"]].to_csv(output / "recovery.csv", index=False)
    pairs = info.reset_index().pivot(index=PAIR, columns="fraction", values="row")
    pairs = pairs.reindex(columns=FILTERS)
    pairs[pairs.isna().any(axis=1)].to_csv(output / "missing_fractions.csv")
    if combine:
        pairs = pairs.dropna().astype(int)
        small, large = (pairs[f].to_numpy() for f in FILTERS)
        both = info.loc[small].copy()
        other = info.loc[large]
        for field in ["treatment", "Incubation.time", "Latitude.dec"]:
            if not np.array_equal(both[field].values, other[field].values):
                raise ValueError(f"Conflicting paired {field}")
        both["fraction"] = "combined"
        both["SampleID"] += "|" + other.SampleID.values
        summed = x.loc[small] + x.loc[large].to_numpy()
        info = pd.concat([info, both], ignore_index=True)
        x = pd.concat([x, summed], ignore_index=True)
    info[KEY + ["SampleID", "treatment", "Incubation.time"]].to_csv(
        output / "samples.csv", index=False)
    return info, x
