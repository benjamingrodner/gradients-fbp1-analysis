"""Fit independent endpoint contrasts for individual Barnacle filter fractions."""

import argparse
import traceback
import numpy as np
import pandas as pd
import pydeseq2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from inc_data import FILTERS, KEY, endpoints, matrices, settings


def validate_design(info, cfg, output):
    """Report every missing or unexpected endpoint cell before fitting any model."""
    expected = set()
    for batch, labels in cfg["plot_groups"].items():
        for label in labels:
            exp = label.rsplit("-", 1)[-1]
            expected.update(
                (tax, batch, exp, fraction, treatment)
                for tax in info.taxname.unique()
                for fraction in FILTERS
                for treatment in cfg["dict_rexp_order"][exp]
            )
    columns = KEY + ["treatment"]
    observed = set(info[columns].itertuples(index=False, name=None))
    differences = sorted(expected ^ observed)
    if differences:
        report = pd.DataFrame(differences, columns=columns)
        report["status"] = ["missing" if cell in expected else "unexpected"
                            for cell in differences]
        report.to_csv(output / "design_mismatches.csv", index=False)
        # Snakemake may clean up failed outputs, so retain the details in its log.
        raise ValueError("Endpoint design mismatch before fitting:\n" + report.to_string(index=False))


def fit(x, group, options, threads):
    """Yield treatment versus Ctrl Wald results for a single library group."""
    counts = x.loc[group.index].copy()
    counts = counts.loc[:, counts.sum() > 0]
    if (counts.sum(axis=1) == 0).any():
        raise ValueError("Empty library")
    counts.index = group.SampleID
    design = group.set_index("SampleID")[["treatment"]]
    ctrl = options["control"]
    sizes = design.treatment.value_counts()
    if ctrl not in sizes or len(sizes) < 2 or len(counts) <= len(sizes):
        raise ValueError(f"Insufficient design: {sizes.to_dict()}")
    dds = DeseqDataSet(counts=counts, metadata=design, design="~treatment", n_cpus=threads)
    dds.deseq2()
    for test in sizes.index.drop(ctrl):
        stat = DeseqStats(dds, contrast=["treatment", test, ctrl],
                          alpha=options["alpha"], n_cpus=threads)
        stat.summary()
        yield stat.results_df.rename_axis("KO").reset_index().assign(
            treatment=test, control=ctrl, n_treatment=sizes[test], n_control=sizes[ctrl])


def main():
    """Read the split count export and write model diagnostics, membership and KO tests."""
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--counts", help="Barnacle split-filter count CSV")
    source.add_argument("--recover-tpl", help="Exploratory recovery from normalized CSV")
    parser.add_argument("--threads", type=int)
    args, cfg = settings(parser)
    options = cfg["deseq"]
    meta = endpoints(args.metadata, cfg)
    recovered = bool(args.recover_tpl)
    info, x = matrices(args.counts or args.recover_tpl,
                       "transcripts_per_liter" if recovered else "counts",
                       meta, args.output, recover=recovered, combine=False)
    validate_design(info, cfg, args.output)
    method = "recovered_TPL" if recovered else "barnacle_export"
    x = x.drop(columns=[""], errors="ignore")
    # Estimated counts are rounded once per KO and final library (ties to even).
    x = x.round().astype("int64")
    diagnostics = []
    failed = False
    for key, group in info.groupby(KEY):
        fields = dict(zip(KEY, key), source=method, analysis="exploratory")
        print("Fitting", key, flush=True)
        sizes = group.treatment.value_counts().to_dict()
        row = dict(**fields, sizes=str(sizes), singleton=min(sizes.values()) == 1,
                   pydeseq2=pydeseq2.__version__, status="ok")
        try:
            for result in fit(x, group, options, args.threads or options["threads"]):
                out = args.output / "deseq_results.csv"
                result.assign(**fields).to_csv(out, index=False, mode="a", header=not out.exists())
        except Exception as exc:
            traceback.print_exc()
            row["status"] = str(exc)
            failed = True
        diagnostics.append(row)
        pd.DataFrame(diagnostics).to_csv(args.output / "diagnostics.csv", index=False)
    if failed:
        raise SystemExit("Incomplete analysis, see diagnostics.csv")


if __name__ == "__main__":
    main()
