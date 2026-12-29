"""Derive sample names, treatment times and experiment-specific batch IDs."""

import argparse
import re
from pathlib import Path

import pandas as pd
import yaml


def main():
    """Read metadata and project YAML from CLI paths and write the augmented CSV."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "config", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    with args.config.open() as stream:
        cfg = yaml.safe_load(stream)["build_barnacle_tidy"]
    metadata = pd.read_csv(args.input)
    print(f"Read {len(metadata)} rows from {args.input}", flush=True)
    ids = metadata[cfg["sample_filt_rep_colname"]]
    # Some sample IDs omit the filter suffix but still include a replicate.
    samples = [re.sub(r"(?:\.0\.2um|\.3um)?\.\w+$", "", sid) for sid in ids]
    metadata["sample_nofilt_norep"] = samples
    treatments = []
    for sample in samples:
        match = re.search(r"(?<=rexp\d\.).+\..+$", sample)
        treatments.append(match.group(0) if match else None)
    metadata["treatment_inctime"] = treatments

    batches = []
    for batch, sid in zip(metadata[cfg["batch_colname"]], ids):
        match = re.search(r"rexp\d", sid)
        batches.append(f"{batch}-{match.group(0)}" if match else batch)
    metadata["batch_meta_rexpsplit"] = batches
    metadata.to_csv(args.output, index=False)
    print(f"Wrote {len(metadata)} rows to {args.output}")


if __name__ == "__main__":
    main()
