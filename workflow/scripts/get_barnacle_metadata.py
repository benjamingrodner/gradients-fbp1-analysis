"""Extract distinct sample, replicate and batch combinations for Barnacle."""

import argparse
import re
from pathlib import Path

import pandas as pd
import yaml


def main():
    """Read edited metadata and project YAML from CLI paths and write a deduplicated CSV."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "config", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    with args.config.open() as stream:
        cfg = yaml.safe_load(stream)["build_barnacle_tidy"]
    metadata = pd.read_csv(args.input)
    print(f"Read {len(metadata)} rows from {args.input}", flush=True)
    rows = []
    for sid, batch in zip(metadata[cfg["sample_filt_rep_colname"]], metadata["batch_meta_rexpsplit"]):
        # Try the filter-specific pattern first so the filter is excluded from the sample.
        match = re.search(cfg["sample_filt_rep_regex"], sid) or re.search(cfg["sample_rep_regex"], sid)
        if not match:
            raise ValueError(f"Could not match regex to sample id {sid}")
        rows.append((match["sample"], match["rep"], batch))
    columns = [cfg["sample_colname"], cfg["rep_colname"], cfg["batch_colname"]]
    result = pd.DataFrame(rows, columns=columns).drop_duplicates()
    result.to_csv(args.output, index=False)
    print(f"Wrote {len(result)} unique rows to {args.output}")


if __name__ == "__main__":
    main()
