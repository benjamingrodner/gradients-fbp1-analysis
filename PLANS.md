# Research plans and progress

Initialized: 2026-12-28.

## Research objectives and hypotheses

User-confirmed research questions, hypotheses, estimands, and success criteria are pending documentation. The repository contains transcript-abundance and related analysis workflows; its active default targets are prevalence figures. This observation does not define or expand the approved research objectives.

Exploratory versus confirmatory classification remains pending review with the user.

## Authorized milestone: initialize persistent documentation

Scope: create only `METHODS.md`, `PLANS.md`, and `DECISIONS.md`; preserve existing code, configuration, data, and results.

Acceptance criteria:

- [x] Create the three root-level documents with explicit status and uncertainty labels.
- [x] Record the user's approval and the limited scope of repository inspection.
- [x] Verify the created documents and cross-document consistency (readback and basic file checks passed; scope, status, and limitations reviewed against inspected sources).

No methodological implementation or scientific validation is included in this milestone.

## Pending work requiring future scoping and approval

- Confirm research objectives, hypotheses, and analysis classifications with the user.
- Audit relevant scripts and rules, then document implemented methods and any discrepancies with approved methods.
- Establish analysis-specific validation criteria, including assumptions, simulations, numerical edge cases, and diagnostics where applicable.
- Audit dependencies and random seeds; propose a requirements file with pinned versions without installing or updating dependencies.
- Establish data provenance and reproducible execution requirements without modifying raw data.
- Diagnose the invalid Git repository pointer before relying on Git status, diffs, or history. No repair is authorized by documentation initialization.

These items are outstanding questions and possible future tasks, not authorization to change methods, objectives, dependencies, or configuration.

## Blockers and limitations

- Git status failed because `.git` does not point to a valid repository. Existing changes and historical decisions cannot be verified through Git.
- Existing external data/reference paths and execution environments have not been checked.
- No scientific analyses or validation tests were run during initialization.

## Transcript abundance plotting scaffold — 2026-12-28

- [x] Implement the four required arguments, CSV loading, tidy header checks and output directory creation in `workflow/scripts/plot_transcript_abundance.py`. Temporary CSV checks passed under Python 3.14.7 for valid input, leading-zero sample IDs, missing arguments, files and columns. The standard library loader preserves values as text.
- [ ] Verify PNG and PDF export with Matplotlib. Neither Matplotlib nor pandas was available in the active environment. No packages were installed.
- Metadata joining, gene filtering, aggregation and plot design remain unspecified. The scaffold produces no figures.

## Transcript abundance plots — 2026-12-28

- [x] Implement per-replicate gene percentages and verify synthetic calculations. All 524 fbp1 groups matched latitude in data/metadata_edited.csv, including 40 with filter-free IDs.
- [ ] Resolve missing abundance handling. The Bacillariophyta split-filter CLI run stopped on 105 incomplete groups (24 entirely blank, 81 partially blank).
- [ ] Verify separate PNG/PDF exports. Matplotlib is absent in the active environment.

Git status and diff work in this worktree, consistent with the Git access follow-up in DECISIONS.md.

## Centered transcript plots — 2026-12-28

The documented script was absent at the start of this task. The new implementation supersedes the earlier scaffold and pending missing-value and export tasks.

- [x] Verified known 25% and log₂ ratio 1, centered latitude, zero target, zero denominator, blank abundance, filter-free metadata matching and non-detection records with synthetic examples.
- [x] Ran the example Bacillariophyta and metadata CSVs for fbp1 with temporary test-only K23029 and 34° settings for the three configured batches. Verified four 500 DPI PNGs, four PDF headers and inspected both CSVs. These inputs carry no scientific endorsement. Used Python 3.13.18, Matplotlib 3.10.9 and PyYAML 6.0.5 in a temporary Conda environment with the plotting dependencies. No randomness.
- [ ] Supply single-copy KO labels and latitude centers, confirm batch choices and axis limits, and run with scientific settings.

From the repository root after configuration, use a fresh output directory.

```bash
python workflow/scripts/plot_transcript_abundance.py \
  --tidy data/bacillariophyta_splitfilt-input_barnacle_tidy.csv \
  --metadata data/metadata_edited.csv --gene fbp1 \
  --outdir results/transcript_plots
```

Full environment validation remains blocked. Both offline and online Conda solves for workflow/envs/python-plots.yaml reported ete4=4.3.0 unavailable on linux-aarch64. The existing pin was preserved. Conda warned that it could not register the temporary environment in the home directory. Direct execution by prefix succeeded.

## Combined size fractions — 2026-12-28

- [x] Tested synthetic pairs with unequal totals, 20% combined abundance, log₂ ratio 1, missing KO, unmatched batches and replicates, and conflicting latitudes.
- [x] Ran fbp1 on the example CSVs with the configured ten references and three latitude centers using the temporary plotting environment above. Verified six PNGs, six PDF headers and inspected the combined audit among three CSVs. The tidy input yielded 78 pairs (G1 21, G2 29, G3 28) and ten logged singletons. Metadata alone suggested 82 pairs and six singletons. Four additional 0.2um IDs were absent in the tidy input (G2 S18.C1.C and G3 04-13.B, 04-14.A, 04-15.B).
- [ ] Assess concentration additivity and the implications of incomplete pairs before biological interpretation.

## Named transcript plot groups — 2026-12-28

- [x] Replaced transcript_plots.batches with transcript_plots.plot_groups in config/config.yaml. Each group maps an output subdirectory name to an ordered list of full batch names. The command above now exports all_cruises, g1_g2 and g3_only in one run.
- [x] Tested fbp1 with the example CSVs in the temporary plotting environment. Verified one input load, legend order on all 18 figures, six PNGs, six PDFs and three audit CSVs per group. Subgroup audit rows matched the corresponding filtered all_cruises records. Calculations are unchanged.

## G3 diel time series — 2026-12-28

- [x] Added --time-series for g3_diel only. Append this flag to the example command above using a fresh output directory. Outputs go under time_series/g3_diel. Existing latitude mode remains the default. The current all_am_ns latitude group lacks styles and centers for its three batches.
- [x] Synthetic checks covered both input formats, malformed times, timestamp agreement for pairs, sorted means, undefined gaps and unchanged sample-level latitude calculations. Full latitude export was not rerun.
- [x] Ran fbp1 in the temporary plotting environment. Verified two 500 DPI PNGs, PDF headers and both audit CSVs. The tidy table contributed 40 observations at 16 timestamps spanning April 16–18, 2019, compared with 44 metadata rows. All were 0.2 µm. Four undetected reference events and 40 missing 3 µm partners were logged. No combined or 3 µm figure was possible.

## Prefix lookup — 2026-12-28

- [x] Verified styles, centers and full legend labels for all latitude groups with synthetic observations. The example fbp1 temporal run passed. A temporary configuration omitting all_am_ns produced 18 latitude figures across the other three groups. Checked full audit IDs and centered latitudes.
- [ ] Full latitude export stops because the example tidy table lacks matched samples for g1-st-am-ns and g3-uw-am-ns. Style and center coverage is now complete. The configured groups remain unchanged.

## Combined plot invocation — 2026-12-28

- [x] The default command now exports the main latitude groups and enabled time_series groups together. Use --time-series for temporal output alone or set time_series.enabled to false for latitude output alone. Use a fresh output directory to avoid collisions with existing results.
- [x] Tested fbp1 with the example inputs in the temporary plotting environment. Each invocation called the input loader once. The default run produced 51 files matching the union of the 45 latitude and six temporal outputs. PNG and CSV contents matched byte for byte across modes. PDF filenames were checked. G3 diel still lacks paired fractions, as expected. The currently commented all_am_ns group was outside this run.

## Axis label controls — 2026-12-28

- [x] Added --axis-labels (default) and --no-axis-labels to workflow/scripts/plot_transcript_abundance.py. Synthetic CLI checks inspected rendered latitude and time-series axes for both metrics in all three invocation modes. Tick marks, tick text and legends remained visible.

## Snakemake transcript plot integration — 2026-12-28

- [x] Added workflow/rules/plot_transcript_abundance.smk and included it from workflow/Snakefile. Target results/barnacle/transcript_plots/{tensor}/{gene} explicitly. Each directory belongs to one job. The rule tracks the merged tidy table, edited metadata, script, project config and latitude centers. Default targets are unchanged.
- [x] Checked Bash syntax and executed the shell template with manually substituted example CSV paths and fbp1 in the temporary plotting environment. Verified 20 PNGs, 20 PDFs, 11 CSVs and the expected G3 diel missing-pair log message.
- [ ] Snakemake was unavailable for a dry run. DAG resolution, upstream generation, benchmarking and the full Conda environment remain unverified. The existing get_edited_metadata rule references sample_filt_rep_colname and batch_colname at the config root, while config/config.yaml nests them under build_barnacle_tidy.

- [x] Centralized transcript plotting paths in workflow/rules/common.smk. Verified the six rule references against their original path expressions and expanded the templates for bacillariophyta_splitfilt and fbp1. Snakemake remains unavailable for a dry run.

## Barnacle preparation checks — 2026-12-29

- [x] Verified the nested configuration fix. Moved both metadata transformations to shell-invoked scripts and checked success and failure logging. Recomputed three derived fields from SampleID and batch_meta in data/metadata_edited.csv with zero mismatches over 634 rows. Verified 353 distinct sample/replicate/batch records independently. This checks reproducibility on the edited example only.
- [x] Tested the AWK shell template with matching, reordered, additional, empty and CRLF headers. DuckDB accepted 100000MB. Used Python 3.13.18, pandas 2.2.3, PyYAML 6.0.5 and DuckDB 1.2.2 with locally cached packages.
- [ ] Snakemake and the configured raw metadata were unavailable. Check the full workflow, custom annotation inputs and Conda environment including PyYAML before production use.

## Transcript plot targets — 2026-12-29

- [x] Added build_barnacle_tidy.genes and plot_transcript_abundance_all. The default rule all now requests the same directories alongside prevalence figures, superseding the explicit-only targeting above. A static Cartesian product check with Python 3.14.7 and PyYAML 6.0.3 found 25 distinct paths across five tensors and five genes.
- [ ] Dry-run both targets with Snakemake when available. The static check used a local expansion substitute and did not validate DAG resolution.

## Incubation bar plots and exploratory PyDESeq2 — 2026-12-30

Implemented split-filter --counts-output in get_barnacle_tidy.py, shared inc_data.py,
run_inc_deseq.py, plot_inc_abundance.py and transcript_plots.inc.
The original Parquet is unavailable. A two-filter Parquet fixture confirmed unscaled
1.5 and 3 became 3 and 30 TPL while retaining the original count export.
A seed-141 simulation with 200 KOs, negative binomial (15, 0.25) counts and tenfold
amplification of fbp1 in treatments gave positive fbp1 estimates in all 54 contrasts.
PyDESeq2 used a mean dispersion trend in 14 simulated fits.

Reference run in /workspace/inc-exploratory used recovered estimates for 133 filter
observations and 62 pairs. Nine unpaired observations, one missing metadata-listed
library (PA rexp1 LFe 3um A), and single Ctrl replicates for NS rexp3 3um and combined.
All 18 fits completed. Thirteen used the mean dispersion fallback. Of 270 planned
gene contrasts, six had all-zero rounded features (NS rexp3 0.2um fbp1 and isip1).
Fifteen panels lacked a positive control mean. Check recovered counts against future
Barnacle exports. The installed Git does not understand relativeWorktrees.

Proposed Snakemake changes, pending implementation:
1. Extend workflow/rules/build_barnacle_tidy.smk for split-filter tensors with
   a named count output alongside TPL and pass --counts-output. Keep existing
   unsplit outputs. Merge count CSVs with the ordered-header check already used for TPL.
2. Add workflow/rules/plot_inc_trancript_abundance.smk and include it from workflow/Snakefile.
   Run run_inc_deseq.py --counts on merged counts and edited metadata,
   using the configured threads and a fresh per-tensor output directory. Track
   the model configuration separately from style settings for rerun decisions.
3. Feed the statistics directory via --stats and merged TPL via --tidy to
   plot_inc_abundance.py. Declare separate directory outputs for stats
   and figures, use the tested dependencies, and opt into the plot target explicitly.
   Track both scripts and inc_data.py. Dry-run split and unsplit targets,
   and verify that changing only style re-renders plots without refitting models.

## Snakemake incubation integration — 2026-12-31

Implemented the approved explicit target in workflow/rules/plot_inc_trancript_abundance.smk.
From the worktree root on a host with the configured project inputs, run

```bash
snakemake --snakefile workflow/Snakefile --cores 8 --use-conda \
    plot_inc_abundance_all --configfile config/config.yaml
```

Add --dry-run to preview the DAG. Select split-filter tensors with
transcript_plots.inc.tensors (default bacillariophyta_splitfilt).
The default rule all requests both standard and incubation plots.
Source Parquets follow build_barnacle_tidy.batches_to_run. The g2-st-am-ns and
g2-st-am-pa files contain station and incubation samples. Use plot_groups only
for metadata selection.
Use the normal Snakemake provenance triggers to detect setting changes.

- Merged tables in results/barnacle/tidy_tables/merge/
- Model results in results/deseq_inc/{tensor}/
- Figures and overview.pdf in results/transcript_plots/{tensor}/inc/
- Logs in logs/get_barnacle_tidy/, logs/run_experiment_deseq/ and logs/plot_experiment_abundance/

Validation used Snakemake 9.27.2, the installed deseq Python environment, the
edited reference metadata and two simulated 200-KO Parquet inputs (seed 141,
one selected plot gene). The merged count table matched the simulated source.
All 18 fits completed, including 14 mean dispersion fallbacks. All 54 fbp1
contrasts were positive. Tested no-op, style and alpha changes and dry-ran the
legacy plot target and an unsplit tensor merge. Production NFS sources are absent
here. A clean Conda environment build and production rerun remain unverified.

### Shared Barnacle generation and merging — 2026-12-31

Consolidated split-filter export and merging in build_barnacle_tidy.smk.
A mixed two-Parquet simulation retained 400 station records in the shared count
table and matched all 26,800 incubation counts. Only incubation samples reached
the model. Verified 54 positive simulated fbp1 contrasts and dry-ran both plot
targets together and an unsplit merge. Snakemake benchmarking raised psutil
NoSuchProcess in the sandbox, so only the test copy omitted benchmarking.
Production dry-run requires unavailable NFS inputs.

### Individual-filter tests only — 2026-12-31

Updated inc_data.py, run_inc_deseq.py and plot_inc_abundance.py. The seed-141
fixture produced 12 individual-filter fits and 36 contrasts across 200 KOs.
Nine fits used the mean dispersion fallback. Historical 18-fit runs include
superseded combined tests.

### Default incubation targets and validation — 2026-12-31

Added plot_inc_abundance_all inputs to rule all. A fixture dry run scheduled
both plotting workflows. With simulated counts, 12 complete fits succeeded
(nine mean dispersion fallbacks). Removing one whole model and one additional
treatment stopped execution before fitting and reported all five missing cells.
The plotting fixture distinguished absent and measured-zero genes. All 72
absent-gene treatment summaries had zero detections and undefined log ratios.
