# Methods

Initialized: 2026-12-28.

## Status and scope

This document was initialized with user approval. It records preliminary repository context, not a completed methodological audit. No statistical methods were changed or newly approved by this initialization. Existing code does not by itself establish scientific approval or validation.

Use the statuses **proposed**, **approved**, **implemented**, and **validated** separately when documenting methods. No assumptions or analysis results have been validated in this task.

## Observed workflow context

- `workflow/Snakefile` requires Snakemake >= 9.1.0 and includes rules for sequence searches, clustering, alignment, phylogenetic analysis, experimental quantification, differential expression, prevalence figures, and tidy-table preparation.
- The active `rule all` targets genome, TSA, and combined prevalence figures. Other listed final targets are commented out; this does not establish whether they were run previously.
- `sc_run_workflow.sh` invokes the workflow with `config/config.yaml` and Conda environments.
- `config/config.yaml` specifies data and reference paths, gene and taxon lists, filtering parameters, and analysis settings. Some paths are outside this workspace; their availability was not checked.
- Environment definitions are present under `workflow/envs/`. Installed versions and completeness of dependency pinning have not been audited. Snakemake's minimum version is not an exact environment pin.
- `config/config.yaml` contains tree-building seeds of 42 and 69. Their use in the implementation and other stochastic operations remain to be audited.

These observations come from inspection of the workflow entry point, launcher, configuration, and file inventory. Individual analysis scripts and rules have not undergone a methodological review.

## Method details pending review

Before substantive analysis changes, document and reconcile the following with the relevant code and user-approved research objectives:

- Data provenance, units of observation, inclusion/exclusion criteria, preprocessing, filtering, and normalization.
- Model formulas, parameters, contrasts, estimands, and distributional assumptions.
- Significance thresholds and multiple-testing procedures.
- Replication, dependence/autocorrelation, and missing-data handling.
- Exploratory versus confirmatory status; no confirmatory status is established here.
- Diagnostics, numerical stability, warnings, failed fits, and validation against established implementations and simulated ground truth where applicable.
- Random seeds, exact software/package versions, and reproducible execution instructions.

## Validation and limitations

No workflow, statistical tests, or simulations were run for this documentation-only initialization. Raw data and existing results were not modified. Git status could not be inspected because `.git` does not point to a valid repository; no Git diff or historical provenance check was possible.

See `PLANS.md` for pending work and `DECISIONS.md` for the initialization decision.

## Exploratory transcript abundance figures (2026-12-28)

Approved and implemented in `workflow/scripts/plot_transcript_abundance.py`. For each sample, replicate and taxname suffix (0.2um or 3um), plot latitude in degrees against 100 times the sum of transcripts_per_liter matching the exact KO label divided by the sum across all supplied rows in that group. The denominator includes unannotated rows and is specific to the taxa in the input. Replicates remain separate. No inference or random sampling is performed.

Match SampleID to sample.fraction.rep and read Latitude.dec. For 0.2um only, allow sample.rep when Filter.um confirms 0.2, following get_barnacle_tidy.py. Require unique matches, valid latitude, finite nonnegative measurements, positive totals and explicit gene rows. Missing measurements halt processing pending a handling decision. No imputation or exclusions are approved.

Python 3.14.7 synthetic checks verified 25% and zero shares, with errors for duplicate or missing metadata, zero totals, nonfinite values and absent gene rows. Rendering remains unverified. Matplotlib 3.10.9 is pinned in workflow/envs/python-plots.yaml.

### Centered batch profiles (2026-12-28, supersedes the missing-data rule above)

Approved and implemented in `workflow/scripts/plot_transcript_abundance.py`. Retain the sample join and percentage denominator above. Use only configured metadata batches, subtracting each reference latitude in degrees from Latitude.dec. Within each sample, replicate and full taxname, sum exact KO matches. Treat blank, NA, NaN, null and N/A abundances and absent target or reference KOs within observed groups as zero. This equates missing expression with non-detection and can lower totals and reference medians. It does not create entirely absent samples or replace missing metadata.

For target sum T, total S and median M of configured single-copy KO sums (including zeros), plot 100 T/S for S > 0 and log₂(T) − log₂(M) for positive T and M. No pseudocount. Dots show individual observations. At each exact centered latitude within batch, lines show geometric mean percentages (zero if any defined percentage is zero) and arithmetic mean of defined log₂ ratios. Undefined values have no dot and contribute no weight. Lines break at locations with no defined values. These descriptive summaries may preferentially represent detected samples.

The non-detection CSV per gene and taxname reports each missing input record with target and total, undetected references with target and median, and metric-specific zero targets or denominators. Multiple events may describe one sample. Record numbers start at 2 after the header. Configured axis limits can clip points without changing calculations. See DEC-2026-12-28-003 and PLANS.md for validation.

### Combined size fractions (2026-12-28)

Approved and implemented in combine_fractions in workflow/scripts/plot_transcript_abundance.py. Pair observed 0.2um and 3um groups by base taxname, batch, sample and replicate. Conflicting latitudes raise an error. Assuming the fractions represent additive transcript concentrations, sum their totals and each KO separately before applying the percentage and log₂ formulas above. The reference median is taken across summed KOs. This assumption has not been independently validated.

Keep the individual profiles. Exclude singletons only from combined profiles and record the observed ID and missing fraction once for both metrics. Combined numerator and denominator are unavailable and left blank. Paired audit IDs list small then large separated by a vertical bar. Samples absent from both fractions cannot be identified from the tidy table.

### Exploratory local time series (2026-12-28)

Approved and implemented in workflow/scripts/plot_transcript_abundance.py with --time-series. Parse Datetime.local as %Y-%m-%d %H:%M:%S or %m/%d/%y %H:%M, without timezone conversion or binning. Invalid timestamps and conflicting times within paired fractions halt processing. Retain latitude in audits and use local time instead of centered latitude as the plotting coordinate. No latitude center is required.

Within each batch and fraction profile, plot replicate values against local time. Apply the existing geometric percentage and arithmetic log₂ summaries at each exact timestamp and connect means chronologically. Lines describe observed sampling times without fitting a temporal model. Non-detection and fraction pairing follow DEC-2026-12-28-003 and -004.

### Shared latitude centers (2026-12-28)

Approved and implemented. Subtract 33°, 37° or 36.2° for g1, g2 or g3 respectively, using the prefix before the first hyphen. Styles use the same prefix. Full batch IDs still define separate profiles and fraction pairs. Temporal plots remain independent of latitude centers.

### Barnacle input preparation (2026-12-29)

The user changed the tidy input to fmt_custom_ann, the output of annotate_custom_hmms. Custom KO assignments can change gene-level abundances relative to the original annotation table. This upstream change has not been validated on raw parquet data. The tidy script reads build_barnacle_tidy from the project YAML.

The shell-invoked get_edited_metadata.py and get_barnacle_metadata.py preserve the existing sample parsing, single-digit rexp extraction and sample/replicate/batch deduplication. The merge requires matching ordered CSV headers across all batches, ignoring CRLF versus LF, before emitting a single header and concatenating data rows. This checks column compatibility only, without validating data types or individual row widths.

### Exploratory incubation contrasts and bar plots (2026-12-30)

Implemented in workflow/scripts/{inc_data,run_inc_deseq,plot_inc_abundance}.py.
Use the configured g2-inc NS and PA batches independently. Match filter and replicate to
metadata SampleID, exclude T0, and compare each amendment with its concurrent Ctrl
(T96 in rexp1, T72 in rexp2 and rexp3). Apply the transcript non-detection convention
above and audit missing values and missing samples. Match serial filters by taxon,
batch, experiment, sample and replicate. Only complete pairs enter combined analyses.

get_barnacle_tidy.py optionally saves split KO estimates before normalization via
--counts-output. For the reference run only, use --recover-tpl to divide TPL by the
sample-specific NORM_FACTOR. This assumes the same positive multiplicative factors
were used upstream. Recovery cannot be verified against the absent source Parquet.
For combined tests sum paired estimates before rounding. Round each final library
once per KO to nearest integer (ties to even). Discard blank KO names and all-zero
features from testing. Fit separate PyDESeq2 negative binomial models (~treatment)
per taxon, experiment, batch and fraction, using default size factor and dispersion
estimation and two-sided Wald contrasts (treatment over Ctrl). Record nominal pvalue
and per-contrast adjusted padj with alpha 0.05. Plot nominal P < 0.05 as supplied.
These exploratory annotations have no across-panel multiplicity control. Replicates
are assumed independent within a model. Split and combined tests share samples.
The pooled library model weights fractions by sequencing yield and assumes size
factor normalization is adequate. It does not test absolute abundance per liter.
Singleton control groups give limited information about within-control variability.

For each replicate, divide target TPL by all TPL including unannotated rows.
For paired filters sum numerator and denominator separately first. Plot log2 of the
ratio of treatment mean share to control mean share, with individual shares relative
to that control. Retain zero shares in means, count non-detections, omit undefined
log ratios and flag zero-control panels. Top axis is log2 ratio, bottom is share.
Tested dependencies are in workflow/envs/inc-requirements.txt.

### Snakemake incubation inputs (2026-12-31)

The explicit plot_experiment_abundance_all target runs the same exploratory analysis
using pre-normalization estimates exported with --counts-output from the annotated
Parquet files. It passes merged counts via --counts, merged normalized abundance
via --tidy and the workflow's edited metadata to both stages. It never enables
TPL recovery. The 2026-12-30 reference results remain a separate recovered run.
Both merged tables use the existing Barnacle ordered-header check.
workflow/envs/inc.yaml declares the direct experiment dependencies.

### Shared Barnacle source batches (2026-12-31)

The two G2 station Parquets supply both station and incubation libraries.
build_barnacle_tidy.smk exports paired TPL and count tables for split tensors,
merging each measurement across the configured source batches. inc_data.py
selects incubation endpoints from these shared tables. NS and PA remain
separate analyses. No model specification changed.

### Individual-filter inference only (2026-12-31)

Supersedes the pooled DESeq2 procedure above. Fit endpoint models only for
0.2um and 3um, separately by batch and experiment. Keep complete serial pairs
for descriptive combined plots using summed TPL before computing shares.
Exclude pooled rows from statistical annotation and sample matching, including
when reading historical results. Combined probabilities are blank.

### Incubation completeness checks — 2026-12-31

Before fitting, compare observed cells with the configured batch/experiment
pairs crossed with both individual filters and the experiment's treatments,
for each observed taxon. Stop on differences and report design_mismatches.csv
and log details. This checks presence, not minimum replication. For plots,
report target KOs absent from all endpoint rows per taxon in absent_genes.csv.
Assign zero TPL for those targets without changing totals or adding libraries.
Zero-control ratios remain undefined.
