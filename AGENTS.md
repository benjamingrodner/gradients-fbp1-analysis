# Purpose

This repository contains scientific research and statistical analyses. Prioritize scientific validity, reproducibility, transparency, and traceability over implementation speed.

# Scientific integrity

- Do not silently change statistical methods.
- Do not select methods solely because they produce statistically significant results.
- Distinguish exploratory analyses from confirmatory analyses.
- Report failed analyses and violated assumptions.
- Do not fabricate results, references, validation outcomes, or scientific justifications.
- Preserve raw data.
- Document random seeds and relevant software versions.
- Ensure reported methods agree with actual implementation.

# Scientific coding guidelines

- Never modify original raw data.
- Explain statistical assumptions before implementing a new method.
- Do not change the statistical methodology without explicit approval.
- Verify statistical functions against established implementations where possible.
- Use simulated data with known ground truth to validate new methods.
- Check numerical stability and edge cases.
- Set and record random seeds for stochastic analyses.
- Record software and package versions.
- Distinguish exploratory from confirmatory analyses.
- Document methodological decisions and unresolved uncertainties.
- Never silently suppress warnings or failed model fits.
- Report failed tests and validation limitations.
- Keep analysis scripts reproducible from raw data.
- Give every public function and class a docstring describing its inputs, outputs, and behavior. 
- Give non-obvious implementation choices, especially those that reflect a specific methodological decision, inline comments explaining the reasoning.
- Include a requirements file that pins dependency versions, so that others can reproduce the computational environment.

# Persistent project documentation

Maintain the following files in the repository root:

- `METHODS.md`: Statistical methods, model specifications, assumptions, preprocessing procedures, and validation methods.
- `PLANS.md`: Research objectives, hypotheses, milestones, current progress, and outstanding tasks.
- `DECISIONS.md`: Chronological record of substantive methodological decisions, alternatives considered, and rationale.

These files constitute the persistent research context across sessions.

## Maintaining METHODS.md

Update `METHODS.md` whenever an approved change affects:

- Data preprocessing, filtering, or normalization.
- Statistical models and model formulas.
- Model parameters and hyperparameters.
- Statistical assumptions.
- Hypothesis testing and contrasts.
- Multiple-testing correction.
- Autocorrelation and dependence structures.
- Missing-data handling.
- Model diagnostics and validation.
- Software dependencies relevant to statistical results.

Distinguish between proposed, approved, implemented, and validated methods.

Include mathematical notation, parameter values, implementation references, and relevant literature where appropriate.

Never describe an unimplemented method as implemented or an untested assumption as validated.

## Maintaining PLANS.md

Use `PLANS.md` to track:

- Research questions and hypotheses.
- Analysis objectives.
- Planned analyses.
- Milestones and acceptance criteria.
- Completed and pending tasks.
- Dependencies and blockers.
- Open scientific questions.

Update progress after completing substantive tasks.

Mark tasks as completed only when the relevant implementation and validation have been performed.

Do not independently change research objectives or expand the approved scope.

## Maintaining DECISIONS.md

Record every substantive methodological decision, including:

- Date and unique decision identifier.
- Scientific or technical question.
- Alternatives considered.
- Selected approach.
- Rationale and supporting evidence.
- Assumptions and limitations.
- Expected consequences.
- Approval status.
- Relevant code and documentation references.

Maintain a chronological, append-only decision history.

Do not delete or silently rewrite previous decisions. If a decision is reversed or corrected, append a new entry referencing the original decision.

Distinguish user-approved decisions from agent-generated proposals.


# Approval requirements

Obtain explicit user approval before:

- Changing statistical models or assumptions.
- Changing data inclusion or exclusion criteria.
- Changing significance thresholds or multiple-testing procedures.
- Changing research objectives or hypotheses.
- Installing or updating dependencies.
- Deleting or overwriting existing data or results.
- Modifying files outside the approved workspace.
- Creating Git commits or pushing changes.

Routine documentation updates reflecting authorized work do not require separate approval.

Unapproved methodological changes may be documented as proposals but must not be implemented.

# Change control policy

## At the beginning of each task

- Read `METHODS.md`, `PLANS.md`, and `DECISIONS.md`.
- Identify the relevant research objectives, approved methods, and previous decisions.
- Inspect relevant existing code before proposing changes.
- Identify inconsistencies between documentation and implementation.
- If instructions, documentation, or implementation conflict, report the conflict rather than silently resolving it.

If a documentation file is missing, report its absence and request permission to initialize it.

## Before making changes

- Inspect the repository and current Git status.
- Present a proposed implementation plan.
- Identify all files to be created, modified or deleted.
- Explain expected changes in behavior.
- Obtain explicit approval before implementation.

## During implementation

- Modify only files within the approved scope.
- Make the smallest necessary changes.
- Preserve existing functionality and interfaces.
- Do not perform unrelated refactoring or formatting.
- Do not overwrite pre-existing user changes.
- Stop and request approval if additional changes are necessary.

## Restricted actions

Never perform the following without separate explicit approval:

- Delete or rename existing files.
- Modify raw data.
- Change statistical methodology.
- Install or upgrade dependencies.
- Modify environment or security configuration.
- Modify existing tests to make failing code pass.
- Access external services or transfer data.
- Commit, push, merge or rewrite Git history.
- Execute destructive filesystem or Git commands.

## After implementation

- Review the changes made.
- Run relevant tests and validation checks.
- Update the applicable project documentation.
- Check consistency between documentation and code.
- Review the Git diff.
- Present a summary of the Git diff.
- Summarize:
    - Files modified.
    - Changes in each file.
    - Methods changed.
    - Decisions recorded.
    - Validation performed.
    - Remaining limitations and open questions.
- Report failed tests, warnings and unresolved issues.
- Stop and wait for approval before committing or proceeding to another task.