# serial-audit 1.5.0

How much does a paired expression contrast change when the included patients or the expression scale changes? This package separates those contributions and reports which signed mean differences are supported by every patient list consistent with the available screening records. Its bounds apply to the supplied measurements and rules. Unmeasured samples and refitted statistical models require separate analyses.

## Install and check

Install serial-audit 1.5.0 directly with Python 3.10 or later. No earlier serial-audit package, Git tag or archived release is required. The [GitHub release](https://github.com/ssee33831-ctrl/serial-audit/releases/tag/v1.5.0) provides the wheel and Python source distribution. The release also provides the full source tree, including the companion scripts, solver and synthetic examples.

To install from the full source, extract it and run the following commands from its root in a fresh environment.

```sh
python -m pip install .
serial-audit --version
python -I -B -m unittest -v serial_audit.test_package serial_audit.test_labels serial_audit.test_visits serial_audit.test_reviewed
python -I -B -m serial_audit.example_measured
```

See the [quick start](QUICKSTART.md) for the installed examples, commands, expected values and the optional AnnData and R bridges. The five commands are `decompose`, `bound`, `budget`, `interval` and `visit-log`. The single-marker command is available as `serial-audit-marker` and as `python serial_audit.py` in this checkout. Do not use real patient identifiers in demonstrations.

### New in 1.5.0

* Labelled audits check patient order on every confirmation and feature order on signed orientations. A permutation raises an error before a bound is calculated. Use aligned Series with a labelled DataFrame or use arrays consistently in positional mode.
* A visit log can record matrix availability independently of assay quality and analysis inclusion. Use the new 29-column template for measured-pair audits. The parser still accepts older logs for the original stage summaries.
* `audit_from_visits` and `audit_from_measured_anndata` include measured exclusions in fixed-budget audits. The existing `audit_from_anndata` performs the score-based analysis. See [the worked example](QUICKSTART.md#measured-pairs-and-assay-quality).

### Existing workflows

* Both partial-record and budget workflows reject ambiguous stratum labels. Keyed inputs must agree in patient order.
* `bound` reports guarantees, contrasts that can never reach the signed floor and unresolved features separately. The former combined count is now `no_certificate`. See [the definitions](BLIND.md).
* Statistical screens exclude features with zero variance in both groups. Raw-effect checks still evaluate them. The interval solver reports supported group-size ranges.
* The installable package includes a visit-log parser, a Python API and synthetic examples. The full source archive also includes the companion scripts and their tests. The wheel and Python source distribution contain the reusable package only.

For reproducibility, report the version, the checksum of the file used and the version-specific DOI listed under [Zenodo versions](https://doi.org/10.5281/zenodo.25196070).

## Additional source tools

* [Matrix audit, ranking bounds and comparison of two rankings](TOOLS.md) analyse matched visits.
* [Incomplete screening records](BLIND.md) give attainable limits from recorded counts and partial decisions.
* [Record verification at a fixed budget](BUDGET.md) reports feasible coverage and an upper bound on the optimum, including when a search is stopped early. For small logs, records.py compares all budgets and [schedule.py](SCHEDULE.md) chooses a nested order.

Try a local example with synthetic inputs.

    python -B budget.py schedule_example.tsv ../budget_example --budget 0 1 2
    python -B test_budget.py

Do not put private inputs, links between visits or selected record positions into public repositories.

## Legacy marker workflow

Use Python 3.12 and the versions in `requirements.txt` for the tested configuration. The source distribution requires NumPy, pandas, SciPy, statsmodels and threadpoolctl. The general tool runs directly, or can be installed with `python -m pip install .` in an appropriate project environment. Use `serial-audit-marker` for these legacy marker analyses. Study scripts run from the source directory.

Run from the directory containing this file with new output names.

```sh
python -B test_audit.py
python -B serial_audit.py synthetic.tsv DEMO demo.tsv
python -B serial_audit.py synthetic.tsv DEMO demo_perm.tsv --thresholds 0.1 0.2 0.3 --exact-permutation
python -B verify_summaries.py
python -B g_coverage.py simulation.tsv
```

The 18 tests use synthetic inputs. The default demonstration contains seven synthetic cases, one technical failure and six complete evaluable pairs. Its 24 output rows cover four scales and six rules including the unfiltered analysis. The verifier compares the synthetic example with `expected.tsv`, and, if companion summaries are present, checks SHA-256 digests against `results_index.tsv` and tests arithmetic relationships within the aggregate files. The separate simulation assesses interval coverage without patient data.

## Use with an independent cohort

Supply a tab-separated table with one row per patient and visit. The marker argument must match the suffix of the desired expression column.

| Column | Definition |
| --- | --- |
| case | Locally coded patient key unique within each visit |
| time | T1 at baseline or T2 at follow-up |
| non_pCR | 1 for non-pCR, 0 for pCR. For another binary outcome, document how the groups map to 1 and 0. |
| tech_ok | Optional 0 or 1. A zero excludes both visits from technical eligibility. The default is 1. |
| score | Continuous eligibility score. At each cutoff both visits are retained if the T2 score is at least the cutoff. T1 pass counts describe the same cutoff applied separately at baseline. |
| epi | Reference summary on the same log scale as the marker |
| Tissue_DEMO | Required whole-biopsy value for marker DEMO |
| Reconstructed_DEMO | Optional model-derived value for the same marker |

The tool rejects duplicate patient visits, inconsistent outcomes, infinite values and missing tissue values for technically usable measurements. Missing visits trigger an error by default. Use `--allow-incomplete` to count and omit incomplete pairs explicitly. An unavailable score, reference or reconstruction can be marked NA. The tissue comparison retains technically eligible pairs even when a reconstruction is missing. Relative and reconstructed comparisons require that scale at both visits. The unfiltered row allows missing T2 scores. A cutoff requires an observed T2 score in both the all-pair and retained-pair cells for that comparison. The score is observed at T2 once per patient.

Group counts progress from `entered` to `evaluable` after accounting for incomplete or technically failed pairs. The fields `missing_scale` and `missing_score_T2` report further missingness by outcome group. The `eligible` counts are the actual denominators for each row. They equal `retained` plus `excluded`. Follow-up exclusion differences use group 0 minus group 1 and a Newcombe 95% interval. Expression differences use group 1 minus group 0. The rows contain Welch intervals and descriptive pooled-SD Hedges' g point estimates for T1, T2 and the within-patient change. When either group has fewer than two patients the program records counts and suppresses that comparison. A zero variance status identifies an unavailable interval.

For each visit and for change, read the four columns `all_tissue`, `retained_tissue`, `all_scale` and `retained_scale` with the corresponding suffix. They refer to the same eligible set and its retained subset within a row. In this file, `all_scale_change` is the change contrast on the target scale. Subtract the all-pair tissue value to obtain `scale_shift_all_change`. The total displacement equals that shift plus `selection_tissue_change` plus `interaction_change`. The interaction equals the selection shift on the target scale minus the shift on tissue. The reference row reports the denominator contrast separately. Its interaction fields are blank. When a reconstruction is missing, compare its matched tissue columns with its own reconstructed columns.

The optional permutation module computes the absolute difference in means across all outcome allocations for up to 50,000 allocations. Larger sets use 20,000 random permutations by default with a plus-one correction and seed 20261213. Exchangeability is an assumption of this sensitivity analysis. The Hodges–Lehmann estimate is the median of all between-group pairwise differences. The accompanying rank-inversion interval assumes a common-shape location shift without ties. The rank distribution is enumerated for up to 300 observations and approximated thereafter. For sparse samples a finite two-sided interval may be unavailable. A constant vector returns the observed constant shift.

## NACI study results

The study replay requires separately prepared local inputs. It is independent of the general command-line tool and shares its permutation procedure.

```sh
python -B naci.py PRIVATE_INPUT NEW_AGGREGATE_DIRECTORY
```

The `PRIVATE_INPUT` directory requires seven files. Each numeric matrix is tab-separated, compressed with gzip and indexed by unique gene symbols. The 42 specimen columns are matched using their coded identifiers. The program verifies pair keys, outcomes and score agreement, then orders each visit by case key for deterministic resampling.

| File | Required content |
| --- | --- |
| inputs/naci_meta.tsv | id, case, time, non_pCR and project for 21 paired patients |
| scores.tsv | Same five fields and IP_default, IP_unfiltered, n_default, n_unfiltered, mass_default, mass_unfiltered, ok_default and ok_unfiltered |
| inputs/naci.tsv.gz | 17,970 shared tissue genes after normalisation over 19,735 mapped genes, on a linear per-million scale |
| inputs/recon.tsv.gz | Analytical reconstruction of the 17,970 genes, on a linear per-million scale |
| inputs/ref.tsv.gz | Fixed eight-lineage reference with 29,184 genes, equal-donor mean linear profiles, tumour lineage in the first column |
| Z_default.tsv.gz | Initial InstaPrism tumour allocation with the default abundance filter, 17,950 genes |
| Z_unfiltered.tsv.gz | Initial allocation without the optional abundance filter, 17,959 genes |

The upstream sources are [Science Data Bank collection 11624](https://doi.org/10.57760/sciencedb.11624) and the [Fan et al. supplementary tables](https://doi.org/10.1038/s41588-023-01570-0). Access and reuse follow their respective terms. Follow [the refit guide](INSTRUCTIONS.md) for input preparation, the R environment, two filter settings, sensitivity analysis and keyed comparisons. The two gene maps and study summaries are study materials distributed separately. No patient data, fitted objects or clinical worksheets are shipped here.

## Additional workflows

- published_score.py checks the published percentile scores from the supplementary workbook with local visit metadata.
- external_analysis.py and external_availability.py use separate public GEO data and local companion source manifests. See each command's help for download options. Keep raw data outside the checkout.
- cross_trial.py and simulate.py use a companion calibration.tsv alongside the scripts. The former also needs prepared cervical and GEO inputs. It checks the specified moments against those data. The latter generates synthetic trials. See the supplied study materials for the calibration file and study-specific figure scripts.

## Version and scope

For atlas preparation, run `fan_inputs.py` from the root of the full source tree and pass `--solver-dir .` to use the included `solver.py`. See [study instructions](INSTRUCTIONS.md) for the required data, gene maps and R dependencies. The optional `study/` scripts are included for historical reproducibility and run separately from the installable package. Source data and third-party software retain their own terms. The MIT licence covers our code.
