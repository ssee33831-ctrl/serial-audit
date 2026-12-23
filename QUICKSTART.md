# serial-audit 1.5.0

Measure how retaining different pairs and changing expression scale affect two-visit group contrasts. All installed examples use synthetic inputs. Record the package version, command, tolerances and checksums of the input and distribution used for each analysis.

## Install and run the examples

Use a fresh virtual environment with the Python dependencies declared in `pyproject.toml` already available. The AnnData example uses the optional `anndata` dependency. Building from source also requires setuptools 77 or later and wheel. The R example requires R and Bioconductor SummarizedExperiment. Run one of the two local installation commands per environment.

```sh
python -m pip install --no-index --no-deps serial_audit-1.5.0-py3-none-any.whl
python -m pip install --no-index --no-build-isolation --no-deps serial_audit-1.5.0.tar.gz
```

For a source checkout from GitHub, use `python -m pip install --no-index --no-build-isolation --no-deps .` in a disposable copy. The public interface uses modules within the Python package. Study-specific workflows remain separate.

Open a writable directory outside the distribution. Activate the installed virtual environment so that both `python` and `serial-audit` come from it. The commands below copy the installed examples and create new output directories. Use a fresh copy on each run.

```sh
serial-audit --version
python -I -B -m unittest -v serial_audit.test_package serial_audit.test_labels serial_audit.test_visits serial_audit.test_reviewed
python -I -B -m serial_audit.example_measured
python -I -B -c "import serial_audit as s, pathlib, shutil; shutil.copytree(pathlib.Path(s.__file__).parent / 'examples', 'demo')"
cd demo
python -I -B check_cli.py
Rscript --vanilla check_bridge.R
python -I -B check_anndata.py
```

The expected version is `serial-audit 1.5.0`. The R bridge uses `python` on PATH by default. Set the environment variable `SA_PYTHON` to the absolute path of the installed interpreter if needed. The AnnData example also runs independently of R. When R output is present it checks all 12 paired cells and all flow counts against the R export.

## Five commands and expected results

The following commands are the individual steps in `check_cli.py`. Run in a fresh copy of the examples. All participant, specimen and expression rows are synthetic. Six synthetic deletion designs are generated in the test suite.

```sh
serial-audit decompose --meta meta.tsv --t1 t1.tsv --t2 t2.tsv --refs EPCAM KRT8 KRT18 KRT19 --out decomp
serial-audit bound blind.tsv partial
serial-audit budget budget.tsv fixed --budget 0 1 2
serial-audit interval --meta meta.tsv --t1 t1.tsv --t2 t2.tsv --exclude 2 --out rank
serial-audit visit-log visit_log.tsv --out flow.tsv
```

| Command | Expected output |
|---|---|
| decompose | `decomp/features.tsv` has three paired targets in the common population after removing four reference genes. X has A = 4, B = 2, C = 5 and D = 2.5. `flow.tsv` inside decomp shows 4 + 4 retained. The paired whole-tissue row in `reference.tsv` gives R_matched = 1.25499004 and R_unstratified = 1.34474285. |
| bound | `partial/summary.tsv` has four feasible lists. Markers A, B and C in `partial/features.tsv` are positive, unresolved and negative at the 0.25 floor. |
| budget | `fixed/budget.tsv` has equal lower and upper bounds of 1, 4 and 8 protected targets out of 12 at budgets 0, 1 and 2. In larger searches report both bounds, gap and unresolved choices. Only a zero gap establishes the optimal count. |
| interval | `rank/support.tsv` has three supported sets. X spans 4.75 to 7.666667 in `rank/bounds.tsv`. Each feature endpoint is separately attainable under the interval model. The reported high-group size range covers supported sets only. When no set has at least two patients in each group, the range and endpoints are missing. The counts distinguish infeasibility from lack of support. |
| visit-log | `flow.tsv` has 48 rows. Of 15 participants, one has an unscheduled follow-up and one lacks a follow-up record. Counts passing each pair stage are 12, 11, 10 and 8. |

The Python test suite rejects malformed input for each command and checks the moment-based references against direct combinatorial calculations for six designs. The R example separately rejects five invalid inputs and recomputes the paired A–D contrasts and deletion references directly in R. The synthetic R check enumerates all 45 total-matched sets of eight. The main implementation uses an analytic reference.

## Measurements and contrasts

Use normalized expression on a fixed additive scale, with patients as rows and distinct features as columns. The matrix files start with `id`. Their row order can differ. A metadata row gives `high` (1 for higher response and 0 for lower), `score` at follow-up, and `lower` and `upper` for interval analysis. Missing or wholly unmeasured matrix rows in decompose contribute to flow counts. A partially missing target row is invalid. The interval command requires complete aligned rows at both visits. The matrix command uses the bottom 20% by default, rounding the number excluded to the nearest integer with halves rounded up. It fails on a tie across the cutoff. Supply a prespecified numeric `tie` column and `--ties secondary` to resolve a tie in the same direction as the main score. An unresolved secondary tie fails. Identifiers never resolve cutoff ties.

For each visit or paired change (T2 minus T1), contrasts are lower minus higher response. A and C use the original scale in all measured and retained pairs, respectively. B and D apply the second scale to the same two sets. In the example the second scale subtracts the per-specimen mean of four log-expression references. Prefixes `whole_max` and `common` in the population column distinguish all whole-tissue pairs from pairs observed on both scales. Use common rows for A–D. The selection, scale and interaction components are C − A, B − A and (D − B) − (C − A). They sum to D − A.

The matched deletion reference conditions on both observed group counts. The unstratified reference fixes the retained total m. The retained higher-response count k has hypergeometric weights normalized on max(2, m − n_low) through min(n_high, m − 2). The implementation averages the expected squared displacement across k before taking the square root. Zero references yield undefined ratios. The references describe displacement conditional on measured pairs. They cannot recover missing profiles or establish a clinical effect.

For partial records, `blind.tsv` begins with `high status stratum excluded_total`. Use kept, failed or unknown and a consistent total within each group and stratum. For fixed budgets, `budget.tsv` begins with `high failed stratum` and requires a known exclusion indicator for every measured pair. Both tables append finite feature changes, including those of measured exclusions. The Python wrapper `verify_statistical_targets` can screen targets on the observed list by Hedges’ g, Welch P or adjusted P. Verification then concerns the sign and raw effect floor. It does not certify that standardized or significance criteria survive every completion.

## Interpreting a certificate

In `bound`, `certified` counts features with a common nonzero direction and sufficient magnitude on every compatible list. `always_below` means that no list meets the joint criterion. `unresolved` counts the remaining features, for which the signed claim is uncertain. Thus `no_certificate = always_below + unresolved`. The tolerance for both sign and magnitude is 1e-10. Exact zeros cannot pass even at a zero floor. These guarantees concern a fixed matrix and the supplied counts.

The `budget` command uses the complete exclusion log. Its `unresolved` count concerns combinations of records. A scan capped at 50,000 combinations may end before optimality is proved. To allow two million scans use `--max-sets 2000000`. Report both bounds if they differ.

Use one unpadded, nonmissing stratum label per pair. The Python API also accepts homogeneous finite numeric codes. Supply aligned, unique pandas indices or use positional arrays in identical row order. Exclude identifiers from feature columns. For optional statistical screens, a feature constant in each group has no estimable standardized effect or Welch test. Such a feature is excluded from those screens and assigned P = 1 for the BH family. Its raw contrast remains estimable.

## Checking labelled confirmations

```python
import pandas as pd
from serial_audit import IncompleteLogAudit, FixedBudgetSolver

ids = list("ABCDEF")
y = pd.DataFrame({"X": [-5, 2, 1, 1, 0, 0], "Zero": [0] * 6}, index=ids)
high = pd.Series([0, 0, 0, 0, 1, 1], index=ids)
failed = pd.Series([1, 1, 0, 0, 0, 0], index=ids)
confirmed = pd.Series([0, 1, 0, 0, 0, 0], index=ids)
audit = IncompleteLogAudit(y, high, failed)
print(audit.floor(confirmed, 1)["X"])    # -2
print(-audit.floor(confirmed, -1)["X"])  #  1
result, _ = FixedBudgetSolver(audit, threshold=0.25).solve(1)
print(result["lower"], result["upper"], result["unresolved"])
```

Use a finite change matrix with unique, nonempty, unpadded text labels on each axis. The direct audit also accepts finite numeric labels. Specimen-linked adapters use text keys. The constructor takes patient-indexed Series for `high`, `failed` and any strata. It saves the original axes. Pass a binary patient-indexed Series to `floor` and a scalar orientation of +1 or −1 or a feature-indexed Series of those signs. The result is a feature-indexed Series. All vectors must match their axis exactly. Resolve mismatches against the source before changing order. The code cannot identify values that someone has attached to the wrong labels upstream.

The endpoints for X are −2 and +1. Exchanging A and B in the confirmation Series raises a ValueError, even though both are recorded exclusions. Use NumPy arrays throughout for a positional audit only if you can establish row and feature order independently.

## Measured pairs and assay quality

The [29-column template](serial_audit/examples/visit_log_template.tsv) adds `matrix_available` to the 28-column visit log. Enter 1 for a measured profile available on the selected scale, 0 for a known absence and `unknown` for unresolved availability. A zero expression value is a measurement. Each row belongs to one participant, visit, region and analysis. A recorded matrix requires a scheduled visit and a specimen. QC denotes quality control. Preserve the assay result and reason even if the analysis stops at QC.

| Circumstance at a visit | matrix_available | assay_status | included | Consequence for a pair with the other visit complete and passing |
|---|---|---|---|---|
| No specimen, material_available = 0 | 0 | not_assayed | not_assessed | Outside the measured set |
| Specimen obtained, assay never performed | 0 | not_assayed | not_assessed | Outside the measured set |
| Failed assay without a matrix | 0 | fail | not_assessed | Outside the measured set |
| Existing matrix fails QC | 1 | fail | not_assessed | Measured and excluded under the example rule |
| Downstream analysis exclusion | 1 | pass | fail | Measured and excluded at the inclusion stage |
| Complete and retained | 1 | pass | pass | Measured and retained |
| Matrix present, QC unknown | 1 | unknown | not_assessed | Measured, decision unresolved |
| Missing visit row | unknown | unknown | unknown | Availability unresolved |

`parse_visit_log` preserves the four-stage table, visit reasons and original assay and inclusion entries in `assay_status_source` and `included_source`. A missing row stays unknown. In the patient table, `measurable_pair` describes matrix availability at both visits. A known absence precludes a pair. Otherwise both flags must be known to resolve availability. `assay_pass_pair` records whether the pair passed through the assay stage. The terminal `retained` and `failed` fields remain missing after an earlier failure.

The example study rule assigns `budget_failed = 1` to measured QC failures and subsequent analysis exclusions and 0 to measured, retained pairs. Unmeasured pairs and unresolved decisions have a missing budget flag. The adapters stop when pair availability is unresolved or any measured pair lacks a known outcome or budget decision. Use this rule only when it agrees with the study definition. For a different prespecified rule, construct the complete labelled `failed` vector from the appropriate records and use `IncompleteLogAudit` directly. The separate single-table `bound` command addresses partial status information with known totals.

Run the example with Python and the package installed.

```python
from serial_audit import audit_from_visits, FixedBudgetSolver
from serial_audit.example_measured import fixture

table, obs, expression = fixture()
first, second = [expression.loc[obs.visit.eq(t)] for t in ("T1", "T2")]
result = audit_from_visits(first, second, table)
print(result["paired_patients"], result["retained"], result["excluded"])  # 54 49 5
solver = FixedBudgetSolver(result["audit"])
print(solver.solve(5)[0]["lower"])  # 2
```

For this synthetic dataset the first visit has five finite profiles that fail quality control. All 54 pairs have measurements, 49 pass and the five failures have no downstream inclusion decision. The two input DataFrames have specimen codes as rows and identical feature columns in the same order. Provide all measured pairs, including exclusions. Use the parsed patient order for an optional strata Series. To use AnnData with the same visit log, call `audit_from_measured_anndata(adata, table)` with specimen codes as observation names and `patient_id`, `visit` and `response` in `obs`. Use `layer` for a named matrix. Both adapters compute follow-up minus baseline. Sparse matrices are densified.

## Local visit log and AnnData

The blank `visit_log_template.tsv` proposes local fields. The populated `visit_log.tsv` illustrates the earlier 28-column format with synthetic data. Use the new template for the measured-pair adapters. Each row describes one participant, visit, region and analysis. Keep the keys and detailed records under institutional access controls. Review small cells before sharing aggregated output.

| Fields | Interpretation |
|---|---|
| local_pair_code, visit, region, local_specimen_code, site, scheduled | Stable local codes. Use one record per selected region and visit. An acquired specimen needs a unique code. Record unscheduled visits explicitly with scheduled = 0. A missing visit row remains unknown. |
| material_available, pathology_status, assay_status, included | Ordered decisions on acquisition, pathology eligibility, assay quality and inclusion. Use pass/fail or 1/0. Unknown, blank and not_assessed remain undetermined. A stage failure ends the path. A nonperformed assay (not_assayed) cannot by itself establish technical failure. |
| pathology_metric, value, unit, section_link, assay_batch | Record the measured tissue quantity and linkage to the assayed material separately from the eligibility decision. |
| analysis_name, score, threshold, scale, decision_source, rule_version, relative_study_day_or_cycle, reason | Identify the analysis, score, rule, relative timing and reason. Use a relative study day or cycle in place of a calendar date. Store the numeric T2 score separately from pathology value. |
| treatment_arm, response_definition, response_group, ypT, ypN | Specify the outcome definition and arm. Use unknown for undocumented fields. The default labels are pCR and non-pCR. Override both labels for other definitions. |

Use `--analysis-name` and `--region` when several analyses or regions are present. The parser keeps participants with a missing record in the selected region and counts that visit as unknown. Resolve within-region replicates before ingestion. Contradictory outcomes, repeated records or specimen reuse within a selected analysis and region cause errors. In a planned pair, both visits must pass each stage. A known failure at a stage takes precedence over an unknown decision at that stage. Otherwise an unknown decision ends assessment. The stage table reports the size of the cohort and counts of unscheduled, entering, assessable, passing, failing and unknown records by visit and pair, for all participants and separately for lower, higher and unknown outcomes. Each stage uses the previous stage’s passes as its denominator. Participants absent from both visits cannot be counted from this log alone.

The parser returns a dictionary with aggregate `stage_table` and local `patients` and `visits`. The CLI only writes the aggregate table. AnnData takes one observation per measured specimen. Use the specimen code as the observation name. Supply all measured pairs, including analytical exclusions. A linked log adds explicit checks of patient, visit, specimen, response, score and retained status.

```python
import anndata as ad
import pandas as pd
import serial_audit as sa

x = pd.read_table("samples.tsv", index_col="sample")
a = ad.AnnData(X=x.iloc[:, 4:].to_numpy(float), obs=x.iloc[:, :4],
               var=pd.DataFrame(index=x.columns[4:]))
log = sa.parse_visit_log("visit_log.tsv", analysis_name="demo", region="main")
result = sa.audit_from_anndata(a, visit_log=log, score_col="score",
                               reference_genes=["EPCAM", "KRT8", "KRT18", "KRT19"])
print(result["four_cell_decomposition"])
```

The adapter accepts in-memory dense or sparse normalized data and converts the selected matrix to dense storage. Use patient-level profiles small enough for memory. It rejects duplicate patient visits, missing T2 scores, unrecognized outcomes, partial pairs and missing reference genes. For score ties supply a prespecified `tie_col`. The R bridge exports normalized SummarizedExperiment profiles to local TSV files and invokes the installed Python matrix command. Log parsing is implemented in Python.
