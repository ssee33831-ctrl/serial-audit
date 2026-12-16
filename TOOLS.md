# Paired expression and exclusion tools

See [BUDGET.md](BUDGET.md) for larger searches at a fixed budget. Examples and tests in this release are synthetic. Run from the source directory.

## Which exclusion records establish a paired comparison?

The header-only visit_log.tsv is a suggested private study record for a two-visit study. Keep one row per planned visit, specimen and named analysis, with local codes only. Record unavailable material, unknown links, failed assays and analysis omissions separately. Reserve a missing value for unknown decisions and give every fraction its denominator. Collapse regional replicates by a prespecified rule, construct matched pairs and generate the input below separately for each audited contrast. Never use row order to join visits. Keep the log under institutional access controls. The template is not direct input to the commands.

Three commands address different states of knowledge. All use one row per patient and group 0 minus group 1. Prepare one numeric column per feature with fixed measurements, typically follow-up minus baseline. Do not include identifiers. Finite measurements must be available even for omitted patients. A rejected measurement may be unreliable. Use it for a sensitivity comparison only. These tools cannot recover an unmeasured profile or establish the biological truth of a reported contrast.

Run from the code archive root, with assertions enabled, using fresh output directories. The examples are synthetic. Keep row positions and source records private.

    python -B blind.py blind_example.tsv ../demo_partial --threshold 0.25
    python -B records.py schedule_example.tsv ../demo_known --shared --threshold 0.25
    python -B schedule.py schedule_example.tsv ../demo_order --threshold 0.25

1. [Partial log](BLIND.md). The analyst knows numbers excluded and possibly some individual decisions. Use the sharp limits to determine which directions and magnitudes remain possible even without a full list.
2. Full log. Supply high (0 or 1), failed (1 if excluded), stratum (e.g. batch, or a constant) and numeric features. All cells use outcome crossed with stratum. Each group needs at least two retained rows. features.tsv reports the observed contrast, limits based on counts alone, and minimum_verified. A value of −1 indicates that the observed contrast itself misses the target. Zero means the counts suffice. A positive value is the minimum number of *known exclusions* whose confirmation guarantees the result over all remaining completions. The target is the observed sign at or above the chosen absolute magnitude. Sign comparisons use 1e-10 tolerance. Use meaningful units. With --shared, shared.tsv reports the number of targets supported together at each verification budget. The mean gives equal weight to all subsets of the actual flags. Only --local-witness also reports one choice of private input row positions for each budget.
3. [Sequential checks](SCHEDULE.md). A custodian with the full log can choose a single verification order across budgets. The objective is the sum of coverage counts, with equal weight for each budget. The order and the best sets in step 2 are retrospective optima. They require the original decisions and feature matrix.

The fast per-feature algorithm works without enumerating lists. The best common subset and order require exponential time in the number of exclusions. Both commands limit the default search to 4,096 subsets (12 exclusions). These calculations apply to fixed arithmetic means. They do not extend to changes of normalisation, model refitting or imputation. The utility does not replace record archiving or grant permission to disclose subject data.

    python -B test_records.py --output ../validation.tsv
    python -B test_blind.py
    python -B test_schedule.py




## Comparing two rankings

## Command-line example

Start in the root of the code archive. Use Python 3.12 with the packages in requirements.txt and keep assertions enabled. All example inputs are synthetic. Keep patient data and outputs in private local directories.

    python -B test_overlap.py
    python -B compare_lists.py --meta transfer_example.tsv --t1 t1.tsv --t2 t2.tsv --exclude 3 --width 0.05 --out ../list_demo

The TSV files require a unique id in the first column and exactly matching patient sets. Both visits need the same finite numeric features with identical names. The metadata require a binary high group, closed lower and upper score limits and a point score called second. Use a common unit for the first limits and the width on each side. The second score enters by rank only. Both scores increase with retention priority. Standardise decimal precision before analysis. Equality in the second measurement uses the stored values. For expanded intervals we allow 1e-12 in comparing endpoint gaps. Exclude a fixed number at the low end. Resolve ties in all possible ways. Group counts may vary. Analysis excludes no observations before ranking. Prepare matched complete measurements on one chosen scale before using this command.

lists.tsv counts distinct sets, including those with fewer than two entries per group. first and all are the smallest widths admitting at least one or every second list. shared counts those admitted at the supplied width. The example has 14 initial lists, all three second lists admitted, and first and all equal to 0 and 0.05 to rounding. Counts convey feasibility, without modelling selection probabilities.

contrasts.tsv compares the lower minus higher group means of visit 2 minus visit 1. Its limits use supported lists only. outside flags any second endpoint beyond the first limits. possible_opposite and certain_opposite require a constant initial sign opposed by at least one or by all supported second lists. Missing flags indicate a lack of support in one or both rankings. Compare the two support counts before interpreting bounds. The second ranking is a comparator, never a calibration standard. A chosen set of score ranges remains an assumption.

The command uses the partition described in [Goldberg et al.](https://doi.org/10.52202/085713-1848) via rank_bounds.py. overlap.py counts intersections and locates the critical half-widths. The randomized test uses seed 571217. 

## Ranking with interval scores

This method adapts the interval partition in Algorithm 1 of Goldberg, Fanti and Shah, Advances in Neural Information Processing Systems 38 (2025), https://doi.org/10.52202/085713-1848. It gives attainable feature-wise limits at fixed or varying response counts. Scores can vary independently over the stated intervals. The returned endpoints are conditional on those intervals and the supplied measurements.

    python -B test_rank.py
    python -B rank_bounds.py --meta rank_example.tsv --t1 t1.tsv --t2 t2.tsv --exclude 3 --out ../interval_demo

Use tab-delimited files. First column id indexes the same unique subjects in each file. Supply binary high, finite lower and upper limits including equality, and matching finite numeric feature columns at both visits. Complete all preprocessing and any technical exclusions before this step. The analysis keeps the input measurements fixed. It permits independent scores in closed intervals and all boundary ties. It returns bounds for the lower-response mean minus the higher-response mean of visit 2 minus visit 1. The example has seven sets, all supported, with three or four high responders. Feature c spans −0.33033 to 0.46117. Add --keep-high 3 to constrain the high-response count. Inspect support.tsv before bounds.tsv. With no supported set the bounds are missing. The range of counts concerns supported sets. A minimum of two patients per group is required. Narrow intervals and a single sign give no information about sampling error. Different features may need different patient sets to reach their endpoints.

In Python call rank_bounds.bounds(changes, high, lower, upper, k, keep_high=None). Rows are patients and columns are features. The default rule is interval. The function returns lower and upper vectors and a dictionary of counts. Use rule='counts' for unrestricted identities. The optional rule='individual' relaxes the common cutoff using individual eligibility before applying group totals.

## Paired matrix analysis

From the source directory run

    python -B test_matrix.py
    python -B matrix_audit.py --meta meta.tsv --t1 t1.tsv --t2 t2.tsv --refs q --out ../matrix

The example retains five lower and three higher responders. The count-matched reference has 24 subsets. Whole-tissue paired limits for synthetic feature a are 0.3285333 and 1.6092. Subtracting q changes them to −0.6936 and 1.4924667. Both analyses use available pairs.

## Inputs

Provide UTF-8, tab-separated files with unique, nonblank column names. The first column of every matrix and of the metadata must be id, a unique, nonblank patient key. The reader preserves keys as text, including leading zeros. Each record must have the same number of fields as the header. An extra field, omitted field or blank record stops the analysis. Use explicit empty fields or NA for missing measurements. Each row represents one patient. The program aligns keys and feature names before calculating contrasts. Store identifiable or restricted files only in an authorised environment.

* --meta gives id, high (0 lower response or 1 higher response), score and optionally tie. Supply valid group labels throughout. Complete whole-tissue pairs require finite scores and secondary values.
* --t1 and --t2 are matrices of measurements on the intended additive analysis scale. Transform abundances before use. The program applies no log transformation. Name features identically at both visits. Optional --genes gives a text file with one target name per line, without a header. By default all features outside --refs are targets.
* --refs takes space-separated reference names in both matrices. The alternative value subtracts the patient's arithmetic mean over these reference features at the same visit. Use disjoint targets and references. Alternatively supply --alt1 and --alt2, separately estimated measurements for the same targets. When neither option is present, the alternative copies the first scale as a check.
* An absent row or an entirely missing block indicates no measurement. A block covers all targets or all reference features at one visit. Blank fields and NA encode missing values. A missing alternative estimate, including loss of the entire reference block, leaves an otherwise complete whole-tissue pair in whole_max. Partial feature loss within a block and infinite entries stop analysis. Resolve measurement quality and define a common gene set upstream.
* The default --fraction 0.2 removes the lowest fifth among complete whole-tissue pairs. The program multiplies the decimal fraction by the number of complete pairs, then rounds to the nearest patient with halves rounded up. For example, 0.29 of 50 pairs removes 15. Select --drop high to remove high scores. For --ties secondary, an available secondary score is sorted in the same direction, then the text key in ascending lexical order. The default secondary score is zero. For --ties key, the key alone breaks ties. For --ties error, the program rejects a boundary tie. Inspect tied cases and choose a scientifically justified rule. The general tool applies a single specified ranking. Study-specific tie sensitivity analyses are separate.
* Use --threshold VALUE in place of a rank fraction to retain values at or above the cutoff (at or below with --drop high). A threshold tie stays in the analysis. The tool applies the screen once in complete whole tissue and intersects this selection with measurement availability for the four cells.

## Outputs and definitions

flow.tsv counts each group at each step. features.tsv contains feature-level contrasts. reference.tsv contains the group-matched deletion summaries. A population with fewer than two retained patients in either group has status insufficient_retained and no feature contrasts. Missing outputs are NA. Outputs contain no individual patient rows.

For T1, T2 and the patient-level difference T2 minus T1, the contrast is the lower-response mean minus the higher-response mean. In the common population, A and B use the full pairs measured on both scales. C and D use the retained common pairs. A and C use the original scale. B and D use the alternative. In whole_max only A and C apply, with all complete whole-tissue pairs as the initial population. The four-cell identity is

    D - A = (B - A) + (C - A) + [(D - B) - (C - A)].

The two components of the paired selection shift are the follow-up selection shift and the negative baseline selection shift. For a given scale write delta for the vector of selection shifts over features. RMS is its root mean square. Uniform sampling without replacement within each group j, with n_j patients and m_j retained, gives

    R^2 = average over features of sum_j [(1/m_j - 1/n_j) s_j^2].

Here s_j^2 is the full within-group feature variance with denominator n_j minus one. R is the square root of this second moment. Subtract each patient's mean across target features to obtain the centred calculations. A common additive offset leaves the centred shift unchanged. Quantiles p025, median and p975 describe the distribution of matched RMS. The upper count includes values at least as large as the observed RMS within floating-point tolerance. Exact enumeration includes the observed set. The upper count and RMS/R describe different properties.

### Numerical precision

The matrix routine uses double precision with machine epsilon ε. A group with no deletions contributes zero to the reference. In each other group, let S be the vector of maximum absolute input values per feature before centring. For paired differences, these maxima also include both visit matrices. For reference offsets, they also include the original target measurements at the corresponding visits. The routine compares every row with the first row of that group. It treats the group as constant if all absolute differences are at most 8 ε S feature by feature. For centred rows the bound is 8 ε (S + mean(S)) to account for subtracting each row mean. If all contributing groups are constant to this precision, R and the corresponding RMS are zero, the ratio is NA, the reason is zero_reference and all draws tie. The same checks apply separately to the original and centred calculations.

For each visit and scale, let U be the root mean square across features of their mean absolute input values across patients. The upper count uses a tolerance of ε [64 max(R, observed RMS) + 8 U]. The second term accounts for rounding when subtracting nearly equal contrasts. This tolerance scales with the measurements. For the separate direct calculations on the study's fixed expression scales, compare_methods.py retains its absolute tolerance of 1e-10.

The default --cap 100000 enumerates up to 100,000 sets. Larger spaces use --draws 10000 and --seed 552026. The same draws apply to all features, visits and scales within a population. Each random set retains distinct patients within groups. A set can recur across Monte Carlo draws. The matrix implementation evaluates a quadratic form with a patient-by-patient Gram matrix. The reference requires memory quadratic in the number of patients. Use a smaller cap for large studies. The code handles two visits, two groups, unweighted group means and fixed measurements. It provides no correction for informative missingness or inference on unobserved tissue.


### Sharp bounds in features.tsv


For every population, visit and scale, *_min and *_max give the extreme retained contrasts at the specified group counts. *_sign_invariant indicates that the entire range is strictly above 1e-10 or strictly below -1e-10. This absolute threshold is in the input units, chosen for the study's log2 expression scales. Changing units can change the sign flag. Convert measurements back to their original analysis units before comparing flags. The upper-count tolerance above applies only to the matched reference. A different subset may be required for each feature. The bounds assume that all measurements are fixed. Restricting eligibility further, changing subject weights or re-estimating profiles after removal changes the problem. The alternate columns apply to common pairs only.
