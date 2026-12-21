# Verifying a claim with incomplete exclusion records

Use `blind.py` when the complete screening log is unavailable to the analyst. The required data are a finite measurement for each pair, the number excluded in each response-by-stratum cell, and any individual screening decisions that can be verified. The program accepts all statuses as unknown if only totals are available. There is no need to supply the observed retained contrast, its sign or a fully labelled exclusion vector.

From the code archive root, run the synthetic example in a fresh directory.

    python -B blind.py blind_example.tsv ../example_blind --threshold 0.25
    python -B test_blind.py

## Input

Use a tab-separated file containing one row per patient. Supply the following four fields in order, then one or more unique feature columns. Validate identities and pairing locally before removing the identifiers. A feature can be a baseline measurement, a follow-up measurement, or the follow-up value minus the baseline value for the same person. Use a common definition and scale across patients.

| Column | Definition |
| --- | --- |
| high | 0 for lower response and 1 for higher response |
| status | `failed` for a verified exclusion, `kept` for a verified retention and `unknown` otherwise |
| stratum | Unpadded, nonmissing string, for example a baseline sequencing batch. Use a single constant if only response-group counts are known |
| excluded_total | Number excluded within the combination of high and stratum, repeated unchanged on every row of that cell. This count includes verified exclusions |

The exclusion is from the paired comparison. If several reasons affect the same person, count that person once. The program checks consistency of the reported totals with the verified statuses and requires two retained patients or more in each response group. Missing expression, unknown group membership and missing stratum totals require separate assumptions. Do not enter zeros in place of missing features.

## Output and interpretation

`features.tsv` reports the smallest and largest attainable group 0 minus group 1 mean difference for each feature. `positive` or `negative` means every admissible completion has that sign and reaches the requested absolute magnitude. `always_below` means no completion meets the joint sign and magnitude criterion, including a zero contrast at a zero floor. `unresolved` means at least one completion meets the criterion, but the same signed result is not guaranteed across all lists. The previous combined count is now `no_certificate`. It equals `always_below + unresolved`. The number certified is the sum of the two signed counts. Use `--threshold 0` for sign alone. A tolerance of 1e-10 applies to both the magnitude test and the exclusion of zero. `summary.tsv` gives retained counts, distinct feasible lists and feature totals by result. These are deterministic limits conditional on the data and counts. They assign no likelihood to individual lists.

The synthetic input has four feasible lists. Its first and third features are guaranteed positive and negative respectively at 0.25. Its second feature is unresolved. Keep individual statuses and row-level input private.

Within each cell, subtract the verified retentions from the required retained count. Choose that many unknown observations with the lowest values to minimise the cell sum and the highest values to maximise it. Add the sums of verified retentions. Combine the lower bound for group 0 with the upper bound for group 1 and reverse the choices for the other endpoint, dividing by fixed retained group sizes. Each endpoint is attained for its feature. Different features may require different completing lists. The unconditional guarantee for any set of individually certified claims holds on every list.

With a complete exclusion list, `records.py` solves a complementary design problem. It finds the best subset of that list to verify at each budget, conditional on the target data, the screening record and known totals. It considers exclusion disclosures only. In contrast, `blind.py` assesses any supplied partial record and can also use verified retentions. Keep the record selection process separate from assessment. Choosing a different retrospective optimum for each feature overstates what one common record subset can guarantee. The best subsets for successive budgets need not be nested.

## Independent checks

Synthetic tests compare the bounds against explicit enumeration for 180 designs at four thresholds (6,480 feature-threshold cases, seed 580913).
