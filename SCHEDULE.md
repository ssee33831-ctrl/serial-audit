# One verification order across budgets

For some audits a data custodian can check one additional exclusion at a time. The previous checks remain available. A set that maximises the number of supported features after three checks need not be a subset of the best four. The schedule extension obtains one order of exclusions that maximises the sum of the supported feature counts across all budgets. The objective weights budgets equally. Repeatedly counting a feature that remains supported rewards earlier verification.

## Running the example

Use the same fully labelled input as `records.py`, with columns high, failed, stratum and then one or more finite feature values. The custodian must know all excluded rows in advance. Analysts who only have partial records can instead use [blind.py](BLIND.md) to calculate bounds from the available information. Use a fresh example output folder.

    python -B schedule.py schedule_example.tsv ../example_schedule --threshold 0.25 --local-witness
    python -B test_schedule.py

The optional local witness column gives the one-based data row added at each step, excluding the header. Omit the flag for aggregate output. Keep row indices private. Use the same features, thresholds, group counts and strata throughout.

The synthetic expression example was selected to demonstrate a failure of a greedy ordering. It was the eleventh draw of a 10 by 15 matrix of independent uniform integers from −4 to 4 divided by two, generated with NumPy default_rng seed 582103. Its group and exclusion labels are fixed in the example. The best order gives 1, 3, 8, 11 and 12 verified features for budgets zero to four, for a total of 35. A greedy rule that always maximises the next count gives 1, 4, 7, 9 and 12, for a total of 33. Re-optimising the set at each budget without the nesting constraint gives a sum of 36. This constructed example illustrates feasibility and gives no estimate of average performance.

## Algorithm

Let F contain k actual exclusions. For each subset S of F, compute c(S), the number of features whose observed direction and required magnitude hold under every completion consistent with S and the cell totals. The completion calculation uses the same response-by-stratum limits as `records.py`. The unrestricted best at size b maximises c(S) over subsets of size b. Its separate optimisers need not form a chain.

Set D(empty) = c(empty). For any nonempty S, set D(S) = c(S) + max over i in S of D(S without i). Every order ending with i has a preceding order containing exactly S without i. An optimal preceding order attains the stated maximum for that final step, which proves the recurrence by induction. Backtrack from F to recover one optimal order. Ties in the final step use the first row index among the maximisers of the preceding value. Greedy ties use the first available row index for the next step.

After constructing the 2^k subset counts, the recurrence uses O(k 2^k) operations and O(2^k) stored values. Computing c(S) requires an additional bound calculation for each subset. The current command limits the search to 4,096 subsets (k at most 12). The partial-record bounds in `blind.py` and per-feature optimisation in `records.py` do not enumerate subsets of confirmed failures.

## Output

| Field | Meaning |
| --- | --- |
| records | Number verified so far |
| independent_best | Best count with a common set re-optimised at this budget, without nesting |
| number_best | Number of verifying subsets attaining that count |
| optimal_schedule | Number supported at this step of one order maximising the cumulative total |
| greedy | Count after choosing the best available next exclusion at each step |
| expected_uniform | Mean across all subsets at this budget, also the expected count under a uniformly random order |
| lost_at_budget | Unrestricted common best minus the count at this step of the optimal order |
