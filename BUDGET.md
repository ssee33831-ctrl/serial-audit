# Choosing records at a fixed verification budget

A study custodian has a complete exclusion log. Which b exclusions, if confirmed, guarantee the sign and magnitude of the largest number of paired mean differences? The reader is assumed to know the input values and exclusion counts in each response-by-stratum cell. Once a record is confirmed, every compatible membership list must exclude that row.

## Run

Use the same tab-separated input as records.py. The first fields are high (0 or 1), failed (1 for excluded, 0 for retained) and stratum (a complete category or a constant). The remaining columns hold finite values for one patient per row, e.g. follow-up minus baseline. The comparison is group 0 minus group 1. At least two retained patients are required per group. Do not include identifying columns. Keep the linkage information private.

    python -B budget.py schedule_example.tsv ../demo_budget --budget 0 1 2 --threshold 0.25
    python -B test_budget.py

Use a new output directory. With a complete log you can also use records.py for separate feature optima or schedule.py for a nested sequence on a small problem. Use blind.py when individual decisions are partly unknown.

## How to read budget.tsv

* targets is the number of observed group contrasts with nonzero direction reaching the absolute threshold. Use a scale-appropriate threshold. Sign checks use a tolerance of 1e-10, and magnitude comparisons allow the same tolerance. Guard against numerical cancellation by scaling measurements responsibly.
* lower is a feasible number of simultaneously supported targets. upper bounds the best possible coverage. gap is their difference. Only a zero gap certifies the optimum under the chosen tolerance. The selection is retrospective. It requires knowledge of the actual exclusions. Optimal sets at different budgets need not be nested.
* choices counts possible subsets of the actual excluded records. enumerated and pruned describe the partition search. unresolved counts the rest. A subset can also have been evaluated during the warm start. These are not counts of patient membership lists.
* greedy uses first-in-input-order tie breaking. sample_mean and sample_best describe uniform draws with replacement across subsets, not exhaustive expectations. heuristic reports the best warm start after the optional local exchanges. heuristic_steps counts greedy and exchange candidates only. Ties in the search may yield distinct optimal subsets.
* --local-witness writes sensitive one-based data row numbers for a feasible solution (the header does not count). Do not redistribute those numbers. The default output contains aggregate counts only.
* --max-sets caps the number of combinations scored by the partition scan, excluding preprocessing, bounds, warm starts and cell tables. --max-alloc limits the number of cell allocations to partition. The fallback uses a global relaxation and flat enumeration. --rounds controls best single swaps, --samples the number of random starts and --seed their seed. Results can remain inconclusive. Increase the scan cap or reduce the requested budget when appropriate.

## Computation

Orient each contribution towards the observed sign and divide by its retained group denominator with the corresponding group sign. In a cell retaining m rows, let s be the ordered contributions and c the ordered contributions of the q confirmed exclusions. At zero checks the least possible signed sum uses the m smallest values. After verification its increase is the sum over j from 1 to q of max(0, s[m+j] - c[j]), with one-based indexing. To see this, take the shortest prefix with m unconfirmed rows. If it contains l confirmed rows, remove those l contributions from the prefix. The first l differences are nonnegative, and the subsequent ones are nonpositive. This also handles ties.

For each feasible allocation of checks to cells, choosing the smallest q actual excluded contributions separately per feature gives an upper bound. A record is mandatory for a feature if leaving just that record unconfirmed fails the target. If q checks are available in a cell, a supported feature can require at most q of them. Split one credit for each such feature over its mandatory rows within that cell. The sum of the largest q credits plus the features with no requirement bounds simultaneous coverage. Credits are rounded upwards in units of 2^-20. Intersect these bounds. For many allocations, a separate per-feature dynamic programme can tighten the global relaxation within a memory cap.

The scan skips allocations that cannot improve on an attained count. Where feasible the algorithm batches two lists of cell gains on the remaining features. It rechecks close threshold decisions and the final witness using the original retained-mean calculation. Search remains combinatorial. The program does not impute unobserved measurements, estimate a causal effect, or certify adjusted P values, refitted models or changes of normalisation. Standard errors from a sampling model have a separate interpretation.

## Reproducing larger searches

The default cap is 50,000 scanned combinations. Set `--max-sets 2000000` to allow two million. A larger cap can reduce the gap but cannot guarantee closure. Here `unresolved` counts unexamined combinations still relevant to optimality, whereas in `bound` it counts features with an indeterminate signed result. The budget solver assumes that the excluded rows are already known. It does not predict the yield of checking unknown records.
