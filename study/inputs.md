# Paired NACI reconstruction and sampling sensitivity

This study-specific workflow requires independently prepared study inputs. The archive of aggregate results does not contain single-patient data. Do not upload unpublished inputs, scores, memberships, Z matrices, fitted objects or individual leave-one-out estimates. Check the terms of each source before local reuse.

## Files and order

Create an empty working folder named work. Under work/InstaPrism_Expression/inputs, prepare four tab-separated files. In matrices the first field is a unique gene symbol. Further fields are unique specimen labels, in the same order as the metadata, or lineage names in the reference. No external clinical identifiers are needed.

* naci_meta.tsv contains id (unique specimen label), case (paired study label), time (T1 or T2), non_pCR (1 without, 0 with later pathological complete response) and project (study model composition score). Use 21 T1 rows, then the 21 T2 rows in exactly the same case order. The outcome must agree for both visits. Matching the original Monte Carlo endpoints requires the original case order. Check that groups contain 16 and 5 patients.
* naci.tsv.gz contains 17,970 shared genes by 42 specimens on a linear abundance scale. Whole-biopsy values use 10^6 times the gene signal divided by the sum across 19,735 mapped genes, **before** subsetting. Input columns thus need not sum to a million. These are normalised abundances, not integer UMI counts.
* ref.tsv.gz contains one non-log, equal-donor mean CP10K reference per lineage. Use the eight original lineage names, including tumor_squamous. Supply the full mapped reference (29,184 genes). Reference preparation discards genes that have zero expression across lineages.
* recon.tsv.gz contains the study model tumour reconstruction on the 17,970 shared genes and 42 specimens. The column sums are 10^6. Convert precomputed log2(CPM + 1) to the linear scale by exponentiating base two and subtracting one. Study model outputs and whole-specimen data are separate inputs.

An optional naci_scores.tsv containing the same five metadata columns plus IP_default, n_default, IP_unfiltered and n_unfiltered allows regression checks against archived fitted scores and gene counts. Omit this file for a fresh analysis.

## Commands

Use R with InstaPrism 0.1.6, and Python with numpy, pandas, scipy and statsmodels. From the directory containing the scripts run

    Rscript --vanilla fit.R work/InstaPrism_Expression/inputs work/InstaPrism_Expression
    python -B paired.py work

Use an optional third argument to fit.R for a local R package library. The study installation adapted dependency declarations only. The R and C++ algorithm source followed commit 7d3b57cde9342c5eac7282f4c2d8bff09f21e693 of humengying0907/InstaPrism. Consult Hu and Chikina, Bioinformatics 2024, doi 10.1093/bioinformatics/btae440. The fit uses the initial, one-state-per-lineage reference without an update. The default filter operates jointly on 42 specimens. IP_unfiltered turns off bulk outlier filtering but still requires reference coverage. A second algebraic check verifies allocation using the per-gene contribution of the tumour lineage divided by the sum across states. The fit summary reports the maximum absolute discrepancy divided by the greater of one and the allocated value. Post-fit expression is log2(1 + 10^6 Z / sum of Z over the retained genes within a specimen). The analysis flags a score or allocated mass at or below 10^-8 as unavailable.

## Aggregate output

* FitQA.tsv reports arithmetic and coverage checks. A missing max_theta_error indicates no archival comparator.
* Coverage.tsv reports denominators, marker availability, finite and zero values before group contrasts.
* Contrasts.tsv contains the mean without pCR minus the mean with pCR. Time Change denotes each subject's T2 minus T1. The low and high fields are Welch 95% bounds. Hedges g uses the pooled SD and factor 1 − 3/(4 df − 1). The g_lo and g_hi fields use patient bootstrap percentiles. Common_ indicates renormalisation of fitted linear values on the common retained genes before the log transform. The original fitting step is unchanged. Epi9 is the marker value minus the mean of nine epithelial log values.
* LinkedShifts.tsv compares each scale to the named comparator within the same patients. The lo and hi fields are Welch bounds for the group contrast of within-patient scale differences. Delta g subtracts separately standardised effects, with dg_lo and dg_hi from synchronous bootstrap draws. P and q_p are reported for comparisons of either InstaPrism fit with the study reconstruction, separately by gene universe and visit contrast. Contrasts and shifts use separate 15-gene Benjamini–Hochberg families. Shared denominator shifts and other descriptive comparisons do not have separate tests. The adjustment does not account for earlier panel selection.
* LOO_ranges.tsv summarises fixed-fit participant deletion checks. The detailed LOO_internal.tsv must stay local.
* Selection.tsv retains both visits when the study score at T2 is at least the cutoff. Exclusion differences use pCR minus non-pCR with Newcombe intervals, the reverse of expression contrasts. The expression shift equals the retained minus the full contrast. Component Change subtracts the shift at baseline from the shift at follow-up. A group smaller than two prevents expression comparisons in the retained sample. Counts and exclusion proportions remain defined.

Bootstrap intervals use the 2.5th and 97.5th percentiles over finite, eligible draws. Seed 20261213 generates 10,000 linked resamples within outcome groups. Patient identities are drawn with replacement, keeping visits and estimates together. Fixed expression matrices omit model fitting and reference uncertainty. At each estimable cutoff, validity requires at least two retained draws in each group after reapplying the T2 rule. The distinct sensitivity requires two different retained individuals in each group. Limit inference to the original cohort and report the number of usable draws. These exploratory synthetic and aggregate checks cannot establish tumour histology, within-cell expression accuracy or clinical cutoffs.
