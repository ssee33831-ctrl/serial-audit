# Reconstruct the paired NACI analyses

Use the study workflow for the 21 patients with paired baseline and follow-up biopsies. Five patients had a pathological complete response (pCR) and 16 did not. For an independent cohort, use the [general audit](../README.md). The study scripts expect the original sample order. They keep the two visits together and compare non-pCR minus pCR.

## Choose a starting point

| Available material | First step | What you can check |
|---|---|---|
| The public archives alone | Follow the demonstration in the parent README | Synthetic audit and aggregate arithmetic |
| Processed source files and two local feature mappings | `prepare_naci.py` | Rebuild the reference, study scores, reconstructed expression and input tables |
| Four prepared study inputs as specified in [inputs.md](inputs.md) | `fit.R` | Fit both InstaPrism settings and compare the 15 genes across scales |
| A compatible local `scores.tsv` and `inputs/naci.tsv.gz` | `crossed.py` | Repeat the post hoc CEACAM6 comparison with fixed inputs |

The public archives exclude patient records, visit keys, gene crosswalks, expression matrices and fitted objects. The scripts cover selected analyses and are released under the MIT License (`../LICENSE`). Ancillary comparisons used additional source workbooks, annotations and curation. Keep all input and working directories private.

## Paths and commands

Unpack the software as `Reproduction/`. Place the source directory `INPUT/` beside it and reserve a fresh sibling directory `WORK/` for outputs. Start in `Reproduction/study/`, which contains this README. The relative paths below assume that layout. Replace both paths consistently if the files are elsewhere. Quote paths containing spaces. Keep Python assertions enabled.

    python -B prepare_naci.py ../../INPUT ../../WORK
    Rscript --vanilla fit.R ../../WORK/InstaPrism_Expression/inputs ../../WORK/InstaPrism_Expression
    python -B paired.py ../../WORK
    python -B crossed.py ../../WORK ../../WORK/Crossed.tsv

Use Python 3.12 with the packages in `../requirements.txt`. The preparation step uses the optional Python dependencies. For the R step, the study used R 4.5.2 and [InstaPrism 0.1.6](https://github.com/humengying0907/InstaPrism) with its dependencies. The study installation adjusted dependency declarations and kept the R and C++ algorithms unchanged. Append a local R library path as the third argument to `fit.R` if needed. See [Hu and Chikina, Bioinformatics](https://doi.org/10.1093/bioinformatics/btae440) and [inputs.md](inputs.md) for the implementation and fit settings.

The first command creates `WORK/InstaPrism_Expression/inputs/` and requires that subdirectory to be absent. The second and third commands can replace previous results in `WORK`. Use a new workspace for each run. The final command requires a new output filename under an existing directory. Both Python analysis commands take **the WORK directory itself** as their first argument.

## Prepare the five source files

Keep the following files directly under `INPUT/`. Obtain the three processed releases under their original terms. The script checks each file against [Input_hashes.tsv](Input_hashes.tsv) before reading it. A mismatch stops preparation. Check the release and filename before continuing.

| File | Source or required fields |
|---|---|
| `Fan_mRNA.h5ad` and `all_scRNAseq.h5ad` | [Sun and Fan, Science Data Bank collection 11624](https://doi.org/10.57760/sciencedb.11624), listed under CC BY-NC 4.0 in the source record |
| `Fan_Supplementary_Tables.xlsx` | Local filename for the unchanged workbook `41588_2023_1570_MOESM3_ESM.xlsx` from [Fan et al., Nature Genetics](https://doi.org/10.1038/s41588-023-01570-0). Table S11 links response and paired visits within this study. |
| `bulk_genes.tsv` | Local tab-separated file with `source_feature_id` and `gene`. The first field is the unique variable name in the processed mRNA file. The study map linked 19,735 eligible features to 19,735 symbols. |
| `atlas_genes.tsv` | Local tab-separated file with `feature_position` and `gene`. Use consecutive one-based positions in the original variable order. The study mapped 29,225 features to 29,184 symbols. |

Use the same gene vocabulary in both mappings. Document the dictionary release and ambiguous aliases. The code sums bulk features within each symbol before normalisation and reverses the atlas log transform before averaging. Matching the numbers of genes cannot establish that aliases were resolved identically. Treat an independently harmonised run as a sensitivity analysis unless the assignments have been checked against the original mappings. The source accessions do not independently specify those mappings.

Preparation writes `naci_meta.tsv`, `naci.tsv.gz`, `ref.tsv.gz` and `recon.tsv.gz` into the input subdirectory. If you already have these four local files, check the dimensions, scales and ordering in [inputs.md](inputs.md) before starting with R. The optional archival comparator `naci_scores.tsv` is separate from the output `scores.tsv`. If the comparator is absent, `max_theta_error` in `FitQA.tsv` is undefined.

## Locate the results

Compare the following outputs with files of the same name under `S10_Reconstruction/` in `Supplementary_Tables.zip`. Small numerical differences can arise from rounding and software versions.

| Output under WORK | Content |
|---|---|
| `InstaPrism_Expression/FitQA.tsv` | Fit and allocation checks for the default and unfiltered models |
| `Paired_Contrasts/` | `Coverage.tsv`, `Contrasts.tsv`, `LinkedShifts.tsv` and `LOO_ranges.tsv` |
| `Selection_Decomposition/Selection.tsv` | Whole-biopsy contrasts and selection shifts for 15 genes at five T2 cutoffs |
| `Crossed.tsv` | Nine terms for each of two T2 scores at a cutoff of 0.10 |

Keep `LOO_internal.tsv`, fitted objects, matrices, metadata and scores local. The separate `ClusterSensitivity.tsv` table summarises alternative assignments for cluster 24 in the GSE297041 benchmark. Reproducing those estimates requires the cell-level study data, source-study annotations and fixed predictions.

## Read the CEACAM6 comparison

`crossed.py` reads `WORK/InstaPrism_Expression/scores.tsv` and `WORK/InstaPrism_Expression/inputs/naci.tsv.gz`. The score file must contain `id`, `case`, `time`, `non_pCR`, `project` and `IP_default`. Match matrix columns to the 42 unique specimen codes in the same order. Include 21 T1 rows followed by the corresponding 21 T2 rows. The matrix must contain CEACAM6 and the nine reference genes listed in `paired.py`. This step imports `paired.py` for definitions and draws. It can run directly from those two input files without fitting a model.

For each patient the script calculates change from T1 to T2. It then compares mean changes between response groups. `project` denotes the study score and `IP_default` the default InstaPrism score. Each score selects patients by T2 alone. The tissue measurements used to calculate expression stay the same under both rules.

* `all_` uses all 21 pairs. `retained_` uses both visits of patients whose T2 score is at least 0.10. `selection_` subtracts the all-pair estimate from the retained estimate.
* `tissue` uses log2(1 + whole-biopsy abundance). `relative` subtracts the mean of the nine epithelial log values at each visit. `scale` subtracts the tissue contrast from the relative contrast.
* Under the study score, 14 patients without pCR and three with pCR remain. Selection shifts the tissue contrast by −1.299 and the relative contrast by −0.575. Their difference, `selection_scale`, is +0.725 using the unrounded estimates (conditional 95% interval −0.302 to +1.482). With the default InstaPrism score, 15 and three remain, respectively.

The script draws 10,000 linked patient samples with replacement within response groups (seed 20261213). It reapplies each rule to every draw. At least two retained observations per group are required, and repeated copies of a patient count. For each score, 9,163 draws qualify and 837 do not. **Every interval in Crossed.tsv, including the all-pair rows, uses the qualifying draws for that score.** The point estimates use the observed cohort. The 2.5th and 97.5th percentiles condition on estimable selection, fixed measurements and fixed scores. They exclude variation from rebuilding the reference or refitting the models. `Selection.tsv` separately reports a sensitivity analysis requiring two distinct retained patients per group for the study rule.
