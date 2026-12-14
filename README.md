# serial-audit (`serial_audit.py`)

**Separating expression scaling from sample selection in serial cancer biopsies**

`serial-audit` (`serial_audit.py`) is an MIT-licensed, platform-independent Python tool that separates compositional expression rescaling from post-treatment sample selection when comparing paired baseline (`T1`) and on-treatment (`T2`) biopsies stratified by subsequent clinical outcome (such as pathological complete response, `pCR`).

## Overview

In window-of-opportunity and neoadjuvant oncology trials, therapy-induced tumour clearance selectively lowers follow-up tumour purity among responders. Because longitudinal analyses require matched pairs, excluding a low-purity `T2` biopsy simultaneously removes that patient's `T1` pretreatment specimen, shifting the baseline comparison and conflating compositional rescaling with subset attrition.

`serial_audit.py` implements a two-stage paired audit:
1. **Stage 1 (Fixed-patient scaling audit):** Holds the evaluable patient pairs fixed (`All`) and compares unstandardised (`log2` mean differences, 95% Welch CIs) and standardised (`Hedges' g`) group contrasts across whole-biopsy abundance (`Tissue`), reference-denominated expression (`Relative = Tissue - epi`), the reference series itself (`Reference`), and an optional deconvolved tumour-compartment reconstruction (`Reconstructed`), reporting within-patient scale shifts relative to whole tissue.
2. **Stage 2 (Fixed-scale follow-up selection audit):** Holds each expression scale fixed while applying user-specified `T2` composition thresholds across both visits, tallying outcome-stratified exclusions (`pCR` minus `non-pCR` exclusion difference with 95% Newcombe CIs), recalculating `T1`, `T2`, and paired-change (`T2 - T1`) contrasts in the retained pairs, partitioning the paired-change selection displacement (`selection_change = selection_T2 - selection_T1`), and withholding two-group contrasts whenever filtering leaves fewer than two observations in either outcome arm.
3. **Optional small-sample non-parametric module (`--exact-permutation`):** Computes exact two-sided permutation *P* values on mean differences whenever $\binom{N}{n_1} \le 50,000$ (with automatic fixed-seed Monte Carlo permutation fallback above `--max-exact`) alongside **Hodges-Lehmann** pairwise median location shifts and exact Mann-Whitney *U* rank-inversion 95% confidence intervals.

## Requirements & Installation

- **Operating system:** Platform independent (Linux, macOS, Windows)
- **Python:** 3.10+ (tested on Python 3.12)
- **Dependencies:** `numpy`, `pandas`, `scipy` (and `statsmodels`, `R 4.5.2` + `InstaPrism 0.1.6` for optional companion study scripts in `study/`)

Install locally in editable or standard mode:

```bash
pip install .
```

Or run `serial_audit.py` directly without installation.

## Quickstart & Verification

Run the unit test suite (`11` regression and edge-case tests on synthetic paired data):

```bash
python -B test_audit.py
```

Execute the standalone audit on the bundled synthetic dataset:

```bash
python -B serial_audit.py synthetic.tsv DEMO trial.tsv --thresholds 0.1 0.15 0.2 0.25 0.3
```

Include exact two-sided permutation tests and Hodges-Lehmann location shifts:

```bash
python -B serial_audit.py synthetic.tsv DEMO trial_perm.tsv --thresholds 0.1 0.15 0.2 0.25 0.3 --exact-permutation
```

## Input Table Schema

Input is a tab-separated (`.tsv`) file with two rows per patient (`T1` and `T2`) and the following columns:

| Column | Description |
|---|---|
| `case` | De-identified participant key linking `T1` and `T2` |
| `time` | Visit identifier (`T1` for baseline, `T2` for follow-up) |
| `non_pCR` | Binary clinical outcome (`1` for `non-pCR` / non-responder; `0` for `pCR` / responder) |
| `tech_ok` | Optional technical quality flag (`1` = usable, `0` = technical assay failure; defaults to `1`) |
| `score` | Continuous composition / tumour-content score evaluated against `--thresholds` at `T2` |
| `epi` | Log-scale epithelial reference summary (e.g., `Epi9`) subtracted to form `Relative` |
| `Tissue_<MARKER>` | Whole-biopsy log-scale expression for target `<MARKER>` |
| `Reconstructed_<MARKER>` | Optional deconvolved tumour-compartment log-scale expression for `<MARKER>` |

## Companion Study Scripts (`study/`)

The `study/` subdirectory contains the reference-based marker-mass-corrected deconvolution solver (`solver.py`), reference builder (`atlas.py`), `InstaPrism` wrapper (`fit.R`), donor-resampling refitter (`refit.py`), paired bootstrap contrast scripts (`paired.py`, `crossed.py`), and input checksum verifier (`prepare_naci.py`, `Input_hashes.tsv`) for reproducing all empirical analyses from the cited public repositories (Science Data Bank `11624`, `TCGA-CESC`, GEO `GSE297041`, `GSE297038`, `GSE303300`, `GSE26511`, `GSE70035`, `GSE208654`, PRIDE `PXD055203`, and ArrayExpress `E-MTAB-12305`).

## License

Released under the OSI-approved **MIT License** (see `LICENSE`). Third-party public clinical and molecular datasets remain governed by their respective repository terms (including `CC BY-NC 4.0` for Science Data Bank collection `11624`).
