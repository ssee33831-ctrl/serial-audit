# Two-visit cervical expression audit

The main replay starts with the processed releases, not sequencing reads. Use new local directories for every run. The workbook and processed data retain their own terms. Keep individual estimates, RDS objects, linkage files, local reports and all downloaded matrices outside the repository.

## Independent R library

We used R 4.5.2 x64 (Windows, UCRT), the default BLAS and LAPACK, GCC 13.3.0 and an isolated project library plus the R installation library. The upstream [InstaPrism source](https://github.com/humengying0907/InstaPrism/tree/7d3b57cde9342c5eac7282f4c2d8bff09f21e693) is GPL-3. The build retained the upstream DESCRIPTION, including caret. Biobase is needed by the namespace. No package source or binary is redistributed here.

Use a shell with a compatible R build toolchain on PATH. For example in PowerShell, starting in the directory containing refit_ip.R, select an empty library outside the code tree.

    New-Item -ItemType Directory -Path ../ip_library
    $env:R_LIBS_USER = (Resolve-Path ../ip_library).Path
    $env:R_LIBS_SITE = 'NULL'
    $env:R_LIBS = ''
    Rscript --vanilla -e ".libPaths()"
    python -B pinned_source.py ../InstaPrism
    python -B pinned_source.py ../InstaPrism --verify-only

Provision dplyr, tidyr, Matrix, caret, NMF, pheatmap, abind, pbapply, Rcpp, RcppArmadillo, Biobase and their transitive dependencies in that library. Use CRAN and Bioconductor or a compatible package snapshot. R_lock.tsv specifies the installed versions, including base and recommended packages. For the reported run, existing compatible dependencies were copied into the private library and eight additional CRAN binaries were installed there. Loading emitted four R 4.5.3 build notices and three S7 class-registration warnings. The comparator passed numerical checks against the earlier run. With a different installation, inspect all warnings and check the numerical outputs.

    R CMD INSTALL --preclean --library="$env:R_LIBS_USER" ../InstaPrism
    Rscript --vanilla check_env.R R_lock.tsv

The last command deliberately fails for version drift or a third library. The pinned download checks 29 SHA-256 digests for build inputs, excluding example data and vignettes. An exact dependency snapshot is not embedded. There is no attempt to install over a global user library.

## Study analysis

Use the two feature maps bulk_genes.tsv and atlas_genes.tsv distributed with the companion study materials, alongside fan_inputs.py. The [ScienceDB release](https://doi.org/10.57760/sciencedb.11624) and [supplementary workbook](https://doi.org/10.1038/s41588-023-01570-0) are required. Use Python with h5py, openpyxl, pandas, NumPy, SciPy and threadpoolctl for the preparation step. AUDIT is the directory containing naci.py, solver.py and serial_audit.py. On the repository source tree use a dot. In Additional file 3, from mapping use ../audit. Substitute real paths for names in capitals. Do not run Python with optimisations that disable assertions.

    python -B fan_inputs.py BULK WORKBOOK FULL --atlas ATLAS --solver-dir AUDIT
    Rscript --vanilla refit_ip.R FULL
    python -B AUDIT/naci.py FULL NEW_RESULTS
    python -B AUDIT/g_coverage.py NEW_RESULTS/g_coverage.tsv
    python -B fan_inputs.py BULK WORKBOOK REDUCED --atlas ATLAS --solver-dir AUDIT --omit-residual
    Rscript --vanilla refit_ip.R REDUCED --omit-residual
    python -B sensitivity.py AUDIT FULL REDUCED NEW_DIAGNOSTICS

The reduced reference omits 23 mappings. Use this run only for the sensitivity script. The standard NACI analysis requires a full fit. The scripts test the two initial fits, allocation identity and log-scale expression. They do not run reference updating.

## Comparison with a trusted prior run

    Rscript --vanilla compare_fits.R PRIOR FULL NEW_CHECK
    python -B compare_tables.py PRIOR_RESULTS NEW_RESULTS comparison.tsv

The first command accepts two complete runs with their inputs, per-visit scores, compressed expression matrices and trusted fitted RDS objects. The optional PRIOR run must be obtained independently. No historical fit is needed for the main workflow. The comparison requires the same visit keys, labels and order and aligns unique gene names before subtraction. For the exact-input experiment, copy only the four input matrices and metadata files (ref, naci, recon, naci_meta) to another empty run under inputs, run refit_ip.R there, then compare to PRIOR. The comparison never uses archived scores in fitting. It produces a private specimen-level report and an aggregate agreement table. The second command compares all ten summary tables by row keys and column, including missingness. Use the companion results directory to compare a new run to the study release.

The scaled discrepancy is the absolute difference divided by the larger of one and the absolute reference value. The code reports unscaled maxima as well. Thresholds for numerical checks are computational tolerances, not statistical equivalence margins. Successful replay establishes agreement for the specified data and implementation. It does not validate any clinical cutoff.
