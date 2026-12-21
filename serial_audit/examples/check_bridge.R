# Run from a copied examples directory in a clean workspace.
source("r_bridge.R")
suppressPackageStartupMessages(library(SummarizedExperiment))
x <- read.delim("samples.tsv", row.names = 1, check.names = FALSE)
refs <- c("EPCAM", "KRT8", "KRT18", "KRT19")
targets <- c("X", "Y", "Z")
se <- SummarizedExperiment(assays = list(logcounts = t(as.matrix(x[, c(targets, refs)]))),
                           colData = x[, c("patient_id", "visit", "response", "score")])
# Reject absent scores, inconsistent visits and a comma-delimited reference string.
must_fail <- function(expr) {
  caught <- inherits(try(force(expr), silent = TRUE), "try-error")
  if (!caught) stop("An invalid input was accepted.")
}
must_fail(export_se_for_serial_audit(se, "invalid", score_col = "absent"))
bad <- se
bad$response[1] <- "pCR"
must_fail(export_se_for_serial_audit(bad, "invalid"))
bad <- se
bad$score[ncol(se)] <- Inf
must_fail(export_se_for_serial_audit(bad, "invalid"))
bad <- se
bad$patient_id[2] <- bad$patient_id[1]
must_fail(export_se_for_serial_audit(bad, "invalid"))
must_fail(run_serial_audit_matrix("invalid", "invalid", paste(refs, collapse = ",")))
e <- export_se_for_serial_audit(se, "r input")
result <- run_serial_audit_matrix("r input", "r output", refs)
# Derive the paired cells independently from the original R object.
cd <- as.data.frame(colData(se))
b <- which(cd$visit == "T1")
f0 <- which(cd$visit == "T2")
f <- f0[match(cd$patient_id[b], cd$patient_id[f0])]
M <- assay(se)[, f] - assay(se)[, b]
L <- sweep(M[targets, ], 2, colMeans(M[refs, ]))
high <- cd$response[b] == "pCR"
keep <- rank(cd$score[f]) > 2
contrast <- function(y, k = rep(TRUE, length(high)))
  rowMeans(y[, k & !high]) - rowMeans(y[, k & high])
T <- M[targets, ]
truth <- cbind(A = contrast(T), B = contrast(L), C = contrast(T, keep), D = contrast(L, keep))
p <- subset(result$features, population == "common" & visit == "paired")
g <- subset(result$flow, stage == "common_retained")
known <- read.delim("expected_cells.tsv", row.names = 1, check.names = FALSE)
stopifnot(nrow(p) == 3L, identical(p$feature, targets), sum(keep) == 8L,
          nrow(g) == 1L, g$low == 4L, g$high == 4L, g$total == 8L,
          max(abs(truth - as.matrix(known))) < 1e-11,
          max(abs(truth - as.matrix(p[, colnames(truth)]))) < 1e-11)
# Evaluate all ten-choose-eight retained sets directly on the tissue scale.
delta <- combn(seq_along(keep), 8, FUN = function(idx) {
  k <- seq_along(keep) %in% idx
  c(mean((contrast(T, k) - truth[, "A"])^2), sum(k & high))
})
ref <- subset(result$reference, population == "common" & visit == "paired" & scale == "whole")
stopifnot(nrow(ref) == 1L,
          abs(ref$R_unstratified - sqrt(mean(delta[1, ]))) < 1e-11,
          abs(ref$R_matched - sqrt(mean(delta[1, delta[2, ] == 4]))) < 1e-11)
cat(R.version.string, "\nSummarizedExperiment", as.character(packageVersion("SummarizedExperiment")), "\n")
cat("PASS: 5 failure probes, 4 references, 3 targets, 10 measured, 8 retained, 12 cells and both deletion references.\n")
print(p[, c("feature", "A", "B", "C", "D")], row.names = FALSE)
