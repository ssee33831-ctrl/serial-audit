# Local bridge for normalized log expression. Each column is one specimen.
export_se_for_serial_audit <- function(
    se, out_dir, assay_name = "logcounts", patient_col = "patient_id",
    visit_col = "visit", response_col = "response", score_col = "score",
    baseline_visit = "T1", followup_visit = "T2",
    high_response = "pCR", low_response = "non-pCR") {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
    stop("SummarizedExperiment is required for export.")
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  mat <- as.matrix(SummarizedExperiment::assay(se, assay_name))
  # TSV fields are written unquoted. Reject ambiguous labels before export.
  check_key <- function(x) {
    if (!length(x) || anyNA(x) || any(trimws(x) != x) ||
        any(tolower(x) %in% c("", "unknown", "na", "n/a", "none", "nan")) ||
        any(grepl("[\t\r\n\"]", x))) stop("Invalid label or key.")
  }
  fields <- c(patient_col, visit_col, response_col, score_col)
  if (anyDuplicated(names(cd)) || anyDuplicated(fields) || !all(fields %in% names(cd)))
    stop("Require patient, visit, response and explicit score fields.")
  ids <- as.character(cd[[patient_col]])
  visits <- as.character(cd[[visit_col]])
  outcomes <- as.character(cd[[response_col]])
  for (x in list(ids, visits, colnames(mat), rownames(mat), high_response, low_response))
    check_key(x)
  if (!is.numeric(mat) || any(!is.finite(mat)) || anyDuplicated(rownames(mat)) ||
      anyDuplicated(colnames(mat)) || !identical(colnames(mat), rownames(cd)) ||
      "id" %in% rownames(mat)) stop("Require finite expression and unique aligned names.")
  if (baseline_visit == followup_visit ||
      !setequal(visits, c(baseline_visit, followup_visit)) ||
      anyDuplicated(data.frame(id = ids, visit = visits)))
    stop("Provide one sample at each of the two selected visits.")
  b <- which(visits == baseline_visit)
  f <- which(visits == followup_visit)
  if (!setequal(ids[b], ids[f])) stop("Patient sets differ between visits.")
  f <- f[match(ids[b], ids[f])]
  if (high_response == low_response || !all(outcomes %in% c(low_response, high_response)) ||
      any(outcomes[b] != outcomes[f])) stop("Unknown or inconsistent response.")
  scores <- as.numeric(as.character(cd[[score_col]][f]))
  if (any(!is.finite(scores))) stop("Require finite follow-up scores.")
  meta <- data.frame(id = ids[b], high = as.integer(outcomes[b] == high_response),
                     score = scores, stringsAsFactors = FALSE)
  export_visit <- function(idx)
    data.frame(id = ids[idx], t(mat[, idx, drop = FALSE]), check.names = FALSE)
  tables <- list(meta = meta, t1 = export_visit(b), t2 = export_visit(f))
  if (!dir.create(out_dir, recursive = TRUE, showWarnings = FALSE))
    stop("Provide a new writable export directory.")
  for (name in names(tables)) {
    write.table(tables[[name]], file.path(out_dir, paste0(name, ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
  }
  invisible(tables)
}

run_serial_audit_matrix <- function(input_dir, out_dir, refs = NULL,
                                    python_bin = Sys.getenv("SA_PYTHON", "python")) {
  arg <- c("-I", "-B", "-m", "serial_audit", "decompose",
           "--meta", shQuote(file.path(input_dir, "meta.tsv")),
           "--t1", shQuote(file.path(input_dir, "t1.tsv")),
           "--t2", shQuote(file.path(input_dir, "t2.tsv")),
           "--out", shQuote(out_dir))
  if (length(refs)) {
    if (anyNA(refs) || anyDuplicated(refs) || any(grepl("[,\t\r\n]", refs)))
      stop("Supply separate unique reference labels.")
    arg <- c(arg, "--refs", shQuote(refs))
  }
  status <- system2(python_bin, args = arg)
  if (status != 0L) stop("serial-audit decompose failed with status ", status)
  get_table <- function(name)
    read.delim(file.path(out_dir, paste0(name, ".tsv")), check.names = FALSE,
               stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  list(flow = get_table("flow"), reference = get_table("reference"), features = get_table("features"))
}
