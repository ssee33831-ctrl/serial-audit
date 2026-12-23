"""Build a known-exclusion audit from two measured specimen matrices or AnnData."""
import numpy as np
import pandas as pd

from .matrix import check
from .records import Audit, _labels
from .visits import MEASURED_RULE, key, parse_visit_log


def _prepare(visit_log, options):
    if isinstance(visit_log, dict):
        check(not options, "Select the region, analysis and labels when parsing the log.")
        log = visit_log
    else:
        log = parse_visit_log(visit_log, **options)
    check(log.get("budget_rule") == MEASURED_RULE,
          "Provide a visit log with matrix_available separate from assay_status.")
    p = log["patients"].set_index("id")
    _labels(p.index, "patients")
    check(p.measurable_pair.notna().all(),
          "Resolve unknown pair availability before defining the complete measured set.")
    measured = p.loc[p.measurable_pair.eq(1)]
    check(len(measured) > 0 and measured[["high", "budget_failed"]].notna().all().all(),
          "Every measured pair requires a known response and budget decision.")
    visits = log["visits"].set_index(["id", "visit"])
    check(visits.index.is_unique, "Duplicate patient and visit.")
    links = []
    for visit in log["visit_labels"]:
        selected = visits.xs(visit, level="visit").loc[measured.index]
        check(selected.matrix_available.eq(1).fillna(False).all(),
              "The measured set disagrees with visit availability.")
        specimens = pd.Index([key(x) for x in selected.local_specimen_code])
        _labels(specimens, "specimens")
        links.append(specimens)
    return log, measured, links


def _assemble(matrices, log, measured, links, strata):
    aligned = []
    for frame, specimens in zip(matrices, links):
        check(isinstance(frame, pd.DataFrame), "Supply two specimen-indexed DataFrames.")
        _labels(frame.index, "specimens")
        _labels(frame.columns, "features")
        check(set(frame.index) == set(specimens),
              "Provide all and only measured pairs, including measured exclusions.")
        aligned.append(frame.loc[specimens].to_numpy(dtype=float, copy=True))
    check(matrices[0].columns.equals(matrices[1].columns),
          "The feature labels and order must match across visits.")
    check(all(np.isfinite(x).all() for x in aligned), "Finite measurements are required.")
    changes = pd.DataFrame(aligned[1] - aligned[0],
                           index=measured.index.copy(), columns=matrices[0].columns.copy())
    check(strata is None or isinstance(strata, pd.Series),
          "Supply strata as a Series indexed by the measured patients.")
    model = Audit(changes, measured.high, measured.budget_failed, strata)
    groups = []
    for h in (0, 1):
        sub = measured.loc[measured.high.eq(h)]
        excluded = int(sub.budget_failed.sum())
        groups.append(dict(high=h, measured=len(sub), retained=len(sub)-excluded,
                           qc_failures=int(sub.assay_pass_pair.eq(0).sum()), excluded=excluded))
    return dict(audit=model, paired_patients=len(changes), excluded=model.k,
                retained=len(changes)-model.k, group_counts=pd.DataFrame(groups),
                stage_table=log["stage_table"].copy(), score_checked=False)


def audit_from_visits(t1, t2, visit_log, *, strata=None, **log_options):
    """T1 and T2 are specimen-indexed DataFrames for all complete measured pairs.

    The parser supplies the specimen-to-patient links and outcome labels.
    The optional stratum Series follows the parser's measured patient order.
    Both measured adapters require explicit matrix_available flags and treat
    measured QC failures and later analysis exclusions as excluded pairs.
    """
    log, measured, links = _prepare(visit_log, log_options)
    return _assemble((t1, t2), log, measured, links, strata)


def audit_from_measured_anndata(adata, visit_log, *, patient_col="patient_id",
                                visit_col="visit", response_col="response", score_col=None,
                                layer=None, strata=None, **log_options):
    """Link a normalized AnnData matrix to the same fixed-exclusion rule.

    If requested, compare T2 scores exactly. They never determine exclusions here.
    """
    log, measured, links = _prepare(visit_log, log_options)
    obs = adata.obs
    cols = [patient_col, visit_col, response_col]
    if score_col is not None:
        cols.append(score_col)
    check(isinstance(obs, pd.DataFrame) and obs.columns.is_unique and
          len(set(cols)) == len(cols) and set(cols) <= set(obs.columns),
          "Require distinct patient, visit, response and any requested score columns.")
    _labels(obs.index, "specimens")
    features = pd.Index(adata.var_names)
    _labels(features, "features")
    check(set(obs.index) == set(links[0]).union(links[1]),
          "Provide all and only specimens in complete measured pairs.")
    matrix = adata.X if layer is None else adata.layers[layer]
    if hasattr(matrix, "toarray"):
        matrix = matrix.toarray()
    matrix = np.asarray(matrix, dtype=float)
    check(matrix.shape == (len(obs), len(features)), "Matrix dimensions disagree with metadata.")
    expr = pd.DataFrame(matrix, index=obs.index, columns=features)
    frames = []
    for i, (visit, specimens) in enumerate(zip(log["visit_labels"], links)):
        rows = obs.loc[specimens]
        check(rows[patient_col].map(key).tolist() == list(measured.index)
              and rows[visit_col].map(key).tolist() == [visit] * len(rows),
              "Patient or visit disagrees with the specimen link.")
        check(rows[response_col].map(key).tolist() == measured.response_group.tolist(),
              "Outcome missing or inconsistent with the visit log.")
        if i == 1 and score_col is not None:
            score = pd.to_numeric(rows[score_col], errors="raise").to_numpy(float)
            check(np.isfinite(score).all() and np.array_equal(score, measured.score.to_numpy(float)),
                  "Finite T2 scores must agree exactly.")
        frames.append(expr.loc[specimens])
    result = _assemble(frames, log, measured, links, strata)
    result["score_checked"] = score_col is not None
    return result
