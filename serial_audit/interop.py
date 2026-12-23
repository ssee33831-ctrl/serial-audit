"""Adapters for measured, preprocessed, patient-level matrices."""
import numpy as np
import pandas as pd
from scipy import stats

from .records import Audit, TOL, binary
from .budget import Budget
from .matrix import audit, check, choose
from .visits import key, parse_visit_log


def _check_log(log, meta, keep, sample_keys, labels, high, low):
    check(tuple(log["visit_labels"]) == labels, "Log visit labels disagree with the matrix.")
    patients = log["patients"].set_index("id")
    check(patients.measurable_pair.notna().all(),
          "Resolve unknown pair availability before score ranking.")
    measured = patients.loc[patients.measurable_pair == 1]
    if "assay_pass_pair" in measured:
        check(measured.assay_pass_pair.eq(1).fillna(False).all(),
              "Score ranking requires known QC passes for every measured pair. "
              "For recorded QC exclusions use audit_from_measured_anndata.")
    check(measured.index.is_unique and set(measured.index) == set(meta.index),
          "Provide every measured pair in the log, including measured exclusions, exactly once.")
    measured = measured.loc[meta.index]
    expected = np.where(meta.high == 1, high, low)
    check((measured.response_group.to_numpy() == expected).all()
          and measured.high.notna().all() and np.array_equal(measured.high.to_numpy(int), meta.high),
          "Log outcome missing or inconsistent with expression data.")
    check(np.array_equal(measured.score.to_numpy(float), meta.score),
          "T2 scores are missing or differ between the log and matrix.")
    check(measured.retained.notna().all() and np.array_equal(measured.retained.to_numpy(bool), keep),
          "The log and the specified rule disagree on retention or retention is unknown.")
    visits = log["visits"].set_index(["id", "visit"])
    for label, specimens in zip(labels, sample_keys):
        keys = pd.MultiIndex.from_arrays([meta.index, [label] * len(meta)])
        check(np.array_equal(visits.loc[keys, "local_specimen_code"].astype(str), specimens),
              "Patient/visit does not match the expected specimen.")


def audit_from_anndata(adata, patient_col="patient_id", visit_col="visit",
                       response_col="response", baseline_visit="T1", followup_visit="T2",
                       high_response="pCR", score_col="score", reference_genes=None,
                       exclude_lowest_fraction=0.20, layer=None, *, low_response="non-pCR",
                       tie_col=None, visit_log=None, region=None, analysis_name=None):
    """Audit two visits with one sample per patient and visit.

    Each observation name is a specimen code. Use normalized log expression.
    When supplied, a log must match the specimens, measured set, outcomes,
    follow-up scores and retained set. Do not include unmeasured visits in X.
    For measured QC exclusions use audit_from_measured_anndata instead.
    """
    obs = adata.obs.copy()
    labels = key(baseline_visit), key(followup_visit)
    high, low = key(high_response), key(low_response)
    check(labels[0] != labels[1] and low != high, "Visit and response labels must be distinct.")
    cols = [patient_col, visit_col, response_col, score_col]
    if tie_col is not None:
        cols.append(tie_col)
    check(len(set(cols)) == len(cols) and obs.columns.is_unique and set(cols) <= set(obs.columns),
          "Require distinct patient, visit, response, score and any requested tie columns.")
    specimens = pd.Index([key(v) for v in obs.index])
    genes = pd.Index([key(v) for v in adata.var_names])
    check(genes.is_unique and specimens.is_unique, "Duplicate specimen or feature.")
    pid = obs[patient_col].map(key).astype(str)
    visit = obs[visit_col].map(key).astype(str)
    keys = pd.MultiIndex.from_arrays([pid, visit])
    check(not obs[[patient_col, visit_col]].isna().any().any()
          and set(visit) == set(labels) and keys.is_unique,
          "Require exactly the two selected visits and a single sample per patient and visit.")
    obs.index = keys
    mat = adata.layers[layer] if layer is not None else adata.X
    if hasattr(mat, "toarray"):
        mat = mat.toarray()
    mat = np.asarray(mat, dtype=float)
    check(mat.shape == (len(obs), len(genes)) and np.isfinite(mat).all(),
          "Finite normalized expression must align with specimens and features.")
    expr = pd.DataFrame(mat, index=keys, columns=genes)
    base, follow = [obs.xs(v, level=1) for v in labels]
    check(set(base.index) == set(follow.index), "Baseline and follow-up patients differ.")
    ids = base.index
    follow = follow.loc[ids]
    response = follow[response_col]
    check(response.isin([low, high]).all() and (base[response_col].isin([low, high])).all()
          and np.array_equal(response.to_numpy(), base[response_col].to_numpy()),
          "Require two recognized, concordant response labels at both visits.")
    meta = pd.DataFrame(dict(high=response.eq(high).astype(int),
                             score=pd.to_numeric(follow[score_col], errors="raise")), index=ids)
    ties = "error"
    if tie_col is not None:
        meta["tie"] = pd.to_numeric(follow[tie_col], errors="raise")
        ties = "secondary"
    check(np.isfinite(meta.to_numpy(dtype=float)).all(), "Finite T2 scores required.")
    tie = meta["tie"].to_numpy(float) if tie_col is not None else np.zeros(len(ids))
    keep, _, _ = choose(meta.score.to_numpy(float), tie, ids, np.ones(len(ids), bool),
                        fraction=exclude_lowest_fraction, ties=ties)
    check(min(int((keep & (meta.high == i)).sum()) for i in (0, 1)) >= 2,
          "Fewer than two retained patients in a response group.")
    if visit_log is not None:
        if isinstance(visit_log, dict):
            log = visit_log
            for name, v in (("region", region), ("analysis_name", analysis_name)):
                check(v is None or log[name] == v, "Conflicting preselected log scope.")
        else:
            log = parse_visit_log(visit_log, *labels, high, analysis_name,
                                  low_response_group=low, region=region)
        links = pd.Series(specimens, index=keys)
        _check_log(log, meta, keep, [links.xs(v, level=1).loc[ids] for v in labels],
                   labels, high, low)
    elif region is not None or analysis_name is not None:
        raise ValueError("Region and analysis name refer to a visit log.")
    t1, t2 = [expr.xs(v, level=1).loc[ids] for v in labels]
    refs = list(reference_genes) if reference_genes is not None else []
    check(not isinstance(reference_genes, str), "Supply a list of separate reference labels.")
    flow, detail, refs_table = audit(meta, t1, t2, refs=refs,
                                     fraction=exclude_lowest_fraction, ties=ties)
    paired = (detail.population == "common") & (detail.visit == "paired")
    names = dict(A="A_all_tissue", B="B_all_relative", C="C_retained_tissue",
                 D="D_retained_relative", selection="selection_shift", scaling="scale_shift",
                 interaction="interaction", total="total_displacement")
    cells = detail.loc[paired].set_index("feature")[list(names)].rename(columns=names)
    benchmarks = refs_table.loc[(refs_table.visit == "paired")
                                & (refs_table.population == "common")].set_index("scale")
    result = dict(paired_patients=len(ids), excluded=int((~keep).sum()),
                  flow=flow, four_cell_decomposition=cells,
                  tissue_benchmark=benchmarks.loc["whole"].to_dict(),
                  alternate_benchmark=benchmarks.loc["alternate"].to_dict(),
                  log_checked=visit_log is not None)
    if visit_log is not None:
        result["stage_table"] = log["stage_table"].copy()
    return result


def verify_statistical_targets(changes_df, high_response, failed_flag, strata=None,
                               delta_floor=0.25, hedges_g_floor=None, welch_p_max=None,
                               fdr_max=None, budgets=(5, 10, 15), max_sets=200000):
    """Screen the observed list, then bound sign and unstandardized effect only."""
    x = pd.DataFrame(changes_df)
    check(x.index.is_unique and x.columns.is_unique, "Duplicate patient or feature.")
    for series in (high_response, failed_flag, strata):
        if isinstance(series, pd.Series):
            check(series.index.equals(x.index), "Align all series to the same patient index.")
    h, f = binary(high_response), binary(failed_flag)
    if strata is not None and not isinstance(strata, (str, bytes)):
        strata = list(strata)
    # The labelled input vectors have been checked against x above. The
    # solver operates on their positional arrays, including after screening.
    base = Audit(x.to_numpy(), h, f, strata)
    mask = base.target(delta_floor)
    if hedges_g_floor is not None or welch_p_max is not None or fdr_max is not None:
        y = x.to_numpy(float)
        a, b = y[~h & ~f], y[h & ~f]
        # A zero within-group variance in both groups makes g and
        # Welch's test undefined, even if their means differ.
        varying = (np.ptp(a, axis=0) > 0) | (np.ptp(b, axis=0) > 0)
        mask &= varying
        if hedges_g_floor is not None:
            check(0 <= hedges_g_floor < np.inf, "Invalid standardized effect floor.")
            df = len(a) + len(b) - 2
            pooled = np.sqrt(((len(a)-1)*a.var(0, ddof=1)+(len(b)-1)*b.var(0, ddof=1))/df)
            g = np.divide(base.value * (1-3/(4*df-1)), pooled,
                          out=np.full_like(pooled, np.nan), where=pooled > 0)
            mask &= np.abs(g) >= hedges_g_floor
        if welch_p_max is not None or fdr_max is not None:
            p = np.ones(y.shape[1])
            if varying.any():
                p[varying] = stats.ttest_ind(a[:, varying], b[:, varying], equal_var=False).pvalue
            p[~np.isfinite(p)] = 1.
            if welch_p_max is not None:
                check(0 <= welch_p_max <= 1, "Invalid Welch cutoff.")
                mask &= p < welch_p_max
            if fdr_max is not None:
                check(0 <= fdr_max <= 1, "Invalid BH cutoff.")
                mask &= stats.false_discovery_control(p, method="bh") < fdr_max
    names = list(x.columns[mask])
    out = dict(targets=len(names), feature_names=names, k_excluded=base.k, verified_by_budget={})
    if not names:
        return out
    solver = Budget(Audit(x.loc[:, mask].to_numpy(), h, f, strata), delta_floor)
    for b in sorted({0, base.k, *budgets}):
        if b <= base.k:
            rec, _ = solver.solve(b, max_sets=max_sets, max_alloc=512)
            out["verified_by_budget"][int(b)] = {k: rec[k] for k in
                                                 ("lower", "upper", "optimal", "unresolved")}
    return out
