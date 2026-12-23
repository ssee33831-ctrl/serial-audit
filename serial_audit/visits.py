"""Parse local visit logs. Only the aggregate stage table is exported by the CLI."""
from pathlib import Path
import numpy as np
import pandas as pd

from .matrix import read_tsv

VISIT_LOG_COLUMNS = (
    "local_pair_code visit region local_specimen_code site scheduled treatment_arm "
    "material_available pathology_status pathology_metric value unit section_link "
    "assay_batch assay_status analysis_name included score threshold scale "
    "decision_source rule_version relative_study_day_or_cycle reason response_definition "
    "response_group ypT ypN matrix_available"
).split()
VISIT_LOG_REQUIRED = (
    "local_pair_code visit region local_specimen_code scheduled material_available "
    "pathology_status assay_status analysis_name included response_group"
).split()
MEASURED_RULE = "exclude_measured_qc_failures_and_analysis_exclusions"
STAGES = ("material_available", "pathology_status", "assay_status", "included")
FAILURES = ("absent_tissue", "pathology_failure", "assay_or_qc_failure",
            "excluded_with_measured_pair")
UNKNOWN = {"", "unknown", "na", "n/a", "nan", "none", "<na>"}


def missing(value):
    return pd.isna(value) or str(value).strip().lower() in UNKNOWN


def key(value):
    if missing(value) or str(value) != str(value).strip():
        raise ValueError("Keys and visit labels must be nonmissing without outer whitespace.")
    return str(value)


def decision(value):
    """Return 1 (pass), 0 (fail), or None (undetermined or not assessed)."""
    if missing(value):
        return None
    v = str(value).strip().lower()
    if v in {"not_assayed", "not_assessed", "not_applicable", "not_done"}:
        return None
    if v in {"1", "1.0", "true", "yes", "pass", "passed", "included"}:
        return 1
    if v in {"0", "0.0", "false", "no", "fail", "failed", "excluded"}:
        return 0
    raise ValueError("Unrecognized stage status. Use pass, fail or unknown.")


def _path(row):
    if row is None:
        return (None,) * 4, "missing_visit"
    states = tuple(decision(row[k]) for k in STAGES)
    planned = decision(row["scheduled"])
    if planned != 1:
        if 1 in states:
            raise ValueError("A recorded pass requires a scheduled visit in this log.")
        return (None,) * 4, "not_scheduled" if planned == 0 else "unknown_schedule"
    if states[0] == 1:
        key(row["local_specimen_code"])
    for i, state in enumerate(states):
        if state != 1:
            if 1 in states[i + 1:]:
                raise ValueError("Downstream pass after failed or unknown stage.")
            cause = FAILURES[i] if state == 0 else "unknown"
            return states[:i + 1] + (None,) * (3 - i), cause
    return states, "included"


def _matrix(row):
    """A missing row leaves availability open. QC can fail on an existing matrix."""
    if row is None or missing(row["matrix_available"]):
        return None
    flag = str(row["matrix_available"]).strip().lower()
    if flag in {"0", "0.0", "false", "no"}:
        return 0
    if flag not in {"1", "1.0", "true", "yes"}:
        raise ValueError("matrix_available must be 0, 1 or unknown.")
    if (decision(row["scheduled"]) != 1 or decision(row["material_available"]) != 1
            or str(row["assay_status"]).strip().lower() in
            {"not_assayed", "not_done", "not_applicable"}):
        raise ValueError("A matrix requires a scheduled specimen and a performed assay.")
    return 1


def _both(flags):
    return 0 if 0 in flags else None if None in flags else 1


def _budget_flag(measured, pair):
    """Exclude measured QC failures and subsequent analysis exclusions."""
    if measured != 1:
        return pd.NA
    if pair[2] == 0:
        return 1
    return 1 - pair[3] if pair[3] is not None else pd.NA


def _pair(paths):
    if any(s == "not_scheduled" for _, s in paths):
        return (None,) * 4, "not_scheduled"
    for i in range(4):
        states = [path[i] for path, _ in paths]
        if 0 in states or None in states:
            state = 0 if 0 in states else None
            return ((1,) * i + (state,) + (None,) * (3 - i),
                    FAILURES[i] if state == 0 else "unknown")
    return (1,) * 4, "retained_pair"


def _unique(series, field):
    values = {str(v).strip() for v in series if not missing(v)}
    if len(values) > 1:
        raise ValueError("Conflicting " + field + " across records.")
    return next(iter(values), "")


def _aggregate(records, labels):
    rows = []
    for visit in labels:
        for group in ("all", "low", "high", "unknown"):
            z = [r for r in records if r["visit"] == visit and
                 (group == "all" or r["outcome"] == group)]
            cohort = len(z)
            unscheduled = sum(r["stage_status"] == "not_scheduled" for r in z)
            active = [r for r in z if r["stage_status"] != "not_scheduled"]
            for i, col in enumerate(STAGES):
                passed = [r for r in active if r["path"][i] == 1]
                failed = sum(r["path"][i] == 0 for r in active)
                known = len(passed) + failed
                rows.append(dict(visit=visit, outcome=group, stage=col,
                                 cohort=cohort, not_scheduled=unscheduled, entered=len(active),
                                 assessable=known, passed=len(passed), failed=failed,
                                 unknown=len(active) - known))
                active = passed
    return pd.DataFrame(rows)


def parse_visit_log(log_input, baseline_visit="T1", followup_visit="T2",
                    high_response_group="pCR", analysis_name=None, *,
                    low_response_group="non-pCR", region=None):
    """Return aggregate stage_table plus local patients and visits frames.

    Pick one named analysis and region. Preserve every participant in that
    analysis, including those with a missing row in the selected region.
    With matrix_available, use the reported availability at both visits to
    define measured pairs. QC failures on such pairs count as exclusions in
    budget_failed even if the final inclusion decision was never reached.
    Without the column, retain the historical assay-pass definition of
    measurable_pair. Those logs support aggregate or score-ranked analyses
    only. The four stage denominators are the same under both formats.
    """
    df = read_tsv(log_input) if isinstance(log_input, (str, Path)) else log_input.copy()
    if not isinstance(df, pd.DataFrame) or not df.columns.is_unique:
        raise ValueError("Expected a data frame with unique columns.")
    explicit = "matrix_available" in df.columns
    absent = set(VISIT_LOG_REQUIRED) - set(df.columns)
    if absent or df.empty:
        raise ValueError(f"Require a populated visit log. Missing columns {sorted(absent)}")
    visits = (key(baseline_visit), key(followup_visit))
    high, low = key(high_response_group), key(low_response_group)
    if len(set(visits + ("pair",))) != 3 or high == low:
        raise ValueError("Distinct visits (excluding 'pair') and response labels required.")
    for col in ("local_pair_code", "visit", "region", "analysis_name"):
        df[col] = df[col].map(key)
    if analysis_name is None:
        analysis_name = _unique(df.analysis_name, "analysis_name, select one explicitly")
    df = df.loc[df.analysis_name.eq(str(analysis_name)) & df.visit.isin(visits)].copy()
    if df.empty:
        raise ValueError("No matching analysis and visits.")
    if df.duplicated(["local_pair_code", "visit", "region"]).any():
        raise ValueError("Duplicate patient, visit and region. Resolve replicates first.")
    if region is None:
        region = _unique(df.region, "region, select one explicitly")
    if not df.region.eq(str(region)).any():
        raise ValueError("No matching region.")
    for col in set(VISIT_LOG_COLUMNS) - set(df.columns):
        df[col] = ""
    for col in ("score", "value"):
        vals = [float(x) for x in df[col] if not missing(x)]
        if not np.isfinite(vals).all():
            raise ValueError("Nonfinite " + col)
    chosen = df[df.region.eq(str(region))]
    for col in ("scale", "rule_version", "response_definition"):
        _unique(chosen[col], col)
    specimens = [key(x) for x in chosen.local_specimen_code if not missing(x)]
    if len(set(specimens)) != len(specimens):
        raise ValueError("Specimen codes must uniquely identify a patient and visit.")
    people, records = [], []
    for pid, z in df.groupby("local_pair_code", sort=False, observed=True):
        cov = {c: _unique(z[c], c) for c in
               ("response_group", "response_definition", "treatment_arm", "ypT", "ypN")}
        response = cov["response_group"]
        if response not in (high, low, ""):
            raise ValueError("Specify both response labels. Use unknown for missing outcomes.")
        h = int(response == high) if response else pd.NA
        label = ("high" if h else "low") if response else "unknown"
        rows = {r["visit"]: r for r in z[z.region.eq(str(region))].to_dict("records")}
        paths = [_path(rows.get(v)) for v in visits]
        pair, status = _pair(paths)
        if explicit:
            available = [_matrix(rows.get(v)) for v in visits]
            measured = _both(available)
            presence = dict(zip(visits + ("pair",), available + [measured]))
        for v, (path, reason) in zip(visits + ("pair",), paths + [(pair, status)]):
            records.append(dict(**{c: rows.get(v, {}).get(c, "") for c in
                                   ("local_specimen_code", "reason", "assay_batch", "score",
                                    "threshold", "scale", "rule_version", "relative_study_day_or_cycle")},
                                id=pid, visit=v, region=region, outcome=label, path=path,
                                stage_status=reason, **dict(zip(STAGES, path))))
            if explicit:
                source = rows.get(v, {})
                records[-1].update(matrix_available=presence[v],
                                   assay_status_source=source.get("assay_status", pd.NA),
                                   included_source=source.get("included", pd.NA))
        t2 = rows.get(visits[1], {})
        score = t2.get("score")
        people.append(dict(id=pid, high=h, **cov, stage_status=status,
                           score=np.nan if missing(score) else float(score),
                           baseline_assay_available=int(paths[0][0][2] == 1),
                           followup_assay_available=int(paths[1][0][2] == 1),
                           measurable_pair=measured if explicit else int(pair[2] == 1),
                           retained=pair[3], failed=1 - pair[3] if pair[3] is not None else pd.NA))
        if explicit:
            people[-1].update(baseline_matrix_available=available[0],
                              followup_matrix_available=available[1],
                              assay_pass_pair=pair[2], budget_failed=_budget_flag(measured, pair))
    patient_flags = ("high", "retained", "failed")
    visits_frame = pd.DataFrame(records).drop(columns="path")
    if explicit:
        patient_flags += ("baseline_matrix_available", "followup_matrix_available",
                          "measurable_pair", "assay_pass_pair", "budget_failed")
        visits_frame = visits_frame.astype(dict.fromkeys(STAGES + ("matrix_available",), "Int64"))
    frame = pd.DataFrame(people).astype(dict.fromkeys(patient_flags, "Int64"))
    result = dict(stage_table=_aggregate(records, visits + ("pair",)), patients=frame,
                  visits=visits_frame, analysis_name=analysis_name, region=region, visit_labels=visits)
    if explicit:
        result.update(high_response_group=high, low_response_group=low, budget_rule=MEASURED_RULE)
    return result
