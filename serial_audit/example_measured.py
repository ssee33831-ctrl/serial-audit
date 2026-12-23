"""Synthetic input for python -m serial_audit.example_measured."""
import importlib.util
from types import SimpleNamespace

import numpy as np
import pandas as pd

from . import (
    parse_visit_log, audit_from_visits, audit_from_measured_anndata, FixedBudgetSolver,
)


def fixture():
    """Create 54 measured pairs. Five fail baseline QC despite a finite matrix."""
    rows, obs, values = [], [], []
    for i in range(54):
        pid = f"toy-{i:02d}"
        high = i >= 16
        response = "pCR" if high else "non-pCR"
        bad = i in {0, 16, 17, 18, 19}
        for visit in ("T1", "T2"):
            specimen = f"{pid}-{visit}"
            qc_failure = bad and visit == "T1"
            rows.append(dict(local_pair_code=pid, local_specimen_code=specimen,
                             analysis_name="synthetic", region="main", visit=visit,
                             scheduled=1, material_available=1, pathology_status="pass",
                             matrix_available=1, assay_status="fail" if qc_failure else "pass",
                             included="not_assessed" if qc_failure else "pass",
                             reason="baseline QC" if qc_failure else "", response_group=response))
            obs.append(dict(specimen=specimen, patient_id=pid, visit=visit, response=response))
            change = (-20 if bad else 1) if not high else (5 if bad else 0)
            values.append([25, 4, 1] if visit == "T1" else [25 + change, 4 + int(high), 1])
    metadata = pd.DataFrame(obs).set_index("specimen")
    matrix = pd.DataFrame(values, index=metadata.index, columns=["X", "Y", "Zero"], dtype=float)
    return pd.DataFrame(rows), metadata, matrix


def as_adata(obs, matrix, *, real=True):
    """The protocol-only fallback lets readers run the example without optional AnnData."""
    if real:
        from anndata import AnnData
        return AnnData(X=matrix.to_numpy(copy=True), obs=obs.copy(),
                       var=pd.DataFrame(index=matrix.columns))
    return SimpleNamespace(obs=obs.copy(), X=matrix.to_numpy(copy=True), var_names=matrix.columns)


def run():
    table, obs, matrix = fixture()
    log = parse_visit_log(table)
    t1, t2 = [matrix.loc[obs.visit.eq(v)] for v in ("T1", "T2")]
    result = audit_from_visits(t1, t2, log)
    real = importlib.util.find_spec("anndata") is not None
    linked = audit_from_measured_anndata(as_adata(obs, matrix, real=real), log)
    pd.testing.assert_frame_equal(result["group_counts"], linked["group_counts"])
    np.testing.assert_allclose(result["audit"].w, linked["audit"].w, rtol=0, atol=0)
    people = log["patients"]
    if (result["paired_patients"], result["retained"], linked["excluded"],
            int(people.failed.isna().sum())) != (54, 49, 5, 5):
        raise AssertionError("Unexpected measurement, exclusion or terminal stage counts.")
    print("Synthetic example | 54 measured | 49 retained | 5 measured baseline QC failures")
    print("Matrix linkage:", "AnnData" if real else "protocol fixture (AnnData unavailable)")
    print(result["group_counts"].to_string(index=False))
    print("Five terminal inclusion decisions remain missing.")
    solver = FixedBudgetSolver(linked["audit"], threshold=0.25)
    for b in (0, 5):
        record, _ = solver.solve(b, samples=0, rounds=0)
        fields = ("records", "targets", "lower", "upper", "unresolved")
        print(" ".join(f"{k}={record[k]}" for k in fields))


if __name__ == "__main__":
    run()
