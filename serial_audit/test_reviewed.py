"""Offline regression and integration tests. No clinical files or network access."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
import numpy as np
import pandas as pd

from . import (
    FixedBudgetSolver, parse_visit_log, audit_from_visits,
    audit_from_measured_anndata,
)
from .example_measured import fixture, as_adata
from .visits import VISIT_LOG_COLUMNS


HERE = Path(__file__).resolve().parent


class MeasurementTests(unittest.TestCase):
    def setUp(self):
        self.table, self.obs, self.matrix = fixture()
        self.t1, self.t2 = [self.matrix.loc[self.obs.visit.eq(v)] for v in ("T1", "T2")]

    def test_template_and_tsv_round_trip(self):
        self.assertEqual(len(VISIT_LOG_COLUMNS), 29)
        self.assertEqual(pd.read_table(HERE / "examples" / "visit_log_template.tsv").columns.tolist(),
                         VISIT_LOG_COLUMNS)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "visits.tsv"
            self.table.reindex(columns=VISIT_LOG_COLUMNS).to_csv(path, index=False, sep="\t")
            p = parse_visit_log(path)["patients"]
        pd.testing.assert_frame_equal(p, parse_visit_log(self.table)["patients"])

    def test_preserve_stages_reasons_and_measured_failures(self):
        log = parse_visit_log(self.table)
        patients, visits = log["patients"], log["visits"]
        historical = parse_visit_log(self.table.drop(columns="matrix_available"))
        self.assertEqual(int(historical["patients"].measurable_pair.sum()), 49)
        with self.assertRaises(ValueError):
            audit_from_visits(self.t1, self.t2, historical)
        pd.testing.assert_frame_equal(log["stage_table"], historical["stage_table"])
        self.assertEqual(int(patients.measurable_pair.sum()), 54)
        self.assertEqual(int(patients.assay_pass_pair.sum()), 49)
        self.assertEqual(int(patients.retained.sum()), 49)
        self.assertEqual(int(patients.failed.isna().sum()), 5)
        self.assertEqual(int(patients.budget_failed.sum()), 5)
        failed = visits.loc[visits.visit.eq("T1") & visits.assay_status.eq(0)]
        self.assertEqual(len(failed), 5)
        self.assertTrue(failed.reason.eq("baseline QC").all())
        self.assertTrue(failed.included.isna().all())
        self.assertTrue(failed.included_source.eq("not_assessed").all())
        self.assertTrue(failed.assay_status_source.eq("fail").all())
        self.assertTrue(failed.matrix_available.eq(1).all())

    def test_synthetic_budget_all_six_sizes(self):
        result = audit_from_visits(self.t1.iloc[::-1], self.t2, self.table)
        self.assertEqual(result["group_counts"].values.tolist(),
                         [[0, 16, 15, 1, 1], [1, 38, 34, 4, 4]])
        self.assertEqual((result["paired_patients"], result["retained"], result["excluded"]),
                         (54, 49, 5))
        model = result["audit"]
        brute = [x["best"] for x, _ in model.shared()]
        self.assertEqual((len(brute), brute[0], brute[-1]), (6, 1, 2))
        solver = FixedBudgetSolver(model)
        for b, expected in enumerate(brute):
            record, _ = solver.solve(b, samples=0, rounds=0)
            self.assertEqual((record["lower"], record["upper"], record["unresolved"]),
                             (expected, expected, 0))

    def test_unavailable_untested_qc_failure_and_later_exclusion(self):
        d = self.table.copy()
        d.loc[2, ["material_available", "pathology_status", "assay_status", "included",
                  "matrix_available", "local_specimen_code"]] = [
                      0, "not_assessed", "not_assayed", "not_assessed", 0, ""]
        d.loc[4, ["assay_status", "included", "matrix_available"]] = [
            "not_assayed", "not_assessed", 0]
        d.loc[6, ["assay_status", "included", "matrix_available"]] = [
            "fail", "not_assessed", 0]
        d.loc[9, "included"] = "fail"
        log = parse_visit_log(d)
        p = log["patients"]
        self.assertEqual(p.measurable_pair.iloc[:5].tolist(), [1, 0, 0, 0, 1])
        self.assertEqual(p.stage_status.iloc[:5].tolist(),
                         ["assay_or_qc_failure", "absent_tissue", "unknown",
                          "assay_or_qc_failure", "excluded_with_measured_pair"])
        self.assertTrue(p.budget_failed.iloc[1:4].isna().all())
        self.assertEqual(p.budget_failed.iloc[[0, 4]].tolist(), [1, 1])
        self.assertTrue(pd.isna(p.failed.iloc[0]))
        self.assertEqual(p.failed.iloc[4], 1)
        self.assertEqual(log["visits"].query("visit == 'T1'").assay_status_source.iloc[2],
                         "not_assayed")
        ids = [0] + list(range(4, 54))
        result = audit_from_visits(self.t1.iloc[ids], self.t2.iloc[ids], log)
        self.assertEqual((result["paired_patients"], result["excluded"]), (51, 6))
        with self.assertRaises(ValueError):
            audit_from_visits(self.t1, self.t2, log)

    def test_missing_visit_or_unknown_availability_block_complete_budget(self):
        for d in (self.table.drop(index=3), self.table.copy().astype({"matrix_available": object})):
            if len(d) == len(self.table):
                d.loc[3, "matrix_available"] = "unknown"
            log = parse_visit_log(d)
            row = log["patients"].iloc[1]
            self.assertTrue(pd.isna(row.measurable_pair))
            self.assertTrue(pd.isna(row.budget_failed))
            with self.assertRaisesRegex(ValueError, "unknown pair availability"):
                audit_from_visits(self.t1, self.t2, log)

    def test_unknown_measured_decisions_block_complete_budget(self):
        for field in ("included", "assay_status", "response_group"):
            d = self.table.copy()
            d.loc[[2, 3], field] = "unknown"
            if field == "assay_status":
                d.loc[[2, 3], "included"] = "not_assessed"
            with self.subTest(), self.assertRaisesRegex(ValueError, "known response"):
                audit_from_visits(self.t1, self.t2, d)

    def test_invalid_or_missing_matrix_flags(self):
        with self.assertRaises(ValueError):
            audit_from_visits(self.t1, self.t2, self.table.drop(columns="matrix_available"))
        for field, value in (("assay_status", "not_assayed"), ("material_available", 0),
                             ("matrix_available", 2), ("matrix_available", "pass")):
            d = self.table.astype({"matrix_available": object})
            d.loc[0, field] = value
            if field == "material_available":
                d.loc[0, ["pathology_status", "assay_status"]] = "not_assessed"
            with self.subTest(), self.assertRaises(ValueError):
                parse_visit_log(d)

    def test_specimen_sets_features_and_finite_rows(self):
        for bad in (self.t2.iloc[1:], self.t2.iloc[:, ::-1], self.t2 * np.nan,
                    self.t2.rename(index={self.t2.index[0]: "wrong"}),
                    pd.concat([self.t2, self.t2.iloc[:1]])):
            with self.subTest(), self.assertRaises(ValueError):
                audit_from_visits(self.t1, bad, self.table)

    def test_regions_unscheduled_and_duplicates(self):
        d = self.table.copy()
        d.loc[3, ["scheduled", "material_available", "pathology_status", "assay_status",
                  "included", "matrix_available"]] = [
                      0, 0, "not_assessed", "not_assayed", "not_assessed", 0]
        p = parse_visit_log(d)["patients"].iloc[1]
        self.assertEqual((p.stage_status, p.measurable_pair), ("not_scheduled", 0))
        self.assertTrue(pd.isna(p.budget_failed))
        with self.assertRaises(ValueError):
            parse_visit_log(pd.concat([d, d.iloc[:1]]))
        second = self.table.iloc[:2].assign(region="other")
        r = parse_visit_log(pd.concat([d, second]), region="other")["patients"]
        self.assertEqual(int(r.measurable_pair.isna().sum()), 53)

    def test_ann_data_protocol_and_strict_cross_checks(self):
        log = parse_visit_log(self.table)
        data = as_adata(self.obs, self.matrix, real=False)
        self.assertEqual(audit_from_measured_anndata(data, log)["excluded"], 5)
        for field, value in (("patient_id", "wrong"), ("visit", "T2"), ("response", "pCR")):
            bad = as_adata(self.obs, self.matrix, real=False)
            bad.obs.iloc[0, bad.obs.columns.get_loc(field)] = value
            with self.subTest(), self.assertRaises(ValueError):
                audit_from_measured_anndata(bad, log)
        only_pass = self.table.groupby("local_pair_code").assay_status.apply(lambda a: "fail" not in set(a))
        keep = self.obs.patient_id.map(only_pass)
        reduced = as_adata(self.obs.loc[keep], self.matrix.loc[keep], real=False)
        with self.assertRaisesRegex(ValueError, "all and only specimens"):
            audit_from_measured_anndata(reduced, log)

    def test_optional_scores_checked_without_ranking(self):
        d = self.table.assign(score=0.7)
        data = as_adata(self.obs.assign(score=0.7), self.matrix, real=False)
        result = audit_from_measured_anndata(data, d, score_col="score")
        self.assertTrue(result["score_checked"])
        self.assertEqual(result["excluded"], 5)
        data.obs["score"] = data.obs.score.astype("float32")
        with self.assertRaisesRegex(ValueError, "scores must agree"):
            audit_from_measured_anndata(data, d, score_col="score")

    @unittest.skipUnless(importlib.util.find_spec("anndata"), "optional anndata unavailable")
    def test_real_anndata_dense_sparse_and_reordered_observations(self):
        from scipy.sparse import csr_matrix
        frame = self.obs.iloc[::-1]
        data = as_adata(frame, self.matrix.loc[frame.index])
        data.layers["normalized"] = csr_matrix(data.X)
        direct = audit_from_visits(self.t1, self.t2, self.table)
        for layer in (None, "normalized"):
            linked = audit_from_measured_anndata(data, self.table, layer=layer)
            self.assertEqual((linked["paired_patients"], linked["retained"], linked["excluded"]),
                             (54, 49, 5))
            pd.testing.assert_frame_equal(linked["group_counts"], direct["group_counts"])
            np.testing.assert_array_equal(linked["audit"].w, direct["audit"].w)


if __name__ == "__main__":
    unittest.main(verbosity=2)
