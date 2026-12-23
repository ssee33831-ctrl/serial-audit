"""Offline regression suite with synthetic inputs only."""
from contextlib import redirect_stderr
from io import StringIO
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

import numpy as np
import pandas as pd

import serial_audit as sa
from serial_audit.cli import main
from serial_audit.visits import VISIT_LOG_COLUMNS

EX = Path(sa.__file__).resolve().parent / "examples"
REFS = ["EPCAM", "KRT8", "KRT18", "KRT19"]


def read(file):
    return pd.read_table(EX / file, dtype=str, keep_default_na=False)


def demo():
    d = read("samples.tsv").set_index("sample")
    return SimpleNamespace(obs=d.iloc[:, :4].copy(), X=d.iloc[:, 4:].to_numpy(float),
                           var_names=d.columns[4:], layers={})


class TestSoftware(unittest.TestCase):
    def test_version(self):
        self.assertEqual(sa.__version__, "1.5.0")
        for name in sa.__all__:
            self.assertTrue(hasattr(sa, name))

    def test_six_synthetic_reference_designs(self):
        from math import comb
        for n, h, a, b in [(5, 3, 3, 2), (6, 4, 2, 3), (3, 4, 3, 2),
                           (12, 5, 9, 4), (4, 4, 2, 2), (7, 8, 6, 8)]:
            z = sa.reference_from_moments(n, h, a, b, 3., 2., .4)
            weights = []
            variances = []
            for i in range(2, n + 1):
                j = a + b - i
                if 2 <= j <= h:
                    weights.append(comb(n, i) * comb(h, j))
                    variances.append(3 * (n-i)/(i*n) + 2 * (h-j)/(j*h))
            matched = np.sqrt(3 * (n-a)/(a*n) + 2 * (h-b)/(b*h))
            pooled = np.sqrt(np.average(variances, weights=weights))
            for key, value in [('matched', matched), ('unstratified', pooled)]:
                self.assertAlmostEqual(z['R_' + key], value)
                self.assertAlmostEqual(z['ratio_' + key], .4 / value)

    def test_stratum_codes(self):
        from serial_audit.blind import evaluate
        x = pd.DataFrame({'feature': [-3, 1, 1, 0, 0]})
        h, f = [0, 0, 0, 1, 1], [1, 0, 0, 0, 0]
        d = pd.DataFrame(dict(high=h, status='unknown', stratum='A',
                              excluded_total=[1, 1, 1, 0, 0], feature=x.feature))
        for s in [['A']*5, [0]*5, [1.]*5]:
            a = sa.IncompleteLogAudit(x, h, f, s)
            self.assertEqual(a.count, 3)
            self.assertEqual(sa.FixedBudgetSolver(a).solve(0)[0]['lower'], 0)
            self.assertEqual(evaluate(d.assign(stratum=s))[1]['certified'], 0)
        for bad in ['A ', ' A', 'nA', 'n/a', 'None', '<NA>', '', np.nan,
                    'null', 'A\u200b', '\ufeffA', 'NaT', 1, None]:
            s = [bad] + ['A']*4
            with self.assertRaises(ValueError):
                sa.IncompleteLogAudit(x, h, f, s)
            with self.assertRaises(ValueError):
                sa.verify_statistical_targets(x, h, f, s)
            with self.assertRaises(ValueError):
                evaluate(d.assign(stratum=s))

    def test_cli_stratum_and_header_rejection(self):
        with tempfile.TemporaryDirectory() as folder:
            file = Path(folder) / 'pairs.tsv'
            out = Path(folder) / 'output'
            for bad in ['A ', 'NA', 'N/A', ' A']:
                file.write_text('high\tfailed\tstratum\tx\n0\t1\t' + bad +
                                '\t-3\n0\t0\tA\t1\n0\t0\tA\t1\n1\t0\tA\t0\n1\t0\tA\t0\n')
                with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    main(['budget', str(file), str(out), '--budget', '0'])
                self.assertFalse(out.exists())
            for bad in ['high\tfailed\tstratum\tx\tx\n', 'high\tfailed\tstratum\tx\n0\t1\tA\t1\t1\n']:
                file.write_text(bad)
                with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    main(['budget', str(file), str(out), '--budget', '0'])
                self.assertFalse(out.exists())

    def test_complete_and_incomplete_counts(self):
        from serial_audit.blind import evaluate
        d = pd.DataFrame(dict(high=[0, 0, 0, 1, 1], status='unknown', stratum='A',
                              excluded_total=[1, 1, 1, 0, 0], pos=[.25]*3+[0]*2,
                              neg=[-.25]*3+[0]*2, flat=0., amb=[-3, 1, 1, 0, 0]))
        for threshold in [0., .25, .25 + 5e-11]:
            result, c = evaluate(d, threshold)
            self.assertEqual(list(result.guaranteed), ['positive', 'negative', 'always_below', 'unresolved'])
            self.assertEqual((c['certified'], c['always_below'], c['unresolved'], c['no_certificate']),
                             (2, 1, 1, 2))
        d['status'] = ['failed'] + ['kept']*4
        for threshold in [0., .25, .2501, 2.]:
            _, c = evaluate(d, threshold)
            self.assertEqual(c['unresolved'], 0)
            self.assertEqual(c['certified'] + c['always_below'], 4)
        _, c = evaluate(d.iloc[1:, :4].assign(excluded_total=0, flat=0))
        self.assertEqual((c['certified'], c['always_below'], c['unresolved']), (0, 1, 0))

    def test_misaligned_index(self):
        x = pd.DataFrame({'x': [-3, 1, 1, 0, 0]}, index=list('abcde'))
        h = pd.Series([0, 0, 0, 1, 1], index=x.index)
        f = pd.Series([1, 0, 0, 0, 0], index=x.index)
        bad = f.iloc[[1, 0, 2, 3, 4]]
        for args in [(x, h, bad), (x, h, f, bad), (x, h[::-1], f),
                     (pd.concat([x, x], axis=1), h, f)]:
            with self.assertRaises(ValueError):
                sa.IncompleteLogAudit(*args)
        with self.assertRaises(ValueError):
            sa.pooled_vs_matched_reference(x, h, bad)
        with self.assertRaises(ValueError):
            sa.interval_rank_bounds(x, h, bad, f, 1)

    def test_constant_groups(self):
        x = pd.DataFrame({'flat': [.1]*3 + [.8]*3})
        args = (x, [0]*3+[1]*3, [0]*6)
        self.assertEqual(sa.verify_statistical_targets(*args)['targets'], 1)
        for criteria in [dict(welch_p_max=.05), dict(fdr_max=.05), dict(hedges_g_floor=.8)]:
            self.assertEqual(sa.verify_statistical_targets(*args, **criteria)['targets'], 0)


    def test_exact_references_against_subsets(self):
        y = np.arange(18, dtype=float).reshape(9, 2) ** 2
        h = np.arange(9) >= 6
        keep = np.array([0, 0, 1, 1, 1, 1, 0, 1, 1], bool)
        z = sa.pooled_vs_matched_reference(y, h, keep)
        def diff(k):
            return y[~h & k].mean(0) - y[h & k].mean(0)
        overall = diff(np.ones(9, bool))
        losses = []
        for idx in combinations(range(9), int(keep.sum())):
            k = np.isin(np.arange(9), idx)
            if min(sum(k & h), sum(k & ~h)) >= 2:
                losses.append((sum(k & h), np.mean((diff(k)-overall)**2)))
        self.assertAlmostEqual(z["R_matched"], np.sqrt(np.mean([x for m,x in losses if m == 2])))
        self.assertAlmostEqual(z["R_unstratified"], np.sqrt(np.mean([x for m,x in losses])))
        flat = sa.pooled_vs_matched_reference(np.full_like(y, .1), h, keep)
        self.assertEqual(flat["rms"], 0.)
        self.assertEqual(flat["R_unstratified"], 0.)
        a = demo()
        a.X[:] = .1
        a.X[a.obs.response == "pCR", :] = .4
        z = sa.audit_from_anndata(a, reference_genes=REFS)
        self.assertEqual(z["tissue_benchmark"]["R_matched"], 0.)
        self.assertEqual(z["tissue_benchmark"]["R_unstratified"], 0.)
        # All low responders retained, with a varying profile in that group.
        a = demo()
        a.obs.loc["M01T2", "score"] = ".8"
        a.obs.loc["M07T2", "score"] = ".01"
        z = sa.audit_from_anndata(a, reference_genes=REFS)
        self.assertEqual(z["tissue_benchmark"]["m_low"], 5)
        self.assertGreater(z["tissue_benchmark"]["mean_var_low"], 0.)
        self.assertTrue(np.isnan(flat["ratio_unstratified"]))
        with self.assertRaises(ValueError):
            sa.pooled_vs_matched_reference(y, h, np.full(9, 2))

    def test_template_and_stage_counts(self):
        self.assertEqual(list(read("visit_log_template.tsv")), VISIT_LOG_COLUMNS)
        with self.assertRaises(ValueError):
            sa.parse_visit_log(EX / "visit_log_template.tsv")
        z = sa.parse_visit_log(EX / "visit_log.tsv")
        stage = z["stage_table"]
        self.assertEqual(len(stage), 48)
        np.testing.assert_array_equal(stage.assessable, stage.passed + stage.failed)
        np.testing.assert_array_equal(stage.entered, stage.assessable + stage.unknown)
        p = stage[(stage.visit == "pair") & (stage.outcome == "all")]
        self.assertEqual(p.passed.tolist(), [12, 11, 10, 8])
        self.assertEqual(p.failed.tolist(), [1, 1, 1, 2])
        self.assertEqual(p.unknown.tolist(), [1, 0, 0, 0])
        self.assertEqual(p.not_scheduled.tolist(), [1]*4)
        people = z["patients"].set_index("id")
        self.assertEqual(people.loc["SYN01", "failed"], 1)
        self.assertEqual(people.loc["SYN11", "stage_status"], "absent_tissue")
        self.assertEqual(people.loc["SYN12", "stage_status"], "pathology_failure")
        self.assertEqual(people.loc["SYN13", "stage_status"], "assay_or_qc_failure")
        self.assertEqual(people.loc["SYN14", "stage_status"], "unknown")
        self.assertTrue(pd.isna(people.loc["SYN12", "high"]))
        self.assertTrue(pd.isna(people.loc["SYN11", "failed"]))
        self.assertNotIn("SYN", stage.to_csv(index=False))

    def test_unknown_and_conflicting_log(self):
        d = read("visit_log.tsv")
        for col, v in [("response_group", "pCR"), ("included", "typo"),
                       ("local_specimen_code", d.local_specimen_code[1]),
                       ("pathology_status", "fail"), ("score", "inf")]:
            a = d.copy()
            a.loc[0, col] = v
            with self.assertRaises(ValueError, msg=col):
                sa.parse_visit_log(a)
        a = d.copy()
        a.loc[1, ["assay_status", "included"]] = ["not_assayed", "0"]
        self.assertEqual(sa.parse_visit_log(a)["patients"].stage_status[0], "unknown")
        a.loc[0:1, "response_group"] = "unknown"
        self.assertTrue(pd.isna(sa.parse_visit_log(a)["patients"].high[0]))

    def test_regions_and_duplicates(self):
        d = read("visit_log.tsv")
        with self.assertRaises(ValueError):
            sa.parse_visit_log(pd.concat([d, d.iloc[:1]], ignore_index=True))
        extra = d.iloc[:2].copy()
        extra["region"] = "other"
        extra["local_specimen_code"] += "b"
        both = pd.concat([extra, d], ignore_index=True)
        with self.assertRaises(ValueError):
            sa.parse_visit_log(both)
        z = sa.parse_visit_log(both, region="main")
        pd.testing.assert_frame_equal(z["stage_table"], sa.parse_visit_log(d)["stage_table"])
        r = sa.parse_visit_log(both, region="other")["patients"]
        self.assertEqual(len(r), 15)
        self.assertEqual((r.stage_status == "unknown").sum(), 14)
        many = pd.concat([d, d.assign(analysis_name="secondary")], ignore_index=True)
        with self.assertRaises(ValueError):
            sa.parse_visit_log(many)
        self.assertEqual(len(sa.parse_visit_log(many, analysis_name="demo")["patients"]), 15)

    def test_relabel_and_reorder(self):
        a = demo()
        d = read("visit_log.tsv")
        z = sa.audit_from_anndata(a, reference_genes=REFS, visit_log=d)
        f = z["four_cell_decomposition"]
        np.testing.assert_allclose(f.iloc[:, :4], pd.read_table(EX / "expected_cells.tsv", index_col=0),
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(f.total_displacement,
                                   f.selection_shift + f.scale_shift + f.interaction, atol=1e-12)
        mapping = dict(zip(d.local_pair_code.unique(), d.local_pair_code.unique()[::-1]))
        a.obs["patient_id"] = a.obs.patient_id.map(mapping)
        d["local_pair_code"] = d.local_pair_code.map(mapping)
        pos = np.random.default_rng(19).permutation(len(a.obs))
        a.obs, a.X = a.obs.iloc[pos], a.X[pos]
        other = sa.audit_from_anndata(a, reference_genes=REFS, visit_log=d.iloc[::-1])
        pd.testing.assert_frame_equal(f, other["four_cell_decomposition"], atol=1e-12)
        self.assertEqual(other["excluded"], 2)

    def test_bad_score_outcome_or_specimen(self):
        for col, value in [("score", "inf"), ("score", ""), ("score", "NaN"),
                           ("patient_id", "other"), ("visit", "T1"),
                           ("response", "pCR"), ("response", "unknown")]:
            a = demo()
            a.obs.loc["M01T2", col] = value
            with self.assertRaises(ValueError, msg=col):
                sa.audit_from_anndata(a, reference_genes=REFS)
        for change_ids in (False, True):
            a = demo()
            a.obs = a.obs.drop(columns="score")
            if change_ids:
                a.obs["patient_id"] = a.obs.patient_id.map(lambda x: str(11-int(x[-2:])))
            with self.assertRaises(ValueError):
                sa.audit_from_anndata(a, reference_genes=REFS)
        a = demo()
        a.obs.index = list(a.obs.index[:-1]) + [a.obs.index[0]]
        with self.assertRaises(ValueError):
            sa.audit_from_anndata(a)
        with self.assertRaises(ValueError):
            sa.audit_from_anndata(demo(), reference_genes=REFS + ["missing"])

    def test_interval_all_tied_against_enumeration(self):
        # For n = 4m and k = m, alternating groups give repeated supported
        # high-group sizes at different pivots. All subsets are feasible.
        m = 3
        n = 4*m
        h = np.arange(n) % 2 == 1
        y = np.column_stack((np.arange(n)**2, np.arange(n) % 3))
        score = np.ones(n)
        for k, target in [(0, None), (m, None), (m, 4), (2*m, None)]:
            with self.subTest(k=k, keep_high=target):
                low, high, info = sa.interval_rank_bounds(y, h, score, score, k, target)
                values, sizes = [], []
                total = 0
                for idx in combinations(range(n), n-k):
                    retained = y[list(idx)]
                    group = h[list(idx)]
                    count = int(group.sum())
                    if target is not None and count != target:
                        continue
                    total += 1
                    if min(count, len(idx) - count) < 2:
                        continue
                    sizes.append(count)
                    values.append(retained[~group].mean(0) - retained[group].mean(0))
                self.assertEqual(info, dict(sets=total, unsupported=total-len(values),
                                            valid=len(values), high_min=min(sizes),
                                            high_max=max(sizes)))
                np.testing.assert_allclose([low, high], [np.min(values, 0), np.max(values, 0)],
                                           rtol=0, atol=1e-12)

    def test_interval_no_supported_split(self):
        h = np.arange(8) % 2
        y = np.arange(8.)[:, None]
        score = np.ones(8)
        # No compatible list, all lists unsupported, unsupported fixed split.
        for k, target, expected in [(2, 0, 0), (5, None, 56), (3, 1, 4), (8, None, 1)]:
            with self.subTest(k=k, keep_high=target):
                low, high, info = sa.interval_rank_bounds(y, h, score, score, k, target)
                self.assertEqual(info, dict(sets=expected, unsupported=expected, valid=0,
                                            high_min=None, high_max=None))
                self.assertTrue(np.isnan(low).all() and np.isnan(high).all())

    def test_boundary_ties(self):
        a = demo()
        a.obs.loc["M02T2", "score"] = ".02"
        a.obs["tie"] = 0
        for tie in (None, "tie"):
            with self.assertRaises(ValueError):
                sa.audit_from_anndata(a, tie_col=tie)
        a.obs.loc["M02T2", "tie"] = 1
        z = sa.audit_from_anndata(a, tie_col="tie", reference_genes=REFS)
        np.testing.assert_allclose(z["four_cell_decomposition"].iloc[:, :4],
                                   pd.read_table(EX / "expected_cells.tsv", index_col=0), atol=1e-12)

    def test_log_binding(self):
        for field, value in [("local_specimen_code", "wrong"), ("score", "0.3"),
                             ("included", "1"), ("included", "unknown")]:
            d = read("visit_log.tsv")
            d.loc[1, field] = value
            with self.assertRaises(ValueError, msg=field):
                sa.audit_from_anndata(demo(), visit_log=d)
        d = read("visit_log.tsv")
        d.loc[[0,1], "local_specimen_code"] = d.loc[[1,0], "local_specimen_code"].tolist()
        with self.assertRaises(ValueError):
            sa.audit_from_anndata(demo(), visit_log=d)

    def test_observed_target_screen(self):
        d = pd.read_table(EX / "budget.tsv")
        a = sa.verify_statistical_targets(d.iloc[:, 3:], d.high, d.failed, delta_floor=.25, budgets=[1])
        b = sa.verify_statistical_targets(d.iloc[:, 3:], d.high, d.failed, delta_floor=.25, budgets=[1],
                                          hedges_g_floor=.8, welch_p_max=.5, fdr_max=.9)
        self.assertEqual(a["targets"], 12)
        self.assertLessEqual(b["targets"], a["targets"])
        self.assertEqual(a["verified_by_budget"][1]["lower"], 4)
        with self.assertRaises(ValueError):
            sa.verify_statistical_targets(d.iloc[:, 3:], d.high[::-1], d.failed)

    def test_five_invalid_cli_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "invalid"
            inputs = ["--meta", EX / "meta.tsv", "--t1", EX / "t1.tsv",
                      "--t2", EX / "t2.tsv", "--out", out]
            for args in [["decompose", *inputs, "--refs", "EPCAM,KRT8"],
                         ["bound", EX / "budget.tsv", out],
                         ["budget", EX / "budget.tsv", out, "--budget", 5],
                         ["interval", *inputs, "--exclude", 99],
                         ["visit-log", EX / "visit_log_template.tsv", "--out", out]]:
                with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as cm:
                    main(list(map(str, args)))
                self.assertNotEqual(cm.exception.code, 0)
                self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
