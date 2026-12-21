"""Independent, disease-free tests. Run with python -B test_matrix.py."""
from itertools import combinations, product
from tempfile import TemporaryDirectory
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from matrix_audit import audit, keyed, reference, contrast, choose


def audit_fixture(*args, **options):
    # The synthetic fixture has a prespecified tie score for the s2/s9 boundary.
    options.setdefault("ties", "secondary")
    return audit(*args, **options)


def toy():
    folder = Path(__file__).resolve().parent
    return [keyed(folder/(v+".tsv")) for v in ["meta", "t1", "t2"]]


class MatrixTests(unittest.TestCase):
    def setUp(self):
        self.meta, self.t1, self.t2 = toy()

    def runaudit(self, **kwargs):
        return audit_fixture(self.meta, self.t1, self.t2, **kwargs)

    def test_enumerated_bounds(self):
        meta, t1, t2 = toy()
        _, v, _ = audit_fixture(meta, t1, t2, refs=["q"])
        h = meta.high.values == "1"
        j = v[(v.population == "common") & (v.visit == "paired")].set_index("feature")
        z = t2.reindex(t1.index).astype(float) - t1.astype(float)
        for scale in ["whole", "alternate"]:
            x = z[j.index].values.copy()
            if scale == "alternate":
                x -= z[["q"]].values
            poss = np.stack([x[list(l)].mean(0)-x[list(r)].mean(0)
                             for l,r in product(combinations(np.flatnonzero(~h),5),
                                                combinations(np.flatnonzero(h),3))])
            self.assertEqual(len(poss),24)
            np.testing.assert_allclose(j[scale+"_min"],poss.min(0),atol=1e-10)
            np.testing.assert_allclose(j[scale+"_max"],poss.max(0),atol=1e-10)
            np.testing.assert_array_equal(j[scale+"_sign_invariant"],
                                (poss.min(0)>1e-10)|(poss.max(0)<-1e-10))

    def test_zero_not_invariant(self):
        from matrix_audit import retained_bounds
        n = np.arange(8)
        z = np.stack([n*0.0, (n>3).astype(float), (n<4).astype(float)],axis=1)
        lo, hi, yes = retained_bounds(z,n>3,n%4<3)
        np.testing.assert_array_equal(yes,[False,True,True])
        np.testing.assert_array_equal(lo,hi)

    def test_sign_definition_uses_input_units(self):
        from matrix_audit import retained_bounds
        high = np.arange(6) >= 3
        z = (~high)[:, None] * np.array([1e-11, 2e-10, -1e-11, -2e-10])
        _, _, stable = retained_bounds(z, high, np.ones(6, bool))
        np.testing.assert_array_equal(stable, [False, True, False, True])

    def test_reject_ragged_tsv(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "test.tsv"
            for records in ("s1\tunexpected\t1\n", "s1\t1\ns2\t2\t3\n",
                            "s1\t1\ns2\n", "s1\t1\n\n"):
                with self.subTest(records=records):
                    p.write_text("id\ta\n" + records, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "field count"):
                        keyed(p)

    def test_reject_bad_keys_and_headers(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "test.tsv"
            for text in ("", "id\t \n", "id\ta\ta\n", "id\ta\n\t1\n",
                         "id\ta\n  \t2\n", "id\ta\ns1\t1\ns1\t2\n"):
                with self.subTest(text=text):
                    p.write_text(text, encoding="utf-8")
                    with self.assertRaises(ValueError):
                        keyed(p)

    def test_keyed_preserves_text(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "test.tsv"
            p.write_text('id\ta\tb\n"001"\tNA\t\nNA\t1\t"2"\n', encoding="utf-8-sig")
            data = keyed(p)
            self.assertEqual(data.index.tolist(), ["001", "NA"])
            self.assertEqual(data.values.tolist(), [["NA", ""], ["1", "2"]])

    def test_duplicate_id(self):
        self.t1 = pd.concat([self.t1, self.t1.iloc[:1]])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.runaudit()

    def test_unknown_id(self):
        self.t1 = self.t1.rename(index={"s1":"absent"})
        with self.assertRaisesRegex(ValueError, "Unknown"):
            self.runaudit()

    def test_paired_alignment(self):
        a = self.runaudit()
        self.t2 = self.t2.iloc[::-1, ::-1]
        for x, y in zip(a, self.runaudit()):
            pd.testing.assert_frame_equal(x, y)

    def test_missing_visit(self):
        self.t2 = self.t2.drop("s4")
        flow, _, _ = self.runaudit()
        self.assertEqual(flow.set_index("stage").loc["whole_paired","total"], 9)

    def test_technical_loss(self):
        orig = self.runaudit()[1]
        f, z, s = self.runaudit(alt1=self.t1, alt2=self.t2.drop(["s4","s7","s8"]))
        a = f.set_index("stage").total
        self.assertEqual(a["whole_paired"], 10)
        self.assertEqual(a["alternate_paired_and_whole"], 7)
        self.assertEqual(a["common_retained"], 5)
        pd.testing.assert_frame_equal(z[["A","C"]], orig.iloc[:len(z)][["A","C"]])
        self.assertEqual(s.iloc[-1].status, "insufficient_retained")

    def test_missing_reference_only(self):
        self.t2.loc["s4","q"] = "NA"
        flow, detail, _ = self.runaudit(refs=["q"])
        self.assertEqual(flow.set_index("stage").loc["whole_paired","total"],10)
        self.assertEqual(flow.set_index("stage").loc["alternate_paired_and_whole","total"],9)
        self.assertTrue((detail.population=="whole_max").any())

    def test_missing_score(self):
        self.meta.loc["s2","score"] = ""
        with self.assertRaisesRegex(ValueError, "Missing score"):
            self.runaudit()

    def test_partial_missing(self):
        self.t2.loc["s1","a"] = "NA"
        with self.assertRaisesRegex(ValueError, "Partial"):
            self.runaudit()

    def test_tie_and_order(self):
        with self.assertRaisesRegex(ValueError, "tied"):
            self.runaudit(ties="error")
        _, _, s = self.runaudit()
        self.assertEqual(s.iloc[0].boundary_tied, 2)
        with self.assertRaisesRegex(ValueError, "tied"):
            audit(self.meta, self.t1, self.t2)
        with self.assertRaisesRegex(ValueError, "Invalid rule"):
            self.runaudit(ties="key")
        b = self.runaudit()[0].set_index("stage")
        self.assertEqual(int(b.loc["whole_retained","high"]), 3)
        self.meta.loc[["s2", "s9"], "tie"] = ["0", "1"]
        a = self.runaudit()[0].set_index("stage")
        self.assertEqual(int(a.loc["whole_retained","high"]), 4)
        self.meta.loc["s9", "tie"] = "0"
        with self.assertRaisesRegex(ValueError, "tied"):
            self.runaudit()

    def test_fraction_half_up(self):
        v = np.arange(52)
        whole = v < 50
        for f, count in ((.29, 15), (np.nextafter(.29, 0.), 14),
                         ("0.28" + "9" * 30, 14), ("0.2900000000000000001", 15),
                         (np.nextafter(.29, 1.), 15), (.57, 29), (0., 0), (1., 50)):
            for side in ("low", "high"):
                with self.subTest(f=f, side=side):
                    k, _, _ = choose(v, v, v, whole, fraction=f, drop=side)
                    self.assertEqual((whole & ~k).sum(), count)
                    self.assertFalse(k[~whole].any())

    def test_bad_fraction(self):
        for f in (-.01, 1.01, np.inf, np.nan, "invalid"):
            with self.assertRaisesRegex(ValueError, "fraction"):
                self.runaudit(fraction=f)

    def test_short_group(self):
        _, z, s = self.runaudit(fraction=.9)
        self.assertTrue(z.empty)
        self.assertTrue((s.status=="insufficient_retained").all())

    def test_zero_variance(self):
        self.t1.loc[:,:] = "0.2"
        self.t2.loc[:,:] = "0.3"
        _, _, s = self.runaudit()
        self.assertTrue((s.R==0).all() and s.ratio.isna().all())

    def test_zero_R(self):
        _, _, s = self.runaudit(fraction=0)
        self.assertTrue((s.reason=="zero_reference").all())
        self.assertTrue(s.ratio.isna().all())

    def test_zero_centered_reference_with_offsets(self):
        rows = np.arange(len(self.meta))[:, None] * .1 + np.array([.1, .2, .3])
        for unit in (1., 1e-12, 1e12):
            with self.subTest(unit=unit):
                t = pd.DataFrame(rows * unit, index=self.meta.index)
                _, _, s = audit_fixture(self.meta, t, t)
                self.assertTrue((s.loc[s.visit == "T1", "R"] > 0).all())
                self.assertTrue((s.centered_reason == "zero_reference").all())
                self.assertTrue(s.centered_ratio.isna().all())
                self.assertTrue((s.centered_upper == s.draws).all())
                for col in ("R", "rms", "p025", "median", "p975", "deletion_mean_square"):
                    self.assertTrue((s["centered_" + col] == 0).all())
                # Subtracting two visits can leave roundoff on a smaller scale.
                x = np.random.default_rng(2).uniform(0, 10, (len(self.meta), 4))
                a, b = [pd.DataFrame(z * unit, index=self.meta.index) for z in (x, x + .1)]
                _, _, s = audit_fixture(self.meta, a, b)
                r = s[s.visit == "paired"]
                self.assertTrue(r.ratio.isna().all() and r.centered_ratio.isna().all())
                self.assertTrue((r.R == 0).all() and (r.centered_R == 0).all())

    def test_small_resolved_centered_signal(self):
        rows = np.arange(len(self.meta))[:, None] * .1 + np.array([.1, .2, .3])
        rows[0, 1] += 1e-9
        t = pd.DataFrame(rows * 1e-12, index=self.meta.index)
        _, _, s = audit_fixture(self.meta, t, t)
        r = s[s.visit == "T1"]
        self.assertTrue((r.centered_R > 0).all())
        self.assertTrue(np.isfinite(r.centered_ratio).all())
        # Exactly the four sets omitting the perturbed lower-response row.
        self.assertTrue((r.centered_upper == 4).all())

    def test_scale_invariance(self):
        for options in ({}, {"cap": 1, "draws": 1059}):
            _, _, ref = self.runaudit(refs=["q"], **options)
            if not options:
                self.assertEqual(ref.iloc[2].upper, 8)
                self.assertEqual(ref.iloc[2].draws, 24)
            for unit in (1e-12, 1e12):
                with self.subTest(options=options, unit=unit):
                    _, _, res = audit_fixture(self.meta, self.t1.astype(float) * unit,
                                      self.t2.astype(float) * unit, refs=["q"], **options)
                    for prefix in ("", "centered_"):
                        np.testing.assert_array_equal(res[prefix+"upper"], ref[prefix+"upper"])
                        np.testing.assert_allclose(res[prefix+"ratio"], ref[prefix+"ratio"],
                                                   rtol=1e-12, atol=0)
                        for col in ("rms", "R", "p025", "median", "p975"):
                            np.testing.assert_allclose(res[prefix+col] / unit, ref[prefix+col],
                                                       rtol=1e-12, atol=0)

    def test_reference(self):
        _, z, s = self.runaudit(refs=["q"])
        sub = z[z.population=="common"]
        self.assertTrue("q" not in sub.feature.to_list())
        np.testing.assert_allclose(sub.D-sub.A,sub.scaling+sub.selection+sub.interaction,atol=1e-12)
        v = sub.pivot(index="feature", columns="visit", values="selection")
        np.testing.assert_allclose(v["paired"], v.T2-v.T1, atol=1e-12)
        for _, w in s.groupby("visit"):
            self.assertLess(w.centered_rms.max()-w.centered_rms.min(), 1e-12)
            self.assertLess(w.centered_R.max()-w.centered_R.min(), 1e-12)

    def test_threshold(self):
        lo = self.runaudit(threshold=2)[0].set_index("stage")
        hi = self.runaudit(threshold=2,drop="high")[0].set_index("stage")
        self.assertEqual(lo.loc["whole_retained","total"], 9)
        self.assertEqual(hi.loc["whole_retained","total"], 3)

    def test_alternate_pair_required(self):
        with self.assertRaisesRegex(ValueError, "both"):
            self.runaudit(alt1=self.t1)

    def test_keyed_data(self):
        self.meta.loc["s1","high"] = "NA"
        with self.assertRaisesRegex(ValueError, "high"):
            self.runaudit()

    def test_reference_overlap(self):
        with self.assertRaisesRegex(ValueError, "overlapping"):
            self.runaudit(genes=["a","b"], refs=["a"])

    def test_seeded_mc(self):
        a = self.runaudit(cap=1,draws=1059)
        for x,y in zip(a, self.runaudit(cap=1,draws=1059)):
            pd.testing.assert_frame_equal(x,y)
        self.assertEqual(a[2].iloc[0].draws,1059)
        self.assertFalse(a[2].iloc[0].enumerated)

    def test_enumeration_direct(self):
        # Test minority retained, exactly half and majority retained, zero deletion.
        M = np.random.default_rng(17).normal(size=(10, 6))
        high = np.arange(10)<4
        full = M[~high].mean(0)-M[high].mean(0)
        for m,n in product(range(2,5),range(2,7)):
            vals = []
            for i,j in product(combinations(range(4),m),combinations(range(4,10),n)):
                delta = M[list(j)].mean(0)-M[list(i)].mean(0)-full
                vals.append(np.sqrt((delta**2).mean()))
            keep = np.isin(np.arange(10), i+j)
            r = reference(M, delta, high, keep)
            self.assertAlmostEqual(r["R"]**2, np.mean(np.square(vals)))
            self.assertEqual(r["upper"], np.sum(np.array(vals)>=vals[-1]-1e-10))
            self.assertAlmostEqual(r["p975"], np.quantile(vals,.975))

    def test_identity_and_single_feature(self):
        _, z, s = self.runaudit(genes=["a"])
        self.assertTrue(s.centered_ratio.isna().all())
        x = z[z.population=="common"]
        np.testing.assert_allclose(x.A, x.B)
        np.testing.assert_allclose(x.C, x.D)


if __name__=="__main__":
    unittest.main(verbosity=2)
