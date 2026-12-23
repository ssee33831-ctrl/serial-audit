"""Synthetic regression tests for patient confirmations and feature signs."""
from itertools import combinations
import unittest

import numpy as np
import pandas as pd

from serial_audit import FixedBudgetSolver, IncompleteLogAudit


class AxisTests(unittest.TestCase):
    def setUp(self):
        ids = list("ABCDEF")
        self.y = pd.DataFrame({"X": [-5, 2, 1, 1, 0, 0], "Zero": [0]*6}, index=ids)
        self.h = pd.Series([0, 0, 0, 0, 1, 1], index=ids)
        self.f = pd.Series([1, 1, 0, 0, 0, 0], index=ids)
        self.c = pd.Series([0, 1, 0, 0, 0, 0], index=ids)
        self.model = IncompleteLogAudit(self.y, self.h, self.f)

    def test_swaps_rejected_before_checking_the_subset(self):
        # Swapping the two failed patients still gives a valid subset but
        # changes the lower endpoint. Check identities before doing arithmetic.
        swap, reverse = self.c.loc[list("BACDEF")], self.c.iloc[::-1]
        for wrong in (swap, reverse):
            with self.subTest(), self.assertRaisesRegex(ValueError, "labels or order"):
                self.model.floor(wrong, 1)
        candidates = [self.y.loc[list(ids), "X"].mean() for ids in combinations("ACD", 2)]
        self.assertEqual(sorted(candidates), [-2, -2, 1])
        self.assertEqual(self.model.floor(self.c, 1)["X"], min(candidates))
        self.assertEqual(-self.model.floor(self.c, -1)["X"], max(candidates))

    def test_ambiguous_or_absent_confirmation_keys(self):
        c = self.c
        for bad in (c.set_axis(list("AACDEF")), c.iloc[:-1], c.rename({"B": "G"}),
                    pd.concat([c, pd.Series({"G": 0})]), c.rename({"B": None}),
                    c.rename({"B": " B"}), c.to_numpy(), c.mask(c.eq(1)), 1 - c, c * 2):
            with self.subTest(), self.assertRaises(ValueError):
                self.model.floor(bad, 1)

    def test_matching_constructor_axes(self):
        y, h, f = self.y, self.h, self.f
        for args in ((y, h.iloc[::-1], f), (y, h, f.iloc[::-1]), (y, h, f, h.iloc[::-1]),
                     (y, h.to_numpy(), f), (y.to_numpy(), h, f), (y, h, f.to_numpy()),
                     (y, h, f, h.to_numpy()), (y.set_axis(list("AACDEF")), h, f),
                     (y.rename(columns={"Zero": "X"}), h, f),
                     (y.rename(columns={"X": " "}), h, f)):
            with self.subTest(), self.assertRaises(ValueError):
                IncompleteLogAudit(*args)

    def test_feature_orientations_and_immutable_input_snapshot(self):
        signs = pd.Series([-1, 1], index=self.y.columns)
        self.y.iloc[:, :] = 0
        self.y.index = list("UVWXYZ")
        self.y.columns = ["Z", "Q"]
        self.f[:] = 0
        floor = self.model.floor(self.c, signs)
        self.assertEqual(floor.to_dict(), {"X": -1, "Zero": 0})
        for bad in (signs.iloc[::-1], signs.set_axis(["X", "X"]), signs.iloc[:-1],
                    -signs * 2, signs.to_numpy(), signs * 0, signs.astype(bool), 2, True):
            with self.subTest(), self.assertRaises(ValueError):
                self.model.floor(self.c, bad)

    def test_internal_budget_shared_and_frontier_match_positional(self):
        strata = pd.Series(["a", "a", "a", "b", "a", "b"], index=self.y.index)
        for labels in (None, strata):
            a = IncompleteLogAudit(self.y, self.h, self.f, labels)
            b = IncompleteLogAudit(self.y.to_numpy(), self.h.to_numpy(), self.f.to_numpy(),
                                   None if labels is None else labels.to_numpy())
            self.assertEqual(a.count, b.count)
            for method in ("bounds", "frontier", "minimum"):
                np.testing.assert_array_equal(getattr(a, method)(), getattr(b, method)())
            self.assertEqual(list(a.shared()), list(b.shared()))
            for j in range(3):
                x, xi = FixedBudgetSolver(a).solve(j, samples=4)
                y, yi = FixedBudgetSolver(b).solve(j, samples=4)
                self.assertEqual(x, y)
                np.testing.assert_array_equal(xi, yi)

    def test_default_and_numeric_axes(self):
        for idx in (pd.RangeIndex(6), pd.Index([10, 11, 22, 33, 44, 55])):
            y = self.y.set_axis(idx).set_axis([0, 1], axis=1)
            c = self.c.set_axis(idx)
            model = IncompleteLogAudit(y, self.h.set_axis(idx), self.f.set_axis(idx))
            r = model.floor(c, pd.Series([-1, 1], index=y.columns))
            self.assertEqual(r.to_dict(), {0: -1, 1: 0})
            with self.assertRaisesRegex(ValueError, "labels or order"):
                model.floor(c.iloc[::-1], -1)
            with self.assertRaisesRegex(ValueError, "labels or order"):
                model.floor(c, pd.Series([-1, 1], index=[1, 0]))
        default = IncompleteLogAudit(self.y.reset_index(drop=True),
                                     self.h.tolist(), self.f.tolist())
        self.assertEqual(default.floor(self.c.reset_index(drop=True), 1)["X"], -2)

    def test_unlabelled_matrix_preserves_positional_api(self):
        model = IncompleteLogAudit(self.y.to_numpy(), self.h.tolist(), self.f.to_numpy())
        c = self.c.to_numpy()
        out = model.floor(c, [-1, 0])
        self.assertIsInstance(out, np.ndarray)
        np.testing.assert_array_equal(out, [-1, 0])
        np.testing.assert_array_equal(model.floor(c, 1), [-2, 0])
        for confirmed, sign in [(self.c, 1), (c, pd.Series([1, 1], index=self.y.columns)),
                                (c, [1]), (c, [[1], [1]]), (c, True), (c, 0), (c, 2)]:
            with self.subTest(), self.assertRaises(ValueError):
                model.floor(confirmed, sign)


if __name__ == "__main__":
    unittest.main()
