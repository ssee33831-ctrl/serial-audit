"""Synthetic cross-checks between legacy and explicit visit log workflows."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest

import pandas as pd

import serial_audit as sa
from serial_audit.cli import main
from serial_audit.test_package import REFS, demo, read


class VisitCompatibilityTests(unittest.TestCase):
    def setUp(self):
        self.legacy = read("visit_log.tsv").iloc[:20].copy()
        self.explicit = self.legacy.assign(matrix_available="1")

    def test_passing_assays_agree_with_legacy_ranking(self):
        data = demo()
        old = sa.audit_from_anndata(data, reference_genes=REFS, visit_log=self.legacy)
        new = sa.audit_from_anndata(data, reference_genes=REFS, visit_log=self.explicit)
        pd.testing.assert_frame_equal(old["four_cell_decomposition"], new["four_cell_decomposition"])
        pd.testing.assert_frame_equal(old["stage_table"], new["stage_table"])
        linked = sa.audit_from_measured_anndata(data, self.explicit, score_col="score")
        self.assertEqual((linked["paired_patients"], linked["excluded"]), (10, 2))
        with self.assertRaisesRegex(ValueError, "matrix_available"):
            sa.audit_from_measured_anndata(data, self.legacy)

    def test_unknown_measurement_and_failed_qc_do_not_enter_score_ranking(self):
        data = demo()
        for field, value, message in (("matrix_available", "unknown", "pair availability"),
                                      ("assay_status", "fail", "known QC passes"),
                                      ("assay_status", "unknown", "known QC passes")):
            log = self.explicit.copy()
            log.loc[1, field] = value
            if field == "assay_status":
                log.loc[1, "included"] = "not_assessed"
            with self.subTest(field=field, value=value):
                with self.assertRaisesRegex(ValueError, message):
                    sa.audit_from_anndata(data, reference_genes=REFS, visit_log=log)
                if value == "fail":
                    z = sa.audit_from_measured_anndata(data, log)
                    self.assertEqual(z["excluded"], 2)
                    self.assertEqual(z["group_counts"].qc_failures.sum(), 1)
                else:
                    with self.assertRaises(ValueError):
                        sa.audit_from_measured_anndata(data, log)

    def test_cli_writes_only_identical_stage_aggregates(self):
        with tempfile.TemporaryDirectory() as folder, redirect_stdout(StringIO()):
            source = Path(folder) / "input.tsv"
            outputs = []
            for j, frame in enumerate((self.legacy, self.explicit)):
                frame.to_csv(source, sep="\t", index=False)
                out = Path(folder) / f"output{j}.tsv"
                self.assertEqual(main(["visit-log", str(source), "--out", str(out)]), 0)
                outputs.append(out.read_bytes())
            self.assertEqual(outputs[0], outputs[1])
            for marker in [b"SYN01", b"M01T1", b"local_pair_code", b"local_specimen_code"]:
                self.assertNotIn(marker, outputs[1])

    def test_labelled_patient_order_in_screened_solver(self):
        table = pd.read_table(Path(sa.__file__).parent / "examples" / "budget.tsv")
        table.index = [f"pair{i}" for i in range(len(table))]
        cols = table.iloc[:, 3:]
        result = sa.verify_statistical_targets(cols, table.high, table.failed, table.stratum,
                                               budgets=[1])
        self.assertEqual(result["targets"], 12)
        self.assertEqual(result["verified_by_budget"][1]["lower"],
                         sa.verify_statistical_targets(cols.to_numpy(), table.high.to_numpy(),
                                                       table.failed.to_numpy(), table.stratum.to_numpy(),
                                                       budgets=[1])["verified_by_budget"][1]["lower"])
        with self.assertRaises(ValueError):
            sa.verify_statistical_targets(cols, table.high, table.failed, table.stratum.iloc[::-1])


if __name__ == "__main__":
    unittest.main()
