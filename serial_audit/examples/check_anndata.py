"""Run from the copied examples with the installed package and anndata installed."""
from pathlib import Path
from importlib.metadata import version
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

import serial_audit as sa

x = pd.read_table("samples.tsv", index_col="sample")
genes = x.columns[4:]
refs = ["EPCAM", "KRT8", "KRT18", "KRT19"]
a = ad.AnnData(X=x[genes].to_numpy(float), obs=x.iloc[:, :4], var=pd.DataFrame(index=genes))
log = sa.parse_visit_log("visit_log.tsv")
res = sa.audit_from_anndata(a, reference_genes=refs, visit_log=log)
cells = res["four_cell_decomposition"].iloc[:, :4]
known = pd.read_table("expected_cells.tsv", index_col="feature")
np.testing.assert_array_equal(cells.index, known.index)
np.testing.assert_allclose(cells, known, atol=1e-11, rtol=0)
np.testing.assert_equal([res["paired_patients"], res["excluded"], res["log_checked"]], [10, 2, True])
# Exercise a round trip and a named sparse layer with reversed sample order.
with tempfile.TemporaryDirectory() as d:
    path = Path(d) / "test.h5ad"
    a.layers["normalized"] = csr_matrix(a.X)
    a.write_h5ad(path)
    b = ad.read_h5ad(path)[::-1].copy()
    z = sa.audit_from_anndata(b, layer="normalized", reference_genes=refs, visit_log=log)
    np.testing.assert_allclose(z["four_cell_decomposition"].iloc[:, :4], known, atol=1e-11, rtol=0)
if Path("r output/features.tsv").is_file():
    r = pd.read_table("r output/features.tsv")
    r = r[(r.population == "common") & (r.visit == "paired")].set_index("feature")
    np.testing.assert_array_equal(r.index, cells.index)
    np.testing.assert_allclose(r[["A", "B", "C", "D"]], cells, atol=1e-11, rtol=0)
    flow = pd.read_table("r output/flow.tsv")
    pd.testing.assert_frame_equal(flow, res["flow"], check_dtype=False)
    print("R export and AnnData agree on all 12 cells and every flow count.")
print("PASS AnnData", version("anndata"), "dense, sparse layer, H5AD and linked log.")
print(cells.to_string())
print("Both paired tissue ratios", res["tissue_benchmark"]["ratio_matched"],
      res["tissue_benchmark"]["ratio_unstratified"])
