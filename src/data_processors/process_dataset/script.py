from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import zarr
from scipy import sparse

## VIASH START
par = {
    "input": "resources/datasets/vannan2025/xenium/human_lung_vuhd116a/dataset.spatialdata.zarr",
    "output": "cells.h5ad",
    "label_column": "cell_type",
}
## VIASH END

# the dataset metadata that is copied to the task files, as other tasks of OpenProblems do
METADATA = [
    "dataset_id",
    "dataset_name",
    "dataset_summary",
    "dataset_description",
    "dataset_url",
    "dataset_reference",
    "dataset_license",
    "dataset_organism",
]
CELL_REGIONS = {"cell_labels", "cell_boundaries", "cell_circles"}

store = Path(par["input"])
attrs = dict(zarr.open_group(str(store), mode="r").attrs)
print(f">> Read the table of {store}", flush=True)
table = ad.read_zarr(str(store / "tables" / "table"))

region = table.uns["spatialdata_attrs"]["region"]
regions = set([region] if isinstance(region, str) else region)
if not regions <= CELL_REGIONS:
    raise ValueError(f"the table annotates {sorted(regions)}, not cells ({sorted(CELL_REGIONS)}): the task needs single cells")
if attrs.get("micrometers_per_unit") is None:
    raise ValueError("the store has no `micrometers_per_unit`: the spots cannot be made in micrometers")

# cells without a cell type (missing, empty, or one of the labels below, in any case and with
# spaces around it) cannot be scored by cell type, so they are left out
UNLABELED = {"", "unknown", "not_reported", "not reported", "nan", "na", "none"}
label_column = par["label_column"] or "cell_type"
if label_column not in table.obs:
    raise ValueError(f"the table has no column {label_column!r}; columns: {list(table.obs.columns)}")
table.obs["cell_type"] = table.obs[label_column]
print(f">> Cell types from obs[{label_column!r}]", flush=True)
cell_type = table.obs["cell_type"].astype(object)
labeled = (cell_type.notna() & ~cell_type.astype(str).str.strip().str.lower().isin(UNLABELED)).to_numpy()
n_dropped = int((~labeled).sum())
print(f">> Dropped {n_dropped} of {table.n_obs} cells without a cell type", flush=True)
table = table[labeled].copy()

counts = table.layers["counts"]
counts = sparse.csr_matrix(counts) if not sparse.issparse(counts) else counts.tocsr()
if counts.nnz and (counts.data.min() < 0 or not np.allclose(counts.data, np.round(counts.data))):
    raise ValueError("expected non-negative integer counts in layers['counts']")

xy = np.asarray(table.obsm["spatial"], dtype=np.float64)[:, :2] * float(attrs["micrometers_per_unit"])
xy = xy - xy.min(axis=0)

var = pd.DataFrame(index=pd.Index(table.var["feature_name"].astype(str).to_numpy()))
output = ad.AnnData(
    X=counts.astype(np.float32),
    obs=pd.DataFrame({"cell_type": table.obs["cell_type"].astype(object).astype(str).astype("category").to_numpy()},
                     index=table.obs_names.astype(str)),
    var=var,
    obsm={"spatial": xy},
    uns={
        **{key: attrs[key] for key in METADATA if attrs.get(key) is not None},
        "label_column": label_column,
        "n_cells_dropped_unlabeled": n_dropped,
    },
)
output.var_names_make_unique()
output.obs_names_make_unique()

print(
    f">> {output.n_obs} cells ({n_dropped} without a cell type left out), {output.n_vars} genes, "
    f"{output.obs['cell_type'].nunique()} cell types; positions in micrometers "
    f"({attrs['micrometers_per_unit']} per unit), extent {np.ptp(xy, axis=0).round(1)}",
    flush=True,
)
output.write_h5ad(par["output"], compression="gzip")
