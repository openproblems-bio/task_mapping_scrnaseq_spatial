import anndata as ad

## VIASH START
par = {
    "input_cells": "cells.h5ad",
    "input_sc": "dataset_sc.h5ad",
    "input_sc_all": "dataset_sc_all.h5ad",
    "input_sp": "dataset_sp.h5ad",
    "input_solution": "dataset_gt.h5ad",
    "output_sc": "sc.h5ad",
    "output_sc_all": "sc_all.h5ad",
    "output_sp": "sp.h5ad",
    "output_solution": "solution.h5ad",
}
## VIASH END

cells = ad.read_h5ad(par["input_cells"], backed="r")
metadata = {key: value for key, value in cells.uns.items() if key.startswith("dataset_")}
if "dataset_id" not in metadata:
    raise ValueError(f"{par['input_cells']} has no dataset_id in .uns")
print(f">> Dataset metadata: {sorted(metadata)}", flush=True)
# how the cells were chosen, kept in the solution
processing = {key: cells.uns[key] for key in ["label_column", "n_cells_dropped_unlabeled"] if key in cells.uns}

files = {name: ad.read_h5ad(par[f"input_{name}"]) for name in ["sc", "sc_all", "sp", "solution"]}

# every cell of the input is in the solution and in the file of all cells; the single-cell file
# holds the cells that lie in a kept spot
solution = files["solution"]
in_spot = solution.obs["pseudospot"].notna().to_numpy()
checks = {
    "solution has every cell": list(solution.obs_names) == list(cells.obs_names),
    "sc_all has every cell": list(files["sc_all"].obs_names) == list(cells.obs_names),
    "sc has the cells in spots": list(files["sc"].obs_names) == list(solution.obs_names[in_spot]),
    "sp has the kept spots": files["sp"].n_obs == solution.obsm["one_hot"].shape[1],
}
failed = [name for name, ok in checks.items() if not ok]
if failed:
    raise ValueError(f"the files made by CREATE_PSEUDOSPOTS do not fit together: {failed}")
print(
    f">> {cells.n_obs} cells, {int(in_spot.sum())} in {files['sp'].n_obs} spots, "
    f"{int((~in_spot).sum())} between spots",
    flush=True,
)

for name, adata in files.items():
    adata.uns.update(metadata)
    if name == "solution":
        adata.uns.update(processing)
    adata.write_h5ad(par[f"output_{name}"], compression="gzip")
