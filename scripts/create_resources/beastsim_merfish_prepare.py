"""Prepare the real MERFISH dataset shipped with BEASTsim for CREATE_PSEUDOSPOTS of scspatialmap.

Input: `real_st_spatialde_merfish.h5ad` from the BEASTsim data bundle (`real-merfish.zip`): 5,799
cells x 223 genes (the SpatialDE gene panel), integer counts in `.X`, cell positions in
`.obsm['spatial']`, 20 cell type labels in `.obs['cell_type']`, one of them 'Removed'.

Source: the MERFISH mouse ileum data of Petukhov et al., Nat. Biotechnol. 2022 (Baysor segmentation,
5,800 cells, of which this file has 5,799; Dryad doi:10.5061/dryad.jm63xsjb2), filtered by BEASTsim to the SpatialDE genes. The
positions are in pixels of that data: the molecule table of the same data (Bioconductor MerfishData,
Petukhov2021_ileum/molecules.rds) has both pixels and microns, related by 0.108947 um per pixel on
every axis, and the Baysor cell table there has the same coordinate ranges as this file.

Output: an AnnData with what CREATE_PSEUDOSPOTS reads and nothing else: integer counts in `.X`
(sparse), positions in microns in `.obsm['spatial']` (pixels x 0.108947, shifted so the smallest
coordinate is 0) and `.obs['cell_type']`. Cells labelled 'Removed' are
dropped: BEASTsim leaves them out of its cell types (what 'Removed' stands for is not
documented in the bundle; to be confirmed with the BEASTsim authors).

Usage: python beastsim_merfish_prepare.py <input.h5ad> <output.h5ad>
"""

import sys

import anndata as ad
import numpy as np
from scipy import sparse


UM_PER_PIXEL = 0.108947


def main(path_in: str, path_out: str) -> None:
    adata = ad.read_h5ad(path_in)

    keep = (adata.obs["cell_type"].astype(str) != "Removed").to_numpy()
    adata = adata[keep].copy()

    X = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X)
    if not np.allclose(X, np.round(X)) or X.min() < 0:
        raise ValueError("expected non-negative integer counts in .X")

    out = ad.AnnData(
        X=sparse.csr_matrix(np.round(X).astype(np.float32)),
        obs=adata.obs[["cell_type"]].copy(),
        var=adata.var[[]].copy(),
        obsm={"spatial": _to_microns(np.asarray(adata.obsm["spatial"], dtype=np.float64))},
    )
    out.obs["cell_type"] = out.obs["cell_type"].astype(str).astype("category")
    out.obs_names = out.obs_names.astype(str)
    out.var_names = out.var_names.astype(str)
    out.obs_names_make_unique()

    print(f"{path_in}: kept {out.n_obs} of {keep.size} cells (dropped 'Removed'), {out.n_vars} genes, "
          f"{out.obs['cell_type'].nunique()} cell types; positions in microns, extent "
          f"{np.ptp(out.obsm['spatial'], axis=0).round(1)}")
    out.write_h5ad(path_out, compression="gzip")


def _to_microns(pixels: np.ndarray) -> np.ndarray:
    """Positions in pixels to microns, shifted so that the smallest x and y are 0."""
    um = pixels * UM_PER_PIXEL
    return um - um.min(axis=0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
