"""Cluster separability and stability. Thin wrapper over `sprotmetrics`.

`silhouette_cell_type` comes from the family function
`sprotmetrics.cluster_separability`; `clustering_stability`, registered in the
same family but not part of that function in sprotmetrics 0.1.0, is the
annotation-free counterpart and is computed next to it.
"""

import argparse
import sys

import anndata as ad
import sprotmetrics as spm


QC_COLUMN = "passed_QC"


def run(par: dict):
    layer = par.get("layer", "normalized")
    cell_type_key = par.get("cell_type_key") or "cell_type"
    n_clusters = int(par.get("n_clusters", 10))
    n_resamples = int(par.get("n_resamples", 10))
    max_cells = int(par.get("max_cells", 5000))
    random_state = int(par.get("random_state", 0))

    adata = ad.read_h5ad(par["input"])
    family = spm.cluster_separability(
        adata,
        layer=layer,
        labels=cell_type_key,
        max_cells=max_cells,
        random_state=random_state,
        qc_variants=True,
        qc_column=QC_COLUMN,
    )

    def stability(rows):
        return {
            "clustering_stability": spm.clustering_stability(
                adata,
                layer=layer,
                n_clusters=n_clusters,
                n_resamples=n_resamples,
                max_cells=max_cells,
                random_state=random_state,
                subset=rows,
            )
        }

    base, over_qc = split_qc(family)
    extra_base, extra_qc = split_qc(qc_variants(stability, adata, QC_COLUMN))
    scores = {**base, **extra_base, **over_qc, **extra_qc}

    out = ad.AnnData(
        uns={
            **score_uns(scores),
            "metric_group": "cluster_separability",
            "evaluated_layer": layer,
            "cell_type_key": cell_type_key,
            "has_cell_types": cell_type_key in adata.obs.columns,
            "n_clusters": n_clusters,
            "n_resamples": n_resamples,
            "qc_column": QC_COLUMN,
        }
    )
    out.write_h5ad(par["output"], compression="gzip")


## VIASH START
par = {
    "input": "cell_by_protein_norm.h5ad",
    "layer": "normalized",
    "cell_type_key": "cell_type",
    "n_clusters": 10,
    "n_resamples": 10,
    "max_cells": 5000,
    "random_state": 0,
    "output": "metrics_cluster_separability.h5ad",
}
meta = {"name": "cluster_separability", "resources_dir": "src/utils"}
## VIASH END

# Shared helpers from src/utils, staged next to the script by Viash. Imported
# here rather than at the top because `meta` -- the only location both the
# executable and the nextflow runner provide -- is defined by the block above.
sys.path.insert(0, meta["resources_dir"])
from metric_annotations import qc_variants, score_uns, split_qc  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--layer", default="normalized")
    ap.add_argument("--cell_type_key", default="cell_type")
    ap.add_argument("--n_clusters", type=int, default=10)
    ap.add_argument("--n_resamples", type=int, default=10)
    ap.add_argument("--max_cells", type=int, default=5000)
    ap.add_argument("--random_state", type=int, default=0)
    ap.add_argument("--output", required=True)
    run(vars(ap.parse_args()))


if __name__ == "__main__":
    if "par" in globals():
        run(par)
    else:
        main()
