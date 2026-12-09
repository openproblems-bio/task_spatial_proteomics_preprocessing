"""Pixel-level signal-versus-background metrics. Thin wrapper over `sprotmetrics`.

The only metric component that reads pixels rather than the cell table. The
expensive pass over the image is `sprotmetrics.cell_pixel_stats`, done once
here so the reported thresholds and object counts describe the same pass the
metrics were computed from.

Two metrics registered in the family but not part of its family function in
sprotmetrics 0.1.0 are computed from the same pass:

- `nuclear_signal_containment`: the share of the nuclear channels' total
  signal that falls inside a mask. The only metric that sees cells the
  segmentation missed entirely, which are simply absent from the cell table.
- `median/max_signal_drop_on_aggregation`: among cells with positive pixels
  for a marker, the share whose aggregated value is zero. Needs the cell table,
  so it is NaN without `--input_qc`.
"""

import argparse
import json
import sys

import anndata as ad
import numpy as np
import sprotmetrics as spm
from sprotmetrics._signal import qc_mask_from_table, signal_background_from_stats


QC_COLUMN = "passed_QC"


def _clean(value):
    """Treat Viash's 'null' placeholder as absent."""
    if value is None:
        return None
    text = str(value).strip()
    return None if text.lower() in {"", "null", "none"} else text


def nuclear_containment(stats, nuclear_markers, cells=None) -> float:
    """Share of the nuclear channels' signal inside the masks of `cells` (all cells when None).

    Over all cells this is `sprotmetrics.nuclear_signal_containment`. Its
    `_qc_pass` variant cannot come from `stats.subset`, since the inside sum is
    image-level, so it sums the QC-passing cells' own pixels instead.
    """
    if cells is None:
        return spm.nuclear_signal_containment(stats, nuclear_markers)
    idx = spm.resolve_nuclear_markers(list(stats.markers), nuclear_markers)
    total = float(stats.total_sum[idx].sum()) if idx else 0.0
    if total <= 0:
        return float("nan")
    keep = cells & stats.present
    per_cell = stats.means[keep][:, idx] * stats.areas[keep, None]
    return float(np.nansum(per_cell) / total)


def drop_on_aggregation(stats, table, cells=None) -> dict:
    if table is None:
        return {"median_signal_drop_on_aggregation": float("nan"), "max_signal_drop_on_aggregation": float("nan")}
    view = stats if cells is None else stats.subset(cells)
    layer = "counts" if "counts" in table.layers else None
    summary = finite_summary(spm.signal_drop_on_aggregation(view, table, layer=layer), "median", "max")
    return {"median_signal_drop_on_aggregation": summary["median"], "max_signal_drop_on_aggregation": summary["max"]}


def _load_markers(path, n_channels):
    if not path:
        return [f"marker_{i}" for i in range(n_channels)]
    with open(path) as handle:
        payload = json.load(handle)
    markers = payload["markers"] if isinstance(payload, dict) else payload
    markers = [str(m) for m in markers]
    if len(markers) != n_channels:
        raise ValueError(f"got {len(markers)} marker names for {n_channels} channels")
    return markers


def run(par: dict):
    image = np.load(par["input_image"])
    if image.ndim == 2:
        image = image[None, :, :]
    labels = np.load(par["input_labels"])
    markers = _load_markers(par.get("input_markers"), image.shape[0])

    dilation_iterations = int(par.get("dilation_iterations", 3))
    norm_percentile = float(par.get("norm_percentile", 95.0))
    random_state = int(par.get("random_state", 0))
    nuclear_markers = _clean(par.get("nuclear_markers"))

    stats = spm.cell_pixel_stats(
        image,
        labels,
        markers,
        dilation_iterations=dilation_iterations,
        random_state=random_state,
    )

    # QC lives in the cell table, not in the pixels, so it has to be carried
    # across by label id.
    table = ad.read_h5ad(par["input_qc"]) if par.get("input_qc") else None
    qc_mask = None
    if table is not None:
        qc_mask = qc_mask_from_table(table, stats.means.shape[0], QC_COLUMN)
    if qc_mask is None:
        qc_mask = np.zeros(stats.means.shape[0], dtype=bool)

    family = signal_background_from_stats(
        stats, norm_percentile=norm_percentile, qc_mask=qc_mask
    )

    def extra(cells):
        return {
            "nuclear_signal_containment": nuclear_containment(stats, nuclear_markers, cells),
            **drop_on_aggregation(stats, table, cells),
        }

    extra_base = extra(None)
    passing = qc_mask & stats.present
    extra_qc = extra(passing) if passing.any() else dict.fromkeys(extra_base, float("nan"))
    base, over_qc = split_qc(family)
    scores = {
        **base,
        **extra_base,
        **over_qc,
        **{f"{k}_qc_pass": v for k, v in extra_qc.items()},
    }
    resolved_nuclear = [stats.markers[i] for i in spm.resolve_nuclear_markers(list(stats.markers), nuclear_markers)]

    out = ad.AnnData(
        uns={
            **score_uns(scores),
            "metric_group": "signal_background",
            "markers": np.array(markers, dtype=object),
            "nuclear_markers": np.array(resolved_nuclear, dtype=object),
            "otsu_thresholds": stats.thresholds.astype(float),
            "dilation_iterations": dilation_iterations,
            "norm_percentile": norm_percentile,
            "n_objects": int(stats.present.sum()),
            "n_background_samples": int(stats.n_background_pseudocells),
            "qc_column": QC_COLUMN,
        }
    )
    out.write_h5ad(par["output"], compression="gzip")


## VIASH START
par = {
    "input_image": "corrected_image.npy",
    "input_labels": "segmentation_labels.npy",
    "input_markers": "corrected_markers.json",
    "input_qc": None,
    "nuclear_markers": None,
    "dilation_iterations": 3,
    "norm_percentile": 95.0,
    "random_state": 0,
    "output": "metrics_signal_background.h5ad",
}
meta = {"name": "signal_background", "resources_dir": "src/utils"}
## VIASH END

# Shared helpers from src/utils, staged next to the script by Viash. Imported
# here rather than at the top because `meta` -- the only location both the
# executable and the nextflow runner provide -- is defined by the block above.
sys.path.insert(0, meta["resources_dir"])
from metric_annotations import finite_summary, score_uns, split_qc  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input_image", required=True)
    ap.add_argument("--input_labels", required=True)
    ap.add_argument("--input_markers", default=None)
    ap.add_argument("--input_qc", default=None)
    ap.add_argument("--nuclear_markers", default=None)
    ap.add_argument("--dilation_iterations", type=int, default=3)
    ap.add_argument("--norm_percentile", type=float, default=95.0)
    ap.add_argument("--random_state", type=int, default=0)
    ap.add_argument("--output", required=True)
    run(vars(ap.parse_args()))


if __name__ == "__main__":
    if "par" in globals():
        run(par)
    else:
        main()
