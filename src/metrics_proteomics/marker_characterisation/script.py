"""Subcellular localisation of each marker. Thin wrapper over `sprotmetrics`.

Reads pixels, like `signal_background`, but needs the nucleus mask as well as
the cell mask: `sprotmetrics.nuclear_enrichment` compares each marker inside
the nuclei with the rest of the cells, and
`sprotmetrics.localisation_agreement` scores that against the compartment the
dataset's panel expects.
"""

import argparse
import json
import sys

import anndata as ad
import numpy as np
import sprotmetrics as spm


COMPARTMENTS = {"nuclear", "cytoplasmic", "membrane"}


def _clean(value):
    """Treat Viash's 'null' placeholder as absent."""
    if value is None:
        return None
    text = str(value).strip()
    return None if text.lower() in {"", "null", "none"} else text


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


def parse_compartments(value, markers) -> dict[str, str]:
    """`A:nuclear,B:membrane` as a dict; fails on unknown compartments.

    Markers the image does not have are dropped with a warning rather than
    failing, so one panel string can serve crops with fewer channels.
    """
    value = _clean(value)
    if value is None:
        return {}
    expected = {}
    for item in value.split(","):
        name, sep, compartment = item.strip().rpartition(":")
        compartment = compartment.strip().lower()
        if not sep or not name.strip():
            raise ValueError(f"--marker_compartments entry {item!r} is not MARKER:COMPARTMENT")
        if compartment not in COMPARTMENTS:
            raise ValueError(f"unknown compartment {compartment!r} for {name!r}; expected one of {sorted(COMPARTMENTS)}")
        expected[name.strip()] = compartment
    missing = sorted(set(expected) - set(markers))
    if missing:
        print(f"Warning: --marker_compartments names markers the image does not have: {missing}", flush=True)
    return {k: v for k, v in expected.items() if k in markers}


def run(par: dict):
    image = np.load(par["input_image"])
    if image.ndim == 2:
        image = image[None, :, :]
    cell_labels = np.load(par["input_labels"])
    nucleus_labels = np.load(par["input_nucleus_labels"])
    markers = _load_markers(par.get("input_markers"), image.shape[0])
    expected = parse_compartments(par.get("marker_compartments"), markers)
    nuclear_threshold = float(par.get("nuclear_threshold", 1.2))
    cytoplasmic_threshold = float(par.get("cytoplasmic_threshold", 0.8))

    enrichment = spm.nuclear_enrichment(image, cell_labels, nucleus_labels, markers)
    finite = enrichment[np.isfinite(enrichment)]
    agreement = (
        spm.localisation_agreement(
            enrichment,
            expected,
            markers,
            nuclear_threshold=nuclear_threshold,
            cytoplasmic_threshold=cytoplasmic_threshold,
        )
        if expected
        else float("nan")
    )
    scores = {
        "median_nuclear_enrichment": float(np.median(finite)) if finite.size else float("nan"),
        "hpa_localisation_agreement": agreement,
    }

    out = ad.AnnData(
        uns={
            **score_uns(scores),
            "metric_group": "marker_characterisation",
            "markers": np.array(markers, dtype=object),
            "nuclear_enrichment": enrichment.astype(float),
            "expected_markers": np.array(list(expected), dtype=object),
            "expected_compartments": np.array(list(expected.values()), dtype=object),
            "nuclear_threshold": nuclear_threshold,
            "cytoplasmic_threshold": cytoplasmic_threshold,
            "has_nucleus_mask": bool(np.any(np.asarray(nucleus_labels) > 0)),
        }
    )
    out.write_h5ad(par["output"], compression="gzip")


## VIASH START
par = {
    "input_image": "corrected_image.npy",
    "input_labels": "segmentation_labels.npy",
    "input_nucleus_labels": "segmentation_nucleus_labels.npy",
    "input_markers": "corrected_markers.json",
    "marker_compartments": None,
    "nuclear_threshold": 1.2,
    "cytoplasmic_threshold": 0.8,
    "output": "metrics_marker_characterisation.h5ad",
}
meta = {"name": "marker_characterisation", "resources_dir": "src/utils"}
## VIASH END

# Shared helpers from src/utils, staged next to the script by Viash. Imported
# here rather than at the top because `meta` -- the only location both the
# executable and the nextflow runner provide -- is defined by the block above.
sys.path.insert(0, meta["resources_dir"])
from metric_annotations import score_uns  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input_image", required=True)
    ap.add_argument("--input_labels", required=True)
    ap.add_argument("--input_nucleus_labels", required=True)
    ap.add_argument("--input_markers", default=None)
    ap.add_argument("--marker_compartments", default=None)
    ap.add_argument("--nuclear_threshold", type=float, default=1.2)
    ap.add_argument("--cytoplasmic_threshold", type=float, default=0.8)
    ap.add_argument("--output", required=True)
    run(vars(ap.parse_args()))


if __name__ == "__main__":
    if "par" in globals():
        run(par)
    else:
        main()
