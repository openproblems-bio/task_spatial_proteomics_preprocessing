"""Smoke test for the marker characterisation component.

Builds its own image: nuclear channels bright only inside the nuclei, CD45 only
in the rest of each cell, so the expected compartments are known exactly.
"""

import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np

## VIASH START
meta = {
    "name": "marker_characterisation",
    "executable": "target/executable/metrics_proteomics/marker_characterisation/marker_characterisation",
    "resources_dir": "src/testing",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
import isp_fixtures  # noqa: E402

name = meta["name"]
work = Path("test_work")
work.mkdir(exist_ok=True)

markers = list(isp_fixtures.MARKERS)  # DNA_1, DNA_2, CD45, ECAD
labels = isp_fixtures.build_labels()
# Nuclei: each cell's pixels within 2 px of its centre, keeping the cell's id.
yy, xx = np.ogrid[: labels.shape[0], : labels.shape[1]]
nuclei = np.zeros_like(labels)
for i, (cy, cx, radius) in enumerate(isp_fixtures._BLOBS, start=1):
    nuclei[((yy - cy) ** 2 + (xx - cx) ** 2 <= min(2, radius - 1) ** 2) & (labels == i)] = i

rng = np.random.default_rng(0)
image = (rng.random((len(markers),) + labels.shape) * 5.0).astype(np.float32)
image[0][nuclei > 0] += 500.0
image[1][nuclei > 0] += 480.0
image[2][(labels > 0) & (nuclei == 0)] += 300.0
image[3] += 50.0

image_path = work / "corrected_image.npy"
labels_path = work / "segmentation_labels.npy"
nuclei_path = work / "segmentation_nucleus_labels.npy"
empty_path = work / "no_nucleus_labels.npy"
markers_path = work / "corrected_markers.json"
np.save(image_path, image)
np.save(labels_path, labels)
np.save(nuclei_path, nuclei)
np.save(empty_path, np.zeros_like(labels))
isp_fixtures.make_markers_json(markers_path, markers)


def run(output, nucleus_labels, *extra):
    subprocess.run(
        [
            meta["executable"],
            "--input_image", str(image_path),
            "--input_labels", str(labels_path),
            "--input_nucleus_labels", str(nucleus_labels),
            "--input_markers", str(markers_path),
            "--output", str(output),
            *extra,
        ],
        check=True,
    )
    out = ad.read_h5ad(output)
    ids = [str(x) for x in out.uns["metric_ids"]]
    values = np.asarray(out.uns["metric_values"], dtype=float)
    assert len(ids) == len(values) and len(set(ids)) == len(ids)
    assert out.uns["metric_group"] == name
    return out, dict(zip(ids, values))


print(f">> Running {name} with expected compartments", flush=True)
out, reported = run(
    work / "metrics.h5ad", nuclei_path,
    "--marker_compartments", "DNA_1:nuclear,DNA_2:nuclear,CD45:membrane",
)
assert set(reported) == {"median_nuclear_enrichment", "hpa_localisation_agreement"}, reported
enrichment = np.asarray(out.uns["nuclear_enrichment"], dtype=float)
assert enrichment[0] > 1.2 and enrichment[1] > 1.2, f"DNA channels should be nuclear: {enrichment}"
assert enrichment[2] < 0.8, f"CD45 should be outside the nucleus: {enrichment}"
assert 0.8 < enrichment[3] < 1.2, f"uniform ECAD should be neither: {enrichment}"
assert reported["hpa_localisation_agreement"] == 1.0, reported
assert np.isfinite(reported["median_nuclear_enrichment"])

print(">> A wrong expectation lowers the agreement", flush=True)
_, wrong = run(
    work / "metrics_wrong.h5ad", nuclei_path,
    "--marker_compartments", "DNA_1:nuclear,CD45:nuclear",
)
assert wrong["hpa_localisation_agreement"] == 0.5, wrong

print(">> Without compartments the agreement is NaN", flush=True)
_, unset = run(work / "metrics_unset.h5ad", nuclei_path)
assert not np.isfinite(unset["hpa_localisation_agreement"])
assert np.isclose(unset["median_nuclear_enrichment"], reported["median_nuclear_enrichment"])

print(">> Without a nucleus mask both are NaN", flush=True)
_, no_mask = run(
    work / "metrics_no_mask.h5ad", empty_path,
    "--marker_compartments", "DNA_1:nuclear",
)
assert not np.isfinite(no_mask["median_nuclear_enrichment"])
assert not np.isfinite(no_mask["hpa_localisation_agreement"])

print(">> Rejecting an unknown compartment", flush=True)
bad = subprocess.run(
    [
        meta["executable"],
        "--input_image", str(image_path),
        "--input_labels", str(labels_path),
        "--input_nucleus_labels", str(nuclei_path),
        "--input_markers", str(markers_path),
        "--marker_compartments", "DNA_1:mitochondrial",
        "--output", str(work / "bad.h5ad"),
    ],
)
assert bad.returncode != 0, "an unknown compartment should fail"

print(">> All checks passed", flush=True)
