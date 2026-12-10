"""Smoke test shared by every methods_protein_aggregation component."""

import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np

## VIASH START
meta = {
    "name": "mean_intensity_aggregation",
    "executable": "target/executable/methods_protein_aggregation/mean_intensity_aggregation/mean_intensity_aggregation",
    "resources_dir": "src/testing",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
import isp_fixtures  # noqa: E402

name = meta["name"]
work = Path("test_work")
work.mkdir(exist_ok=True)

image_path = work / "corrected_image.npy"
labels_path = work / "segmentation_labels.npy"
markers_path = work / "corrected_markers.json"
output_path = work / "cell_by_protein.h5ad"

image = isp_fixtures.make_image(image_path)
labels = isp_fixtures.make_labels(labels_path)
markers = isp_fixtures.make_markers_json(markers_path)
n_objects = int(labels.max())

print(f">> Running {name}", flush=True)
subprocess.run(
    [
        meta["executable"],
        "--input_image", str(image_path),
        "--input_labels", str(labels_path),
        "--input_markers", str(markers_path),
        "--output", str(output_path),
    ],
    check=True,
)

print(">> Checking output file exists", flush=True)
assert output_path.exists(), "cell_by_protein.h5ad was not written"

print(">> Checking the cell-by-protein contract", flush=True)
adata = ad.read_h5ad(output_path)
assert adata.shape == (n_objects, len(markers)), (
    f"expected {n_objects} cells x {len(markers)} markers, got {adata.shape}"
)
assert list(adata.var_names) == markers, f"marker names were not preserved: {list(adata.var_names)}"
assert "counts" in adata.layers, "layers['counts'] is required by the downstream QC and metric components"
assert np.allclose(adata.layers["counts"], adata.X), "layers['counts'] should mirror X on aggregation output"
assert np.isfinite(adata.X).all(), "aggregated intensities contain NaN or infinite values"
assert (adata.X >= 0).all(), "aggregated intensities should not be negative"

for col in ["cell_id", "area", "centroid_y", "centroid_x"]:
    assert col in adata.obs.columns, f"obs['{col}'] is required by downstream components"

print(">> Checking areas against the fixture", flush=True)
expected_areas = np.bincount(labels.ravel())[1:]
assert np.array_equal(adata.obs["area"].to_numpy().astype(int), expected_areas), (
    "reported cell areas do not match the fixture label mask"
)

print(">> Checking the aggregation statistic", flush=True)
statistic = adata.uns["aggregation"]["statistic"]
assert adata.uns["aggregation"]["method"] == name

INTENSITY_STATISTICS = {"mean": np.mean, "sum": np.sum, "median": np.median}

if statistic in INTENSITY_STATISTICS:
    # Recompute the expected value for the first object and first channel
    # directly from the fixture, so a mislabelled statistic cannot pass.
    pixels = image[0][labels == 1]
    expected = INTENSITY_STATISTICS[statistic](pixels)
    assert np.isclose(adata.X[0, 0], expected, rtol=1e-4), (
        f"{name} reports statistic '{statistic}' but the value for cell 1, marker 0 "
        f"is {adata.X[0, 0]}, expected {expected}"
    )

elif statistic == "nimbus_confidence":
    assert (adata.X <= 1.0).all(), "Nimbus confidence scores must lie in [0, 1]"

    def nimbus_run(image_file, labels_file, markers_file, output_file, *extra):
        subprocess.run(
            [
                meta["executable"],
                "--input_image", str(image_file),
                "--input_labels", str(labels_file),
                "--input_markers", str(markers_file),
                "--test_time_augmentation", "false",  # keeps CPU runs short
                "--output", str(output_file),
                *extra,
            ],
            check=True,
        )
        return ad.read_h5ad(output_file)

    def check_rescale(agg, factor, source):
        assert agg["rescale_source"] == source and np.isclose(agg["rescale_factor"], factor), (
            f"expected a rescale by {factor} from {source}, got "
            f"{agg['rescale_factor']} from {agg['rescale_source']}"
        )

    # The run above passed no pixel size, so Nimbus's own 20x assumption applies.
    print(">> Checking the fallback rescale when no pixel size is known", flush=True)
    check_rescale(adata.uns["aggregation"], 0.5, "default_magnification")

    def check_separation(p_adata, positive, what):
        for marker in ["A", "B"]:
            scores = p_adata[:, marker].X.ravel()
            pos, neg = scores[positive[marker]], scores[~positive[marker]]
            # 0.5 is Nimbus's own positivity threshold. Requiring it on both
            # sides also fails if the checkpoint did not load.
            assert pos.min() > 0.5 > neg.max(), (
                f"{what}, marker {marker}: positive cells scored {np.round(pos, 3)}, "
                f"negative cells {np.round(neg, 3)}; expected all positives > 0.5 > all negatives"
            )

    # The 64x64 fixture is too small for Nimbus to separate anything, so check
    # the calls themselves on a fixture with known positive and negative cells.
    # At exemplar-001's 0.65 um/px, the 192 px image goes
    # to the model at 156 px. That is not a multiple of 16, which upstream
    # Nimbus returns cropped and then stretches back, misplacing every cell's
    # prediction; this is what the input padding exists for.
    print(">> Checking Nimbus separates known positive from negative cells", flush=True)
    p_image, p_labels, p_markers, positive = isp_fixtures.make_positivity_fixture(
        work / "positivity_image.npy", work / "positivity_labels.npy", work / "positivity_markers.json"
    )
    p_adata = nimbus_run(
        work / "positivity_image.npy", work / "positivity_labels.npy",
        work / "positivity_markers.json", work / "positivity.h5ad", "--pixel_size_um", "0.65",
    )
    check_rescale(p_adata.uns["aggregation"], 0.65 / 0.8, "pixel_size_um")
    assert p_adata.shape == (int(p_labels.max()), len(p_markers))
    check_separation(p_adata, positive, "rescaled to 156 px")

    # Without a rescale, a side that is not a multiple of 16 made upstream
    # predict_fovs fail outright on the shape mismatch.
    print(">> Checking an image whose side is not a multiple of 16", flush=True)
    np.save(work / "padded_image.npy", np.pad(p_image, ((0, 0), (0, 8), (0, 8))))
    np.save(work / "padded_labels.npy", np.pad(p_labels, ((0, 8), (0, 8))))
    padded = nimbus_run(
        work / "padded_image.npy", work / "padded_labels.npy",
        work / "positivity_markers.json", work / "padded.h5ad", "--pixel_size_um", "0.8",
    )
    check_rescale(padded.uns["aggregation"], 1.0, "pixel_size_um")
    check_separation(padded, positive, "200 px, no rescale")

    # --magnification is the fallback for datasets without a pixel size; a known
    # pixel size wins over it, since run_benchmark passes one whenever it can.
    print(">> Checking the precedence of --pixel_size_um over --magnification", flush=True)
    rescaled = nimbus_run(image_path, labels_path, markers_path, work / "rescaled.h5ad", "--magnification", "10")
    check_rescale(rescaled.uns["aggregation"], 1.0, "magnification")
    rescaled = nimbus_run(image_path, labels_path, markers_path, work / "rescaled.h5ad",
                          "--magnification", "10", "--pixel_size_um", "1.6")
    check_rescale(rescaled.uns["aggregation"], 2.0, "pixel_size_um")

else:
    raise AssertionError(
        f"{name} reports unknown statistic '{statistic}'; add a check for it to test_aggregation.py"
    )

print(">> Rejecting an image/labels shape mismatch", flush=True)
bad_labels_path = work / "bad_labels.npy"
np.save(bad_labels_path, labels[:32, :32])
bad = subprocess.run(
    [
        meta["executable"],
        "--input_image", str(image_path),
        "--input_labels", str(bad_labels_path),
        "--input_markers", str(markers_path),
        "--output", str(work / "bad.h5ad"),
    ],
    capture_output=True,
    text=True,
)
assert bad.returncode != 0, "aggregating an image and label mask of different shapes must fail"

print(">> All checks passed", flush=True)
