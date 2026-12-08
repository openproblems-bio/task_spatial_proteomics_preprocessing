"""Hot-pixel specific checks; the shared smoke test covers the API contract."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

## VIASH START
meta = {
    "name": "hot_pixel_image_correction",
    "executable": "target/executable/methods_image_correction/hot_pixel_image_correction/hot_pixel_image_correction",
    "resources_dir": "src/testing",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
import isp_fixtures  # noqa: E402

work = Path("test_work_hot_pixels")
work.mkdir(exist_ok=True)

THRESHOLD = 50.0


def max_neighbour(img: np.ndarray, c: int, y: int, x: int) -> float:
    """Brightest of the eight neighbours, mirrored at the border like the method."""
    padded = np.pad(img[c], 1, mode="reflect")  # numpy "reflect" == scipy "mirror"
    window = padded[y : y + 3, x : x + 3].copy()
    window[1, 1] = -np.inf
    return float(window.max())


print(">> Building a fixture with planted hot pixels", flush=True)
raw = isp_fixtures.build_image()
# (channel, y, x, value above the brightest neighbour)
hot = [
    (0, 3, 40, 1000.0),  # in background, far from any blob
    (2, 0, 0, 800.0),  # image corner: exercises the mirrored border
    (3, 60, 5, 400.0),  # on the illumination gradient
]
for c, y, x, excess in hot:
    raw[c, y, x] = max_neighbour(raw, c, y, x) + excess
# Just below the threshold: a bright pixel, but not a hot one.
c_keep, y_keep, x_keep = 2, 50, 30
raw[c_keep, y_keep, x_keep] = max_neighbour(raw, c_keep, y_keep, x_keep) + THRESHOLD - 1.0

zarr_path = work / "hot.zarr"
import spatialdata as sd  # noqa: E402
from spatialdata.models import Image2DModel  # noqa: E402

sd.SpatialData(
    images={
        "fixture_image": Image2DModel.parse(
            raw, dims=("c", "y", "x"), c_coords=list(isp_fixtures.MARKERS)
        )
    }
).write(zarr_path)


def run(name: str, *extra: str):
    image_path = work / f"{name}.npy"
    markers_path = work / f"{name}.json"
    subprocess.run(
        [
            meta["executable"],
            "--input_zarr", str(zarr_path),
            "--image_key", "fixture_image",
            "--output_image", str(image_path),
            "--output_markers", str(markers_path),
            *extra,
        ],
        check=True,
    )
    with markers_path.open() as f:
        return np.load(image_path), json.load(f)


print(f">> Running {meta['name']} with --hot_pixel_threshold {THRESHOLD}", flush=True)
out, markers = run("filtered", "--hot_pixel_threshold", str(THRESHOLD))

print(">> Checking every planted hot pixel is clipped to its brightest neighbour", flush=True)
for c, y, x, _ in hot:
    expected = max_neighbour(raw, c, y, x)
    assert np.isclose(out[c, y, x], expected), (
        f"hot pixel at channel {c} ({y}, {x}) is {out[c, y, x]}, expected {expected}"
    )

print(">> Checking nothing else changed", flush=True)
mask = np.ones(raw.shape, dtype=bool)
for c, y, x, _ in hot:
    mask[c, y, x] = False
assert np.array_equal(out[mask], raw[mask]), (
    "pixels other than the planted hot pixels changed, including the sub-threshold "
    "pixel and the blob edges"
)

print(">> Checking the per-channel replacement counts", flush=True)
expected_counts = [sum(h[0] == c for h in hot) for c in range(raw.shape[0])]
assert markers["hot_pixels_replaced"] == expected_counts, markers["hot_pixels_replaced"]
assert markers["hot_pixel_threshold"] == THRESHOLD

print(">> Checking a threshold above every spike leaves the image untouched", flush=True)
untouched, markers_high = run("untouched", "--hot_pixel_threshold", "1e6")
assert np.array_equal(untouched, raw), "a threshold of 1e6 should change nothing"
assert markers_high["hot_pixels_replaced"] == [0] * raw.shape[0]

print(">> Checking a negative threshold is refused", flush=True)
result = subprocess.run(
    [
        meta["executable"],
        "--input_zarr", str(zarr_path),
        "--hot_pixel_threshold", "-1",
        "--output_image", str(work / "negative.npy"),
        "--output_markers", str(work / "negative.json"),
    ],
)
assert result.returncode != 0, "a negative --hot_pixel_threshold should fail"

print(">> All checks passed", flush=True)
