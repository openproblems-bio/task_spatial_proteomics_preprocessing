import json
import sys

import numpy as np
import spatialdata as sd
from steinbock.preprocessing.imc import filter_hot_pixels as steinbock_filter_hot_pixels


def _as_bool(x) -> bool:
    if isinstance(x, bool):
        return x
    if x is None:
        return False
    return str(x).lower() in ["true", "1", "yes", "y"]


def filter_hot_pixels(x: np.ndarray, threshold: float) -> tuple[np.ndarray, int]:
    """Run steinbock's hot-pixel filter on one channel.

    steinbock compares every pixel with the maximum of its eight neighbours
    (mirrored at the border) and replaces it by that maximum when it is brighter
    by more than `threshold`. Its footprint is (1, 3, 3), so it expects a
    channel-y-x stack: the channel is passed as a stack of one, which keeps the
    memory to one channel at a time. Returns the filtered channel and the number
    of pixels replaced.
    """
    filtered = steinbock_filter_hot_pixels(x[np.newaxis], threshold)[0]
    # A replaced pixel always drops strictly (it exceeded its replacement by more
    # than threshold >= 0), so the changed pixels are exactly the replaced ones.
    return filtered, int(np.count_nonzero(filtered != x))


def run(par: dict):
    input_zarr = par["input_zarr"]
    image_key = par.get("image_key")
    rescale_max = _as_bool(par.get("rescale_max", False))
    threshold = par.get("hot_pixel_threshold")
    threshold = 50.0 if threshold is None else float(threshold)
    output_image = par["output_image"]
    output_markers = par["output_markers"]

    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError(f"--hot_pixel_threshold must be a finite value >= 0, got {threshold}")

    sdata = sd.read_zarr(input_zarr)
    # by dim name, full resolution, transform recorded: see src/utils/spatialdata_io.py
    img_np, markers, image_key, image_grid = read_image(sdata, image_key)

    corrected = np.empty(img_np.shape, dtype=np.float32)
    n_replaced = []

    for c in range(img_np.shape[0]):
        # Same sanitising as no_image_correction, so the two differ by the filter alone.
        x = np.nan_to_num(img_np[c].astype(np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        x[x < 0] = 0

        x, n = filter_hot_pixels(x, threshold)
        n_replaced.append(n)

        if rescale_max:
            mx = float(np.max(x))
            if mx > 0:
                x = x / mx

        corrected[c] = x

    np.save(output_image, corrected)

    with open(output_markers, "w") as f:
        json.dump(
            {
                "method": "hot_pixel_image_correction",
                "image_key": image_key,
                "markers": markers,
                "grid": image_grid.to_json(),
                "background_percentile": None,
                "hot_pixel_threshold": threshold,
                # per channel, in the order of "markers"
                "hot_pixels_replaced": n_replaced,
                "rescale_max": rescale_max,
            },
            f,
            indent=2,
        )


## VIASH START
par = {
    "input_zarr": "input.zarr",
    "image_key": None,
    "hot_pixel_threshold": 50.0,
    "rescale_max": False,
    "output_image": "corrected_image.npy",
    "output_markers": "markers.json",
}
meta = {"name": "hot_pixel_image_correction", "resources_dir": "src/utils"}
## VIASH END

# Shared helpers from src/utils, staged next to the script by Viash. Imported
# here rather than at the top because `meta` -- the only location both the
# executable and the nextflow runner provide -- is defined by the block above.
sys.path.insert(0, meta["resources_dir"])
from spatialdata_io import read_image  # noqa: E402

if __name__ == "__main__":
    run(par)
