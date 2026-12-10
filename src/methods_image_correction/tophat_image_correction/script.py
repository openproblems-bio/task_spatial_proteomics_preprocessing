import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import spatialdata as sd
from skimage.morphology import disk, white_tophat

def _as_bool(x) -> bool:
    if isinstance(x, bool):
        return x
    if x is None:
        return False
    return str(x).lower() in ["true", "1", "yes", "y"]


def pixel_size_um(sdata, affine: np.ndarray) -> float | None:
    """Size of one image pixel in micrometers, or None if the store does not state it.

    `micrometers_per_unit` is the size of one unit of the coordinate system;
    the image's own transform says how many units one pixel covers.
    """
    per_unit = sdata.attrs.get("micrometers_per_unit")
    if per_unit is None:
        return None
    units_x = float(np.hypot(affine[0, 0], affine[1, 0]))
    units_y = float(np.hypot(affine[0, 1], affine[1, 1]))
    if not np.isclose(units_x, units_y, rtol=0.01):
        raise ValueError(
            f"Pixels are not square ({units_x} by {units_y} units); a disk radius in micrometers is undefined."
        )
    return float(per_unit) * units_x


def tophat_channel(plane: np.ndarray, radius_px: int) -> np.ndarray:
    """White top-hat of one channel: the plane minus its opening with a disk."""
    plane = np.nan_to_num(plane.astype(np.float32, copy=False), nan=0.0, posinf=0.0, neginf=0.0)
    plane[plane < 0] = 0
    corrected = white_tophat(plane, disk(radius_px))
    return np.clip(corrected, 0, None).astype(np.float32, copy=False)


def run(par: dict, meta: dict):
    input_zarr = par["input_zarr"]
    image_key = par.get("image_key")
    rescale_max = _as_bool(par.get("rescale_max", False))
    radius_um = float(par.get("tophat_radius_um", 10.0))
    radius_px_fallback = int(par.get("tophat_radius_px", 20))
    output_image = par["output_image"]
    output_markers = par["output_markers"]
    if radius_um <= 0 or radius_px_fallback < 1:
        raise ValueError("The top-hat radius must be positive.")

    sdata = sd.read_zarr(input_zarr)
    # by dim name, full resolution, transform recorded: see src/utils/spatialdata_io.py
    img_np, markers, image_key, image_grid = read_image(sdata, image_key)

    pixel_um = pixel_size_um(sdata, image_grid.affine)
    if pixel_um is not None:
        radius_unit = "micrometers"
        radius_px = max(1, round(radius_um / pixel_um))
    else:
        # No physical scale in the store: say so instead of guessing one.
        radius_unit = "pixels (store has no micrometers_per_unit)"
        radius_px = radius_px_fallback
        print(
            f"WARNING: store has no micrometers_per_unit; using tophat_radius_px = {radius_px} px.",
            flush=True,
        )
    print(f"Top-hat radius {radius_px} px", flush=True)

    # Channels are independent and the filters release the GIL, so use the cpus given.
    workers = max(1, int(meta.get("cpus") or 1))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        planes = list(pool.map(lambda plane: tophat_channel(plane, radius_px), img_np))
    corrected = np.stack(planes).astype(np.float32, copy=False)

    if rescale_max:
        for c in range(corrected.shape[0]):
            mx = float(np.max(corrected[c]))
            if mx > 0:
                corrected[c] = corrected[c] / mx

    np.save(output_image, corrected)

    with open(output_markers, "w") as f:
        json.dump(
            {
                "method": "tophat_image_correction",
                "image_key": image_key,
                "markers": markers,
                "grid": image_grid.to_json(),
                "background_percentile": None,
                "rescale_max": rescale_max,
                "tophat_radius_unit": radius_unit,
                "tophat_radius_um": radius_um if pixel_um is not None else None,
                "pixel_size_um": pixel_um,
                "tophat_radius_px": radius_px,
            },
            f,
            indent=2,
        )


## VIASH START
par = {
    "input_zarr": "input.zarr",
    "image_key": None,
    "rescale_max": False,
    "tophat_radius_um": 10.0,
    "tophat_radius_px": 20,
    "output_image": "corrected_image.npy",
    "output_markers": "markers.json",
}
meta = {"name": "tophat_image_correction", "resources_dir": "src/utils", "cpus": None}
## VIASH END

# Shared helpers from src/utils, staged next to the script by Viash. Imported
# here rather than at the top because `meta` -- the only location both the
# executable and the nextflow runner provide -- is defined by the block above.
sys.path.insert(0, meta["resources_dir"])
from spatialdata_io import read_image  # noqa: E402

if __name__ == "__main__":
    run(par, meta)
