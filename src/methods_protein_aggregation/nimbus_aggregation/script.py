import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from skimage.measure import regionprops_table

## VIASH START
par = {
    "input_image": "corrected_image.npy",
    "input_labels": "segmentation_labels.npy",
    "input_markers": "corrected_markers.json",
    "output": "cell_by_protein.h5ad",
    "pixel_size_um": None,
    "magnification": None,
    "model_pixel_size": 0.8,
    "normalization_quantile": 0.999,
    "test_time_augmentation": True,
    "batch_size": 4,
    "device": "auto",
}
meta = {"name": "nimbus_aggregation"}
## VIASH END

# Pinned so a run is reproducible and needs no network: Nimbus's default
# checkpoint="latest" re-resolves against the Hugging Face Hub on every call.
# The Docker image downloads this exact file at build time (config.vsh.yaml).
NIMBUS_REPO_ID = "JLrumberger/Nimbus-Inference"
NIMBUS_REVISION = "3affc9e774d68408701e44ed6136b1e13503c639"
NIMBUS_CHECKPOINT = "V1.pt"

# Nimbus.__init__ default. The released checkpoint was trained on images resized
# to half their size per axis ("20x" -> "10x"), and predict_fovs rescales by
# model_magnification / magnification.
MODEL_MAGNIFICATION = 10

# Nimbus-Inference's MultiplexDataset default, used when nothing says what the
# pixel size is.
DEFAULT_MAGNIFICATION = 20

# In its single-pass path (inputs up to 1024 px), the V1 U-Net returns only the
# largest multiple of 16 that fits in each dimension: 156 px in, 144 px out.
UNET_MULTIPLE = 16


def _resolve_scale(par):
    """How much to resize the image before Nimbus sees it, and on what grounds.

    In order of precedence: --pixel_size_um (which run_benchmark passes from the
    dataset's state.yaml), --magnification, and finally Nimbus's own assumption
    of a 20x acquisition. A pixel size p rescales by p / --model_pixel_size, so a
    cell covers as many model pixels as it did in Nimbus's training data.

    Returns ``(factor, source, input_pixel_size_um)``.
    """
    model_pixel_size = par["model_pixel_size"]
    if not model_pixel_size > 0:
        raise ValueError(f"--model_pixel_size must be positive, got {model_pixel_size}.")

    if par.get("pixel_size_um") is not None:
        pixel_size = float(par["pixel_size_um"])
        if not (np.isfinite(pixel_size) and pixel_size > 0):
            raise ValueError(f"--pixel_size_um must be a positive number of micrometres, got {pixel_size}.")
        return pixel_size / model_pixel_size, "pixel_size_um", pixel_size
    if par.get("magnification") is not None:
        if not par["magnification"] > 0:
            raise ValueError(f"--magnification must be positive, got {par['magnification']}.")
        return MODEL_MAGNIFICATION / par["magnification"], "magnification", None
    print(
        "WARNING: neither --pixel_size_um nor --magnification given; assuming a "
        f"{DEFAULT_MAGNIFICATION}x acquisition, as Nimbus does.",
        flush=True,
    )
    return MODEL_MAGNIFICATION / DEFAULT_MAGNIFICATION, "default_magnification", None


def _load_markers(path, n_channels):
    with open(path) as f:
        data = json.load(f)
    if isinstance(data, dict):
        markers = data.get("markers") or data.get("channels") or data.get("marker_names")
    else:
        markers = data
    if markers is None or len(markers) != n_channels:
        markers = [f"marker_{i}" for i in range(n_channels)]
    return [str(x) for x in markers]


def _ensure_cyx(image):
    image = np.asarray(image)
    if image.ndim != 3:
        raise ValueError(f"Expected 3D image array, got shape {image.shape}.")
    return image


def _obs_from_labels(labels):
    props = regionprops_table(
        labels.astype(np.int64),
        properties=("label", "area", "centroid"),
    )
    obs = pd.DataFrame(props)
    obs = obs.rename(columns={"centroid-0": "centroid_y", "centroid-1": "centroid_x"})
    obs["cell_id"] = obs["label"].astype(str)
    obs.index = obs["cell_id"].astype(str)
    return obs


def _normalization_factor(channel, quantile):
    """Per-channel normalization factor, as nimbus_inference.utils computes it.

    `calculate_normalization` takes the quantile over strictly positive pixels,
    and `prepare_normalization_dict` replaces a channel with no usable value by
    1e-8. With a single field of view the mean over FOVs is that one value.
    """
    foreground = channel[channel > 0]
    if foreground.size == 0:
        return 1e-8
    value = float(np.quantile(foreground, quantile))
    return value if np.isfinite(value) and value > 0 else 1e-8


class _InMemoryDataset:
    """The slice of nimbus_inference.utils.MultiplexDataset that predict_fovs uses.

    MultiplexDataset only reads TIFF/OME-TIFF files from disk. This stand-in serves
    the already-loaded arrays instead, so the inference itself stays Nimbus's own
    `predict_fovs` (rescaling, test-time augmentation, per-cell mean) rather than a
    re-implementation of it. Channels are keyed by position, because predict_fovs
    builds a DataFrame with one column per channel and marker names need not be
    unique.
    """

    fov = "fov_0"

    def __init__(self, image, labels, scale, quantile):
        self.fov_paths = [self.fov]
        self.fovs = [self.fov]
        self.channels = [f"c{i}" for i in range(image.shape[0])]
        # predict_fovs resizes by model_magnification / magnification, so the
        # factor is expressed as the magnification that produces it. Exactly
        # the model's own when no resize is wanted, which skips the resize.
        self.magnification = (
            MODEL_MAGNIFICATION if np.isclose(scale, 1.0, rtol=0, atol=1e-9) else MODEL_MAGNIFICATION / scale
        )
        self.clip_values = (0, 2)  # stored by Nimbus, never applied at inference
        self._image = image
        self._labels = labels
        self.normalization_dict = {
            key: _normalization_factor(image[i].astype(np.float32), quantile)
            for i, key in enumerate(self.channels)
        }

    def get_segmentation(self, fov):
        return self._labels.astype(np.uint32)

    def get_channel_normalized(self, fov, channel):
        # Same arithmetic as MultiplexDataset.get_channel_normalized.
        img = self._image[self.channels.index(channel)].astype(np.float32)
        img /= self.normalization_dict[channel]
        return img.clip(0, 1)


def _ensure_checkpoint():
    """Return the pinned checkpoint name, downloading it if it is not installed.

    Nimbus only loads named checkpoints from its package `assets` directory.
    In the Docker image the file is already there; under the native engine the
    first run fetches it at the pinned revision.
    """
    import nimbus_inference

    assets = Path(nimbus_inference.__file__).resolve().parent / "assets"
    if not (assets / NIMBUS_CHECKPOINT).exists():
        from huggingface_hub import hf_hub_download

        assets.mkdir(parents=True, exist_ok=True)
        print(f"Downloading Nimbus checkpoint {NIMBUS_CHECKPOINT} to {assets}", flush=True)
        hf_hub_download(
            repo_id=NIMBUS_REPO_ID,
            filename=NIMBUS_CHECKPOINT,
            revision=NIMBUS_REVISION,
            local_dir=str(assets),
        )
    return NIMBUS_CHECKPOINT


def _pad_single_pass_inputs(nimbus):
    """Make Nimbus's single-pass prediction cover the whole input.

    Upstream, an input of up to 1024 px whose sides are not multiples of 16
    comes back smaller than it went in. Without a rescale predict_fovs then
    fails on the shape mismatch; with one, it resizes the short map back to the
    image, stretching it, so predictions land up to a few pixels off their cells
    and scores drop without any error. Padding the input to the next multiple
    (reflect, as Nimbus's own tiler pads) and cropping the prediction back
    keeps it aligned. Inputs that are already multiples, and the tiled path
    for larger images, are passed through untouched.
    """
    original = nimbus.predict_segmentation

    def predict_segmentation(input_data):
        h, w = input_data.shape[-2:]
        pad_h, pad_w = -h % UNET_MULTIPLE, -w % UNET_MULTIPLE
        single_pass = np.all(np.greater_equal(nimbus.input_shape, (h, w)))
        if not single_pass or (pad_h == 0 and pad_w == 0):
            return original(input_data)
        data = input_data.cpu().numpy() if hasattr(input_data, "cpu") else np.asarray(input_data)
        padded = np.pad(data, ((0, 0), (0, 0), (0, pad_h), (0, pad_w)), mode="reflect")
        return original(padded)[..., :h, :w]

    nimbus.predict_segmentation = predict_segmentation


def _predict(image, labels, label_ids, scale, par):
    from nimbus_inference.nimbus import Nimbus
    from nimbus_inference.utils import predict_fovs

    h, w = labels.shape
    if int(h * scale) < 1 or int(w * scale) < 1:
        raise ValueError(f"A {h}x{w} image rescaled by {scale:.4g} has no pixels left.")
    print(f"Rescaling the image by {scale:.4g} for Nimbus", flush=True)
    dataset = _InMemoryDataset(image, labels, scale=scale, quantile=par["normalization_quantile"])
    nimbus = Nimbus(
        dataset=dataset,
        output_dir="",
        save_predictions=False,
        batch_size=par["batch_size"],
        test_time_aug=par["test_time_augmentation"],
        model_magnification=MODEL_MAGNIFICATION,
        device=par["device"],
        checkpoint=_ensure_checkpoint(),
    )
    _pad_single_pass_inputs(nimbus)
    print(f"Running Nimbus on {nimbus.device}", flush=True)
    cell_table = predict_fovs(
        nimbus=nimbus,
        dataset=dataset,
        output_dir="",
        save_predictions=False,
        batch_size=par["batch_size"],
        test_time_augmentation=par["test_time_augmentation"],
    )

    # predict_fovs returns one row per label present in the mask; align it to obs
    # rather than trusting both sides to be sorted the same way.
    cell_table = cell_table.set_index(cell_table["label"].astype(np.int64))
    missing = np.setdiff1d(label_ids, cell_table.index.to_numpy())
    if missing.size:
        raise RuntimeError(f"Nimbus returned no prediction for {missing.size} labels, e.g. {missing[:5].tolist()}.")
    X = cell_table.loc[label_ids, dataset.channels].to_numpy(dtype=np.float64)
    factors = [dataset.normalization_dict[c] for c in dataset.channels]
    return X, factors, str(nimbus.device)


def run(par):
    image = _ensure_cyx(np.load(par["input_image"]))
    labels = np.asarray(np.load(par["input_labels"])).astype(np.int64)

    if image.shape[1:] != labels.shape:
        raise ValueError(f"Image spatial shape {image.shape[1:]} does not match labels shape {labels.shape}.")
    if not 0.0 < par["normalization_quantile"] <= 1.0:
        raise ValueError(f"--normalization_quantile must be in (0, 1], got {par['normalization_quantile']}.")
    if par["batch_size"] < 1:
        raise ValueError(f"--batch_size must be at least 1, got {par['batch_size']}.")

    markers = _load_markers(par["input_markers"], image.shape[0])
    scale, scale_source, input_pixel_size = _resolve_scale(par)
    obs = _obs_from_labels(labels)
    label_ids = obs["label"].astype(np.int64).to_numpy()

    if len(label_ids):
        X, factors, device = _predict(image, labels, label_ids, scale, par)
    else:
        print("Label mask has no objects; writing an empty matrix without running Nimbus.", flush=True)
        X = np.zeros((0, len(markers)), dtype=np.float64)
        factors = [_normalization_factor(image[i].astype(np.float32), par["normalization_quantile"])
                   for i in range(image.shape[0])]
        device = "none"

    if not np.isfinite(X).all():
        raise RuntimeError("Nimbus produced non-finite confidence scores.")

    adata = ad.AnnData(
        X=X.astype(np.float32),
        obs=obs.drop(columns=["label"]),
        var=pd.DataFrame(index=markers),
    )
    adata.var["nimbus_normalization_factor"] = np.asarray(factors, dtype=float)
    adata.layers["counts"] = adata.X.copy()
    adata.uns["aggregation"] = {
        "method": meta["name"],
        "statistic": "nimbus_confidence",
        "description": (
            "Mean per-cell Nimbus marker-positivity confidence in [0, 1], not an intensity. "
            "Nimbus scores each channel from the image and the segmentation boundary map "
            "and averages its pixel-wise prediction over each cell."
        ),
        "checkpoint": NIMBUS_CHECKPOINT,
        "checkpoint_repo": NIMBUS_REPO_ID,
        "checkpoint_revision": NIMBUS_REVISION,
        # How the image was resized for the model, and why.
        "rescale_factor": float(scale),
        "rescale_source": scale_source,
        "input_pixel_size_um": input_pixel_size,
        "model_pixel_size_um": float(par["model_pixel_size"]),
        "magnification": par["magnification"],
        "model_magnification": MODEL_MAGNIFICATION,
        "normalization_quantile": float(par["normalization_quantile"]),
        "test_time_augmentation": bool(par["test_time_augmentation"]),
        "batch_size": int(par["batch_size"]),
        "device": device,
        "input_image": str(par["input_image"]),
        "input_labels": str(par["input_labels"]),
        "n_labels": int(len(obs)),
        "n_markers": int(len(markers)),
    }
    # h5ad cannot store None; an unset field is left out instead.
    adata.uns["aggregation"] = {k: v for k, v in adata.uns["aggregation"].items() if v is not None}

    Path(par["output"]).parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(par["output"])


if __name__ == "__main__":
    run(par)
