import os
from pathlib import Path

import numpy as np

TOKEN_VAR = "HF_TOKEN"
# The released torch-mesmer weights, pinned to one revision of the Hugging Face
# repository so that a later upload cannot change the results.
WEIGHTS_REPO = "vanvalenlab/torch-mesmer"
WEIGHTS_FILE = "torch-mesmer_2026-11-10.pth"
WEIGHTS_REVISION = "09cebe0f6eace0e092c208a989060ba9f17e5b4b"
# sha256 of WEIGHTS_FILE at WEIGHTS_REVISION. torch-mesmer's own Mesmer() writes
# the same file name from the repository's main branch, so a cached copy is
# only trusted when it matches.
WEIGHTS_SHA256 = "274b53cc58ca855115efc8d5439bdc9628d532808b1bc95b9ffbfd928468a0a6"
MODEL_MPP = 0.5  # Mesmer's training resolution, µm per pixel


def choose_compartment(requested: str, has_membrane: bool) -> str:
    """Resolve `--compartment` against whether a membrane channel was found."""
    if requested == "auto":
        return "whole-cell" if has_membrane else "nuclear"
    if requested == "whole-cell" and not has_membrane:
        raise ValueError(
            "--compartment whole-cell needs a membrane channel: name it with "
            "--membrane_markers (and --input_markers), or use --compartment nuclear."
        )
    if requested not in ("whole-cell", "nuclear"):
        raise ValueError(f"--compartment must be auto, whole-cell or nuclear, got {requested!r}.")
    return requested


def weights_dir() -> Path:
    """Where the weights are cached: ~/.deepcell/models, as torch-mesmer does.

    Containers run by Nextflow can have a HOME the task user cannot write to;
    then the task's work directory is used instead.
    """
    home = Path.home()
    if not os.access(home, os.W_OK):
        home = Path.cwd() / ".mesmer_home"
        print(f">> HOME is not writable; caching the weights under {home}", flush=True)
    return home / ".deepcell" / "models"


def sha256(path: Path) -> str:
    import hashlib

    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch_weights() -> Path:
    """The pinned weights file, downloaded with the Hugging Face token unless a
    cached copy matches its checksum."""
    local = weights_dir()
    cached = local / WEIGHTS_FILE
    if cached.is_file() and sha256(cached) == WEIGHTS_SHA256:
        return cached
    token = os.environ.get(TOKEN_VAR) or None
    if token is None:
        stale = f" The cached {cached} is not the pinned revision." if cached.is_file() else ""
        raise RuntimeError(
            f"Mesmer's weights must be downloaded from Hugging Face ({WEIGHTS_REPO}), which needs "
            f"the {TOKEN_VAR} environment variable. With a Hugging Face account, accept the "
            f"licence at https://huggingface.co/{WEIGHTS_REPO} (approval is automatic), create "
            f"a read token at https://huggingface.co/settings/tokens and export it as {TOKEN_VAR}. "
            f"In Nextflow, store it with `nextflow secrets set {TOKEN_VAR} <token>` (or as a "
            "Seqera workspace secret) and add -c src/workflows/run_benchmark/mesmer_secret.config."
            + stale
        )

    from huggingface_hub import hf_hub_download

    try:
        path = Path(hf_hub_download(
            repo_id=WEIGHTS_REPO, filename=WEIGHTS_FILE, revision=WEIGHTS_REVISION,
            local_dir=local, token=token, force_download=cached.is_file(),
        ))
    except Exception as err:  # noqa: BLE001
        # keep the token out of task logs, whatever the library puts in its message
        message = str(err).replace(token, f"<{TOKEN_VAR}>")
        raise RuntimeError(
            f"Downloading {WEIGHTS_FILE} from {WEIGHTS_REPO} failed. Check that {TOKEN_VAR} is a "
            f"valid token and that its account has accepted the licence at "
            f"https://huggingface.co/{WEIGHTS_REPO}. Error: {message}"
        ) from None
    if sha256(path) != WEIGHTS_SHA256:
        raise RuntimeError(f"{path} does not match the pinned {WEIGHTS_FILE} (sha256 {WEIGHTS_SHA256}).")
    return path


def run(par: dict):
    image, nuc, mem, channel_info = load_image_and_channels(par, use_membrane=True)
    del image

    compartment = choose_compartment(par.get("compartment") or "auto", mem is not None)
    batch_size = 4 if par.get("batch_size") is None else int(par["batch_size"])
    if batch_size < 1:
        raise ValueError(f"--batch_size must be at least 1, got {batch_size}.")

    pixel_size = pixel_size_um(par)
    image_mpp = pixel_size if pixel_size is not None else MODEL_MPP
    mpp_source = "pixel_size_um" if pixel_size is not None else "assumed (Mesmer's 0.5 µm/px)"

    postprocess = {
        k: float(par[k]) for k in ("maxima_threshold", "interior_threshold") if par.get(k) is not None
    }

    membrane = mem if mem is not None else np.zeros_like(nuc)
    # torch-mesmer takes channels first: (batch, [nuclear, membrane], y, x)
    x = np.stack([nuc, membrane])[np.newaxis].astype(np.float32)

    # imported before the weights are fetched, so that a run without a token
    # (as in CI) still proves the installed package works
    import torch
    from torch_mesmer.mesmer import Mesmer

    weights = fetch_weights()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    app = Mesmer(model_path=str(weights), device=device)

    # "both" yields nuclei and cells from one pass, so whole-cell runs also
    # get a nucleus mask
    mode = "both" if compartment == "whole-cell" else "nuclear"
    key = "postprocess_kwargs_whole_cell" if compartment == "whole-cell" else "postprocess_kwargs_nuclear"
    print(
        f"Running Mesmer on {device}: compartment={compartment}, image_mpp={image_mpp} ({mpp_source}), "
        f"batch_size={batch_size}, postprocess={postprocess or 'defaults'}",
        flush=True,
    )
    pred = app.predict(x, image_mpp=image_mpp, batch_size=batch_size, compartment=mode, **{key: postprocess})

    params = {
        "implementation": "torch-mesmer",
        "weights": WEIGHTS_FILE,
        "weights_revision": WEIGHTS_REVISION,
        "torch_mesmer_version": package_version("torch-mesmer"),
        "device": device,
        "compartment": compartment,
        "image_mpp": image_mpp,
        "image_mpp_source": mpp_source,
        "batch_size": batch_size,
        **postprocess,
    }
    if compartment == "whole-cell":
        # predict("both") is nuclear first: (batch, [nuclear, whole-cell], y, x)
        cells = finalize_labels(pred[0, 1])
        nuclei = match_nuclei_to_cells(cells, pred[0, 0])
        params["n_cells_with_nucleus"] = int(np.count_nonzero(np.unique(nuclei)))
        write_outputs(par, cells, "mesmer_segmentation", params, channel_info, nuclei=nuclei)
    else:
        labels = finalize_labels(pred[0, 0])
        write_outputs(par, labels, "mesmer_segmentation", params, channel_info, nuclei=labels)


def package_version(name):
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version(name)
    except PackageNotFoundError:
        return None


## VIASH START
par = {
    "input_image": "corrected_image.npy",
    "input_markers": None,
    "nuclear_markers": None,
    "membrane_markers": None,
    "nuclei_channel": 0,
    "pixel_size_um": None,
    "expansion_um": 0.0,
    "compartment": "auto",
    "maxima_threshold": None,
    "interior_threshold": None,
    "batch_size": 4,
    "output_labels": "segmentation_labels.npy",
    "output_nucleus_labels": None,
    "output_metadata": None,
}
meta = {"name": "mesmer_segmentation", "resources_dir": "src/utils"}
## VIASH END

import sys  # noqa: E402

sys.path.append(meta["resources_dir"])
from segmentation_utils import (  # noqa: E402
    finalize_labels,
    load_image_and_channels,
    match_nuclei_to_cells,
    pixel_size_um,
    write_outputs,
)

if __name__ == "__main__":
    run(par)
