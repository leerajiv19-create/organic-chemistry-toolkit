"""Local, review-only recognition of isolated condensed chemical labels."""

from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np
from PIL import Image, ImageOps

from ._spectrum_image import _check_size, _rgb


_MODEL = "PP-OCRv6_rec_small.onnx"
_URL = "https://www.modelscope.cn/models/RapidAI/RapidOCR/resolve/v3.10.0/onnx/PP-OCRv6/rec/" + _MODEL
_DIGEST = "6f327246b50388f3c176ae304bd95767ea6dc0c9ae92153ef8cbe210b3c14884"

# Whole labels only. A substituent or an ambiguous formula is not a molecule.
_LABELS = {
    "MeOH": "CO", "CH3OH": "CO", "HOCH3": "CO",
    "EtOH": "CCO", "CH3CH2OH": "CCO", "C2H5OH": "CCO", "HOCH2CH3": "CCO",
    "iPrOH": "CC(C)O", "tBuOH": "CC(C)(C)O", "nBuOH": "CCCCO",
    "H2O": "O", "NH3": "N", "H2O2": "OO", "D2O": "[2H]O[2H]",
    "MeCN": "CC#N", "CH3CN": "CC#N", "THF": "C1CCOC1",
    "Et2O": "CCOCC", "Me2O": "COC", "DMSO": "CS(C)=O", "DMF": "CN(C)C=O",
    "DCM": "ClCCl", "CH2Cl2": "ClCCl", "CHCl3": "ClC(Cl)Cl", "CCl4": "ClC(Cl)(Cl)Cl",
    "AcOH": "CC(=O)O", "CH3COOH": "CC(=O)O", "Ac2O": "CC(=O)OC(C)=O",
    "EtOAc": "CCOC(C)=O", "MeOAc": "COC(C)=O", "Me2CO": "CC(C)=O",
    "CH3COCH3": "CC(C)=O", "CH3CHO": "CC=O", "HCHO": "C=O",
    "PhOH": "Oc1ccccc1", "PhMe": "Cc1ccccc1", "PhNH2": "Nc1ccccc1",
    "MeNH2": "CN", "EtNH2": "CCN", "Et3N": "CCN(CC)CC", "NEt3": "CCN(CC)CC",
    "HCl": "Cl", "HBr": "Br", "HI": "I", "H2SO4": "OS(=O)(=O)O",
    "Br2": "BrBr", "Cl2": "ClCl", "I2": "II", "H2": "[H][H]",
}
for _prefix, _chain in (("Me", "C"), ("CH3", "C"), ("Et", "CC"), ("CH3CH2", "CC"),
                        ("Ph", "c1ccccc1")):
    for _halogen in ("F", "Cl", "Br", "I"):
        _LABELS[_prefix + _halogen] = _chain + _halogen


def _path():
    return Path.home() / ".octk" / "labels" / _MODEL


def _verify(data):
    if sha256(data).hexdigest() != _DIGEST:
        raise ValueError("Label model checksum mismatch. Remove the damaged file and repeat setup.")


def _runtime():
    try:
        import onnxruntime
    except ImportError:
        raise ValueError("Install onnxruntime in the notebook kernel and restart to read labels.") from None
    return onnxruntime


def _install():
    import requests
    _runtime()
    path = _path()
    if path.exists():
        _verify(path.read_bytes())
        return
    response = requests.get(_URL, timeout=60)
    response.raise_for_status()
    _verify(response.content)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(response.content)


@lru_cache(maxsize=1)
def _session(path, modified):
    data = path.read_bytes()
    _verify(data)
    ort = _runtime()
    options = ort.SessionOptions()
    options.intra_op_num_threads = 2
    model = ort.InferenceSession(data, options, providers=["CPUExecutionProvider"])
    chars = [""] + model.get_modelmeta().custom_metadata_map["character"].split("\n") + [" "]
    return model, chars


def _normalize(text):
    return "".join(text.split()).translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))


def _resolve(text):
    key = _normalize(text)
    if key not in _LABELS:
        raise ValueError("Unknown whole label. Check spelling and case or enter SMILES manually.")
    return _LABELS[key]


def _variants(image, max_aspect=8):
    _check_size(*image.size)
    gray = _rgb(image).convert("L")
    gray.thumbnail((1600, 800), Image.Resampling.LANCZOS)
    if np.median(gray) < 128:
        gray = ImageOps.invert(gray)
    if np.ptp(gray.getextrema()) < 32 or min(gray.size) < 10:
        raise ValueError("Crop one readable chemical label.")
    gray = ImageOps.autocontrast(gray, cutoff=1)
    bounds = gray.point(lambda v: 255 if v < 160 else 0).getbbox()
    if not bounds:
        raise ValueError("No visible ink.")
    crop = gray.crop(bounds)
    if crop.width > max_aspect * crop.height or crop.height > 1.8 * crop.width:
        raise ValueError("Choose one horizontal chemical label without arrows or surrounding text.")
    return [gray, crop, *(ImageOps.expand(crop, round(crop.height * pad), 255) for pad in (.12, .3))]


def _read(image, *, max_aspect=8):
    """Return raw transcriptions and distinct (label, SMILES, corrected) suggestions."""
    variants = _variants(image, max_aspect)
    path = _path()
    if not path.is_file():
        raise ValueError("Click Download label model once, or type the label below.")
    model, chars = _session(path, path.stat().st_mtime_ns)
    batch = np.zeros((len(variants), 3, 48, 320), dtype=np.float32)
    for i, im in enumerate(variants):
        width = max(1, min(320, round(im.width * 48 / im.height)))
        resized = im.resize((width, 48), Image.Resampling.LANCZOS)
        batch[i, :, :, :width] = np.asarray(resized, dtype=np.float32) / 127.5 - 1
    outputs = model.run(None, {"x": batch})[0]
    raw = []
    for sequence in outputs.argmax(axis=2):
        # CTC: blank separates repeated characters; collapse only adjacent duplicates.
        text = "".join(chars[j] for i, j in enumerate(sequence) if j and (i == 0 or j != sequence[i-1]))
        if text and text not in raw:
            raw.append(text)
    options = {}
    for text in raw:
        key = _normalize(text)
        # A low handwritten 3 can look like s. Do not silently rewrite it.
        guess = key.replace("CHs", "CH3", 1)
        if guess in _LABELS and (guess not in options or key == guess):
            options[guess] = (_LABELS[guess], key != guess)
    return raw, [(name, *option) for name, option in options.items()]
