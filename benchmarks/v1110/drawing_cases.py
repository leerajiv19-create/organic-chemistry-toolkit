"""Local-only Chemistry Steps drawing probes. See drawing_cases.md for provenance."""

from pathlib import Path
from tempfile import gettempdir

from PIL import Image


# Cache index, native dimensions (width, height).
_SIZES = {
    1: (1200, 1696),
    2: (671, 376),
    3: (800, 417),
    4: (800, 477),
    5: (941, 873),
    6: (435, 885),
    8: (761, 501),
}

# ID, source 0_<index>.png, Pillow box, manually assigned isomeric SMILES.
_CROPS = (
    ("cs01", 8, (3, 190, 89, 287), "c1ccccc1"),
    ("cs02", 6, (51, 45, 143, 117), "CCC(=O)C"),
    ("cs03", 2, (12, 5, 142, 117), "CC(Br)C1CCCC1"),
    ("cs04", 3, (2, 39, 165, 156), "CCC(O)C(C)CC"),
    ("cs05", 2, (515, 30, 642, 131), "CCC1(O)CCCC1"),
    ("cs06", 4, (674, 44, 782, 163), "C=C1C(CC)CCCC1"),
    ("cs07", 5, (398, 388, 545, 488), "CCC(C)C#C"),
    ("cs08", 4, (23, 350, 253, 469), "CC(=O)CCCCC(=O)CC"),
    ("cs09", 6, (53, 331, 199, 425), "CCOC(=O)C1CCCC1"),
    ("cs10", 8, (261, 45, 378, 157), "Nc1cc(Br)ccc1"),
    ("cs11", 3, (281, 270, 449, 378), "CCC[C@H](CO)CC"),
    ("cs12", 1, (24, 841, 235, 1037), "CC[C@@H]1[C@@H](O)CCCC1"),
)


def cases(cache=None):
    """Yield (ID, independent RGB image, expected SMILES) from local source PNGs."""
    root = Path(cache) if cache is not None else Path(gettempdir()) / "opencode" / "cs140"
    for case_id, index, box, expected in _CROPS:
        name = f"0_{index}.png"
        with Image.open(root / name) as source:
            if source.size != _SIZES[index]:
                raise ValueError(f"{name}: expected {_SIZES[index]}, found {source.size}")
            crop = source.crop(box).convert("RGB")
            crop.info.clear()
        yield case_id, crop, expected
