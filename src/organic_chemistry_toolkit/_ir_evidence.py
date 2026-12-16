"""Potential conflicts with explicitly inspected IR features."""

from collections.abc import Sequence

import pandas as pd
from rdkit import Chem

from .core import molecule


# Label, diagnostic region(s) in cm⁻¹, structural probe, interpretation.
_FEATURES = {
    "terminal_alkene": (
        "Terminal alkene (R–CH=CH₂) pattern", "≈1640 and ≈990/910", "[CH2;X3]=[CH;X3]",
        "A vinyl group often gives paired out-of-plane bends; the C=C stretch alone can be weak.",
    ),
    "aromatic": (
        "Aromatic ring stretch pattern", "≈1600 and ≈1500", "c1ccccc1",
        "A benzene ring often gives several stretches here; individual bands can overlap or be weak.",
    ),
    "carbonyl": (
        "Carbonyl C=O stretch", "1630–1900", "[CX3;!$(C(=O)[O-])]=[OX1]",
        "A localized C=O usually absorbs strongly; conjugation and ring strain can shift the band.",
    ),
    "broad_oh": (
        "Broad O–H (alcohol, phenol or acid)", "3200–3650; acids 2500–3300", "[OX2H1]-[#6]",
        "Hydrogen bonding often broadens O–H; isolated O–H can instead give a sharp band.",
    ),
    "nitrile": (
        "Nitrile C≡N stretch", "2210–2270", "[CX2;$(C-[#6])]#[NX1]",
        "An organic nitrile usually gives a narrow stretch; intensity varies.",
    ),
    "terminal_alkyne": (
        "Terminal alkyne ≡C–H stretch", "3260–3340", "[CX2H1]#[CX2]",
        "The terminal C–H usually gives a sharp band that can hide under broad O–H.",
    ),
    "aldehyde_ch": (
        "Aldehyde C–H pattern", "≈2820/2720", "[CX3H1;$(C-[#6])]=O",
        "Aldehyde C–H often gives a weak pair; one or both bands can be obscured.",
    ),
    "nh": (
        "Amine or amide N–H stretch", "3100–3500", "[NX3;+0;!H0;$(N-[#6])]",
        "Neutral amines or amides bearing N–H can give weak or overlapping stretches.",
    ),
}
IR_FEATURES = {key: spec[0] for key, spec in _FEATURES.items()}


def _ir_absences(name, absent):
    """Report only requested conflicts, pooling zero-based atom indices across sites."""
    if absent is None:
        absent = ()
    if isinstance(absent, str) or not isinstance(absent, Sequence):
        raise ValueError("Supply absent as a sequence of IR feature keys, e.g. ['carbonyl'].")
    for key in absent:
        if not isinstance(key, str) or key not in _FEATURES:
            raise ValueError(f"Unknown IR feature {key!r}. Choose from: {', '.join(IR_FEATURES)}.")

    rows = []
    if absent:
        mol = molecule(name)
        for key in dict.fromkeys(absent):
            _, region, smarts, reason = _FEATURES[key]
            sites = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
            if sites:
                atoms = tuple(sorted({i for site in sites for i in site}))
                rows.append((key, f"{region} cm⁻¹", atoms, reason))
    return pd.DataFrame(rows, columns=["feature", "region", "atoms", "reason"])
