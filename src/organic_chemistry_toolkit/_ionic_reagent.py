"""Recognize explicit free ions and dissociated sodium/potassium salts offline."""

from rdkit import Chem

# Match the entire anion graph. A matching functional group inside a larger
# molecule is not enough: e.g. propoxide must never supply a methoxy carbon.
_anions = {
    "[OH-]": "NaOH", "C[O-]": "NaOMe", "CC[O-]": "NaOEt",
    "CCC[O-]": "NaOPr", "CC(C)(C)[O-]": "KOtBu",
    "[C-]#N": "NaCN", "[N-]=[N+]=[N-]": "NaN3", "CC(=O)[O-]": "NaOAc",
    "[SH-]": "NaSH", "C[S-]": "NaSMe", "[S-]c1ccccc1": "NaSPh",
    "[Cl-]": "NaCl", "[I-]": "NaI", "[Br-]": "NaBr", "[C-]#C": "NaCCH",
}


def _ion_details(value):
    """Return the molecular graph spelling and prediction profile separately."""
    if not isinstance(value, str) or "[" not in value or "-" not in value:
        return None, None
    options = Chem.SmilesParserParams()
    options.parseName = options.allowCXSMILES = False
    with Chem.rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(value.strip(), options)
    if mol is None or any(a.GetAtomMapNum() for a in mol.GetAtoms()):
        return None, None
    parts = Chem.MolToSmiles(mol).split(".")
    for ion in ("[Na+]", "[K+]"):
        if len(parts) == 2 and ion in parts:
            parts.remove(ion)
            if parts[0] == "CC(C)(C)[O-]" and ion == "[Na+]":
                return parts[0], "NaOtBu"
            break
    anion = parts[0] if len(parts) == 1 else None
    if anion and any(a.GetIsotope() for a in mol.GetAtoms()):
        # Only the explicit partner model carries the supplied atoms through
        # the reaction. Never alias a tracer to an unlabeled named reagent.
        from ._pair_paths import _donor, _simple
        graph = Chem.MolFromSmiles(anion)
        if not _simple(graph) or _donor(graph) is None:
            return None, None
        return anion, None
    return anion, _anions.get(anion)


def _free_anion(value):
    return _ion_details(value)[0]


def _ionic_profile(value):
    return _ion_details(value)[1]
