"""Compose separately isolated operations by role, not by a list of sequences.

This small domain deliberately requires a single reactive handle at each
stage. A known reagent is not evidence that the intermediate is compatible.
"""

import re
from dataclasses import dataclass
from types import SimpleNamespace

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._condition_stages import _ordered, _stages
from ._exam_workups import _row
from ._reagent_interpreter import _ALKYL_STEMS, _ORGANIC_SALTS, _SALTS, _ion_pair, _text

_KEY = "isolated operations by reagent role"
_ACTIVATORS = {
    "tscl": "ClS(=O)(=O)c1ccc(C)cc1", "mscl": "ClS(=O)(=O)C",
}
_NAMES = {
    "tosyl chloride": "tscl", "p-toluenesulfonyl chloride": "tscl",
    "mesyl chloride": "mscl", "methanesulfonyl chloride": "mscl",
    "triethylamine": "et3n", "dimethylformamide": "dmf", "dimethyl sulfoxide": "dmso",
    "sodium iodide": "nai", "potassium iodide": "ki", "sodium bromide": "nabr",
    "potassium bromide": "kbr", "potassium azide": "kn3",
}
_ANIONS = {
    "NaCN": "[C-]#N", "NaN3": "[N-]=[N+]=[N-]", "NaOAc": "[O-]C(C)=O",
    "NaSMe": "[S-]C", "NaSPh": "[S-]c1ccccc1", "NaOMe": "[O-]C", "NaOEt": "[O-]CC",
    "NaOPr": "[O-]CCC", "nai": "[I-]", "ki": "[I-]", "nabr": "[Br-]", "kbr": "[Br-]",
}
_APROTIC = {"dmf", "dmso", "mecn", "acetonitrile"}
_WORKUP = {"h2o", "h3o+", "aqueous workup", "dilute h3o+"}
_CARBOXYLATE = Chem.MolFromSmarts("[O-;D1]-[CX3;+0](=[O;+0;D1])-[#6]")
_ESTERS = {"acetate", "carboxylate ester"}


@dataclass(frozen=True)
class _Operation:
    role: str
    feed: str
    medium: str = ""


def _acyl_salt(name):
    """Expand a straight-chain salt, counting the carbonyl in the acid name."""
    named = re.fullmatch(r"(?:sodium|potassium) ([a-z]+)", name)
    if named:
        if named[1] == "benzoate":
            return "[O-]C(=O)c1ccccc1"
        acid = {"propionate": "propanoate", "butyrate": "butanoate"}.get(named[1], named[1])
        for length, stem in enumerate(("eth", *_ALKYL_STEMS), 2):
            if acid == stem + "anoate":
                return "[O-]C(=O)" + "C" * (length - 1)
    condensed = re.fullmatch(r"ch3(?:(?:\(ch2\)([1-9]|10))|((?:ch2){1,10}))co(?:o|2)(?:k|na)", name)
    if condensed:
        count = int(condensed[1]) if condensed[1] else condensed[2].count("ch2")
        return "[O-]C(=O)" + "C" * (count + 1)
    return None


def _donor(name):
    name = _ion_pair(name)
    if ion := _ANIONS.get(_SALTS.get(name, name)):
        return ion
    if name in _ORGANIC_SALTS:
        mol = Chem.MolFromSmiles(_ORGANIC_SALTS[name])
        atom, = [a for a in mol.GetAtoms() if a.GetFormalCharge() == -1]
        if atom.GetNeighbors()[0].GetDegree() <= 2:
            return Chem.MolToSmiles(mol, rootedAtAtom=atom.GetIdx())
    return _acyl_salt(name)


def _carboxylate(mol):
    """One resonance-stabilized O donor on a saturated or aryl carbon skeleton."""
    hit = mol.GetSubstructMatch(_CARBOXYLATE)
    if (not hit or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomMapNum()
                   or (a.GetIdx() not in hit[:3] and (a.GetAtomicNum() != 6 or a.GetFormalCharge()
                       or not (a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3)))
                   for a in mol.GetAtoms())):
        return None
    return hit[0]


def _drawn_donor(raw):
    """A drawn salt supplies its complete structure, including any remote hand."""
    from ._ionic_reagent import _anions, _free_anion
    from ._pair_paths import _donor as heteroatom
    from ._pair_paths import _simple

    ion = _free_anion(raw)
    if not ion:
        return None
    if ion in _anions:
        return _ANIONS.get(_anions[ion], _ANIONS.get(_anions[ion].lower()))
    mol = Chem.MolFromSmiles(ion)
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        # Isotope transfer is checked for the single explicit pair only.
        return None
    oxygen = _carboxylate(mol)
    if oxygen is not None:
        return Chem.MolToSmiles(mol, rootedAtAtom=oxygen)
    atom = heteroatom(mol)
    if (atom is not None and _simple(mol) and atom.GetNeighbors()[0].GetDegree() <= 2
            and not mol.GetStereoGroups()):
        return Chem.MolToSmiles(mol, rootedAtAtom=atom.GetIdx())
    return None


def _drawn_stage(raw):
    """Preserve SMILES case and stereobonds; only split an explicit solvent suffix."""
    match = re.fullmatch(r"([^\s,]+)(?:(?:\s+in\s+|,\s*)([^,]+))?", raw, re.IGNORECASE)
    if not match:
        return None
    medium = _text(match[2] or "")
    medium = _NAMES.get(medium, medium)
    if medium and medium not in _APROTIC:
        return None
    ion = _drawn_donor(match[1])
    return _Operation("displace", ion, medium) if ion else None


def _operation(tokens):
    parts = {_NAMES.get(t, t) for t in tokens}
    if len(parts) != len(tokens):
        return None
    if len(parts) == 2 and "et3n" in parts:
        agent, = parts - {"et3n"}
        if agent in _ACTIVATORS:
            return _Operation("activate alcohol", _ACTIVATORS[agent] + ".CCN(CC)CC")
    if parts in ({"nabh4", "meoh"}, {"nabh4", "etoh"}):
        return _Operation("reduce aldehyde", "[H-].[OH3+]", next(iter(parts - {"nabh4"})))
    if parts in ({"lialh4"}, {"lialh4", "thf"}, {"lialh4", "ether"}):
        return _Operation("reduce nitrogen", "[H-].[H-].[OH3+].[OH3+]", next(iter(parts - {"lialh4"}), ""))
    if len(parts) == 3 and "h2o" in parts and parts & {"naoh", "koh"} and parts & {"heat", "reflux"}:
        return _Operation("hydrolyze", "[OH-].O", "water")
    if len(parts) == 1 and parts & {"h3o+", "dilute h3o+"}:
        return _Operation("protonate", "[OH3+]", "water")
    medium = parts & _APROTIC
    if len(medium) <= 1 and len(parts - medium) == 1:
        name, = parts - medium
        if ion := _donor(name):
            return _Operation("displace", ion, next(iter(medium), ""))
    return None


def _compile(label):
    """Reject an unconsumed token, unpaired hydride workup or invalid handoff."""
    raw = _ordered(" ".join(label.split())).split(" then ")
    if not 2 <= len(raw) <= 8:
        return ()
    parts = [_stages(_text(part)) for part in raw]
    if any(len(part) != 1 for part in parts):
        return ()
    stages = [part[0] for part in parts]
    plan = []
    i = 0
    while i < len(stages):
        if "[" in raw[i]:
            op = _drawn_stage(raw[i])
        else:
            op = _operation(stages[i])
        if not op:
            return ()
        if op.role == "reduce nitrogen":
            i += 1
            if i == len(stages) or len(stages[i]) != 1 or stages[i][0] not in _WORKUP:
                return ()
        plan.append(op)
        i += 1
    return tuple(plan) if len(plan) >= 2 else ()


def _handle(mol):
    """Return a unique compatible functional group, rejecting unmodeled spectators."""
    if len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups():
        return None
    for kind, pattern in (
        ("alcohol", "[CH2,CH;X4;!R][OH]"), ("aldehyde", "[CH](=O)"),
        ("halide", "[CH3,CH2,CH;X4;!R][Cl,Br,I]"),
        ("sulfonate", "[CH2,CH;X4;!R]OS(=O)(=O)[#6]"),
        ("nitrile", "[CX2]#N"), ("azide", "[CH2,CH;X4;!R]N=[N+]=[N-]"),
        ("acetate", "[CH2,CH;X4;!R]OC(=O)[CH3]"),
        ("carboxylate ester", "[CH3,CH2,CH;X4;!R]-[O;!R]-C(=O)-[#6]"),
        ("carboxylate", "C(=O)[O-]"),
    ):
        hits = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
        if len(hits) != 1:
            continue
        hit, = hits
        if all(a.GetIdx() in hit or (a.GetAtomicNum() == 6 and not a.GetFormalCharge()
               and (a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3))
               for a in mol.GetAtoms()):
            return kind, hit
    return None


def _accessible(mol, hit, ion):
    from ._site_reasoning import _analyze
    if not any(s["role"] == "leaving group" and s.get("center") == hit[0] and s["atom"] == hit[1]
               for s in _analyze(mol)):
        return False
    center = mol.GetAtomWithIdx(hit[0])
    neighbors = [a for a in center.GetNeighbors() if a.GetIdx() != hit[1]]
    if any(a.GetIsAromatic() or a.GetTotalNumHs() < 2 for a in neighbors):
        return False
    # Alkoxides also remove beta H. Do not silently discard E2 at secondary sites.
    return (center.GetTotalNumHs() >= 2 or ion.startswith(("[C-]", "[N-]", "[S-]"))
            or _carboxylate(Chem.MolFromSmiles(ion)) == 0)


def _rule(mol, kind, hit, op):
    """One local electron-transfer outcome. Workup reactions are net edits."""
    if op.role == "activate alcohol" and kind == "alcohol":
        return ("[OH:1].[Cl:2][S:3].[N:4]>>[O;H0:1][S:3].[Cl-:2].[NH+:4]",
                "Sulfonylation keeps the carbon–oxygen bond; the base accepts the proton.")
    if op.role == "displace" and kind in {"halide", "sulfonate"} and _accessible(mol, hit, op.feed):
        leaving = mol.GetAtomWithIdx(hit[1]).GetSymbol()
        if op.feed == f"[{leaving}-]" or (kind == "halide" and op.feed in {"[I-]", "[Br-]"}):
            return None
        return (f"[C@:1]-[{leaving}:2].[*;-1:3]>>[C@@:1]-[*;+0:3].[{leaving}-:2]",
                "Backside attack displaces the leaving group with spatial inversion.")
    if op.role == "reduce aldehyde" and kind == "aldehyde":
        return ("[CH:1]=[O:2]>>[CH2:1][OH:2]", "Hydride adds to the aldehyde; protonation gives an alcohol.")
    if op.role == "reduce nitrogen" and kind == "nitrile":
        return ("[C:1]#[N:2]>>[CH2:1][NH2:2]", "Two hydride additions and workup retain the nitrile carbon.")
    if op.role == "reduce nitrogen" and kind == "azide":
        return ("[N:1]=[N+:2]=[N-:3]>>[NH2:1].[N+0:2]#[N+0:3]", "Reduction retains the attached N and expels N₂.")
    if op.role == "hydrolyze" and kind == "nitrile":
        return ("[C:1]#[N:2].[OH-:3].[OH2:4]>>[C:1](=[O+0;H0:3])[O-;H0:4].[NH3:2]",
                "Complete nitrile hydrolysis through an amide stops at carboxylate.")
    if op.role == "hydrolyze" and kind in _ESTERS:
        return ("[O:1]-[C:2](=[O:4])-[#6:5].[OH-:3]>>[OH:1].[C:2](=[O:4])(-[*:5])[O-;H0:3]",
                "Hydroxide cleaves the acyl–oxygen bond without changing the alkyl configuration.")
    if op.role == "protonate" and kind == "carboxylate":
        return ("[O-:1].[OH3+:2]>>[OH+0:1].[OH2+0:2]", "Acid workup protonates the carboxylate.")
    return None


def _plain(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return Chem.MolToSmiles(copy)


def _advance(mol, op, next_id):
    handle = _handle(mol)
    if not handle:
        return None
    kind, hit = handle
    rule = _rule(mol, kind, hit, op)
    if not rule:
        return None
    smarts, reason = rule
    feed, omitted = op.feed, ()
    if kind == "azide":
        feed = "[H-].[OH3+]"
    if kind in _ESTERS:
        feed = "[OH-]"
    if op.role.startswith("reduce"):
        omitted = ("O",) * feed.count("[OH3+]")
    inputs = [mol]
    if omitted:
        next_id += len(feed.split("."))
    else:
        for part in feed.split("."):
            donor = Chem.MolFromSmiles(part)
            for atom in donor.GetAtoms():
                atom.SetAtomMapNum(next_id)
                next_id += 1
            inputs.append(donor)
    reaction = rdChemReactions.ReactionFromSmarts(smarts)
    # The two terminal N atoms of unlabeled azide are equivalent.
    outcomes = reaction.RunReactants(tuple(inputs), maxProducts=1 if op.feed == "[N-]=[N+]=[N-]" else 2)
    if len(outcomes) != 1:
        return None
    target, *extras = outcomes[0]
    for part in (target, *extras):
        for atom in part.GetAtoms():
            if atom.HasProp("react_atom_idx"):
                original = inputs[atom.GetIntProp("react_idx")].GetAtomWithIdx(atom.GetIntProp("react_atom_idx"))
                atom.SetAtomMapNum(original.GetAtomMapNum())
        Chem.SanitizeMol(part)
    step = {"template": op.role, "substrate": _plain(mol), "product": _plain(target),
            "mapped_before": Chem.MolToSmiles(mol), "mapped_after": Chem.MolToSmiles(target),
            "kind": kind, "feed": feed, "coproducts": tuple(map(_plain, extras)) + omitted,
            "medium": op.medium, "reason": reason, "site": tuple(mol.GetAtomWithIdx(i).GetAtomMapNum() for i in hit)}
    return target, step, next_id


def _predict(m, label, medium, temperature, notes):
    plan = _compile(label)
    if (not plan or medium or temperature is not None or any(
            a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons() or a.GetFormalCharge()
            for a in m.GetAtoms())):
        notes.append("Use separate stage media and a neutral, unlabeled starting structure.")
        return []
    current = Chem.Mol(m)
    for i, atom in enumerate(current.GetAtoms(), 1):
        atom.SetAtomMapNum(i)
    next_id = m.GetNumAtoms() + 1
    steps = []
    for n, op in enumerate(plan, 1):
        result = _advance(current, op, next_id)
        if not result:
            notes.append(f"Stage {n} ({op.role}): no unique compatible site or unsupported competition.")
            return []
        current, step, next_id = result
        steps.append(step)
    changes = {"role_label": label, "role_plan": [vars(op) for op in plan], "steps": steps,
               "net_inputs": ".".join(s["feed"] for s in steps),
               "coproducts": tuple(p for s in steps for p in s["coproducts"])}
    notes.append("Separate operations with isolation between stages. Assume dry activation, polar aprotic "
                 "substitution and sufficient reagents. Metal counterions omitted.")
    if any(op.role.startswith("reduce") for op in plan):
        notes.append("Formal hydride and proton equivalents omit metal salts. Amines assume free-base isolation.")
    if any(s["kind"] == "azide" for s in steps):
        notes.append("Azide reduction shows one formal electron accounting through a triazenide equivalent. "
                     "Aluminum coordination and the actual order of hydride transfer and N₂ loss are unresolved.")
    if any(s["template"] == "displace" for s in steps):
        notes.append("Substitution is conditional. Elimination may compete, especially at secondary carbons.")
    row = _row(_plain(current), _KEY, _KEY, " ".join(step["reason"] for step in steps),
               "Track the original ligand order through each substitution, not just R/S labels.", changes)
    row["sites"] = {1: (0, steps[0]["site"][0] - 1)}
    from ._role_review import _endpoint
    target, _, reason = _endpoint(m, SimpleNamespace(**row))
    if target is None or Chem.MolToSmiles(target) != row["products"][0]:
        notes.append("Independent stage validation withheld the result. " + reason)
        return []
    return [row]
