"""Whole-stage names and bounded net endpoints for explicit reagent identities."""

from functools import wraps
from inspect import signature
import re

from rdkit import Chem

from ._acyl_exchange import _ether_oxygens
from ._condition_stages import _component, _ordered, _stages
from ._exam_workups import _row
from ._polar_prediction import _ACYL
from ._reactivity import _ARYL_X, _acyl_spectators, _isolated_terminal_alkene, _remote_spectators
from ._reagent_interpreter import (
    _PRIMARY_ALCOHOLS, _amine_name, _identity, _reaction_solvent, _text,
)


_DONORS = {
    **_PRIMARY_ALCOHOLS, "nh3": "N", "aniline": "Nc1ccccc1", "phnh2": "Nc1ccccc1",
    "morpholine": "N1CCOCC1", "benzylamine": "NCc1ccccc1", "bnnh2": "NCc1ccccc1",
    "cyclohexylamine": "NC1CCCCC1", "isopropylamine": "CC(C)N", "iprnh2": "CC(C)N",
    "n-propylamine": "CCCN", "propylamine": "CCCN", "n-butylamine": "CCCCN",
    "meoh": "CO", "etoh": "CCO", "iproh": "CC(C)O", "isopropanol": "CC(C)O",
    "2-propanol": "CC(C)O", "propan-2-ol": "CC(C)O", "cyclohexanol": "OC1CCCCC1",
    "benzyl alcohol": "OCc1ccccc1", "bnoh": "OCc1ccccc1", "phenol": "Oc1ccccc1",
    "methanethiol": "CS", "mesh": "CS", "ethanethiol": "CCS", "etsh": "CCS",
    "thiophenol": "Sc1ccccc1", "phsh": "Sc1ccccc1",
}
_BASES = {"pyridine": "pyridine", "py": "pyridine", "triethylamine": "Et3N", "tea": "Et3N",
          "et3n": "Et3N", "net3": "Et3N", "dipea": "DIPEA", "ipr2net": "DIPEA"}
_BASE_GRAPH = {"pyridine": "n1ccccc1", "Et3N": "CCN(CC)CC", "DIPEA": "CCN(C(C)C)C(C)C"}
_CAPTURE = {"acyl chloride + nucleophile / " + name: graph for name, graph in _BASE_GRAPH.items()}
_DRY = {"", "dcm", "thf", "drythf", "ether", "dryether"}
# The shared stage index also resolves terminal alkynes. Keep that profile
# separate so alkene registration cannot shadow the aldehyde workup.
_SIA = "Sia2BH then alkaline peroxide (terminal alkene)"
_OXIDANTS = {"TPAP/NMO": {"", "dcm"}, "PDC": {"", "dcm"},
             "IBX": {"", "dmso"}, "Collins reagent": {"", "dcm"}}
_HYDRIDES = {"KBH4": {"", "meoh", "etoh", "water", "h2o"},
             "Bu4NBH4": {"", "dcm", "thf"}}
_NET = {
    "IBX": ("alcohol oxidation", "Isolated primary or secondary alcohol in DMSO.", "CCCO"),
    "Collins reagent": ("alcohol oxidation", "Dry dichloromethane; exclude aqueous chromium oxidation.", "CCCO"),
    "Bu4NBH4": ("carbonyl reduction", "Isolated aldehyde or ketone; assume protonation on workup.", "CCC=O"),
    "TPAP/NMO": ("alcohol oxidation", "Dry conditions; primary alcohol to aldehyde or secondary to ketone.", "CCCO"),
    "PDC": ("alcohol oxidation", "Dry dichloromethane only; no aqueous or DMF oxidation.", "CCCO"),
    "KBH4": ("carbonyl reduction", "One isolated aldehyde or ketone; assume protonation.", "CCC=O"),
    "KSAc": ("thioacetate displacement", "Unhindered primary halide in polar aprotic medium.", "CCCBr"),
    "NaSAc": ("thioacetate displacement", "Unhindered primary halide in polar aprotic medium.", "CCCI"),
    "Li/NH3": ("dissolving metal reduction", "One acyclic internal triple bond in liquid ammonia.", "CC#CCC"),
    "PPh3/CBr4": ("Appel bromination", "Dry conditions; accessible primary or secondary alcohol.", "CCCO"),
    "PPh3/CCl4": ("Appel chlorination", "Dry conditions; accessible primary or secondary alcohol.", "CCCO"),
    _SIA: ("hydroboration–oxidation", "One unactivated terminal alkene; peroxide follows hydroboration.", "C=CCC"),
}
_ALIASES = {
    "IBX": ("2-iodoxybenzoic acid", "o-iodoxybenzoic acid"),
    "Collins reagent": ("Collins oxidation", "dipyridine chromium trioxide"),
    "Bu4NBH4": ("tetrabutylammonium borohydride", "tetrabutylammonium tetrahydroborate", "TBABH4"),
    "KBH4": ("potassium borohydride", "potassium tetrahydroborate"),
    "KSAc": ("AcSK", "potassium thioacetate"),
    "NaSAc": ("AcSNa", "sodium thioacetate"),
    "PDC": ("pyridinium dichromate",),
}


def _register(add, partners):
    for key, (family, limit, example) in _NET.items():
        add("|".join((key, *_ALIASES.get(key, ()))), family, limit,
            "Net endpoint only; no kinetic or stepwise mechanism claim.",
            example, key + " net " + family)
    for key in _CAPTURE:
        add(key, "acyl substitution", "Replace acyl chloride by the supplied N, O or S donor.",
            "Single acid chloride and free donor; acid capture by the specified base. Net endpoint only.",
            "CC(=O)Cl", "net acyl substitution")
        partners[key] = "CCO"


def _donor(name):
    return _DONORS.get(_component(name)) or _amine_name(name)


def _parse(label, substrate):
    """Consume every component; never sort across a workup boundary."""
    from .core import molecule
    text = _text(label)
    stages = _stages(_ordered(text))
    first = stages[0]
    if len(stages) == 2:
        if first in {("h2o", "hg(oac)2"), ("h2o", "hg(oac)2", "thf")} and stages[1] == ("nabh4",):
            return "Hg(OAc)2 then NaBH4", None, "THF/H2O" if "thf" in first else "water"
        if first in {("sia2bh",), ("sia2bh", "thf"), ("ether", "sia2bh")} and stages[1] in {
                ("h2o2", "oh-"), ("h2o2", "naoh"), ("h2o2", "koh")}:
            if not _isolated_terminal_alkene(molecule(substrate)):
                return
            return _SIA, None, next((s for s in first if s != "sia2bh"), "")
    if len(stages) != 1:
        return
    if first in {("li", "nh3"), ("lithium", "nh3"), ("li", "nh3(l)"), ("lithium", "nh3(l)")}:
        return "Li/NH3", None, "NH3"
    solvents = [s for s in first if s in {"dcm", "thf", "ether", "dmf", "dmso", "acetone"}]
    if len(solvents) > 1:
        return
    medium = solvents[0] if solvents else ""
    parts = [s for s in first if s not in solvents]
    for key, aliases in _ALIASES.items():
        names = {s.casefold() for s in (key, *aliases)}
        if len(parts) == 1 and parts[0] in names:
            return key, None, medium
        if key == "KBH4" and not medium and len(parts) == 2 and names.intersection(parts):
            for solvent in ("meoh", "etoh", "h2o"):
                if solvent in parts:
                    return key, None, "water" if solvent == "h2o" else solvent
    if re.search(r" in (?:pyridine|py)$", text):
        if medium:
            raise ValueError("Conflicting solvent labels.")
        medium = "pyridine"
    if len(parts) == 2:
        for a, b in (parts, parts[::-1]):
            if a in {"tpap", "tetrapropylammonium perruthenate"} and b in {
                    "nmo", "n-methylmorpholine n-oxide", "n-methylmorpholine oxide"}:
                return "TPAP/NMO", None, medium
            if a in {"pph3", "ph3p", "triphenylphosphine"}:
                if b in {"cbr4", "carbon tetrabromide", "tetrabromomethane"}:
                    return "PPh3/CBr4", None, medium
                if b in {"ccl4", "carbon tetrachloride", "tetrachloromethane"}:
                    return "PPh3/CCl4", None, medium
            if b in _BASES and a in {"mscl", "mesyl chloride", "methanesulfonyl chloride",
                                     "methanesulphonyl chloride"}:
                return "MsCl/base", None, medium
    bases = [_BASES[s] for s in parts if s in _BASES]
    names = [s for s in parts if s not in _BASES]
    if len(names) != 1 or len(bases) > 1:
        return
    donor = _donor(names[0].removeprefix("excess "))
    if donor and molecule(substrate).HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)Cl")):
        return _ACYL + (" / " + bases[0] if bases else ""), donor, medium


def _named(fn):
    """Resolve partners before the audit binds the input molecules."""
    params = signature(fn)

    @wraps(fn)
    def predict(*args, **kwargs):
        bound = params.bind(*args, **kwargs)
        bound.apply_defaults()
        values = bound.arguments
        printed = values["reagent"]
        if not isinstance(printed, str):
            return fn(*args, **kwargs)
        parsed = _parse(printed, values["substrate"])
        if not parsed and printed not in {*_CAPTURE, _ACYL}:
            return fn(*args, **kwargs)
        key, donor, medium = parsed or (printed, None, "")
        second = values["second"]
        if key in {*_CAPTURE, _ACYL} and isinstance(second, str):
            second = _donor(_text(second)) or second
        if donor and second is not None and _identity(second) != _identity(donor):
            raise ValueError("Conflicting second partner: reagent already specifies a structure.")
        if key == _ACYL and str(values["solvent"]).strip().casefold() == "pyridine":
            key += " / pyridine"
        if key == "MsCl/base" and values["solvent"] and _component(_text(values["solvent"])) not in {
                "dcm", "ether", "thf", "dmf", "pyridine"}:
            raise ValueError("Conflicting solvent for mesyl chloride activation.")
        values.update(reagent=key, second=donor or second,
                      solvent=_reaction_solvent(values["solvent"], medium))
        report = fn(*bound.args, **bound.kwargs)
        if printed != key:
            from ._role_inputs import _describe
            components = _describe(printed)
            report["reactivity"].update(printed=printed, components=components)
            report["context"].update(conditions=printed, chemical_stages=printed, stages=components)
            note = f"Explicit conditions: {printed}. Resolved as {key}."
            report["notes"].append(note)
            report["evidence"]["limitations"].append(note)
        return report
    return predict


def _simple(m):
    return (len(Chem.GetMolFrags(m)) == 1 and not m.GetStereoGroups()
            and not any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                        for a in m.GetAtoms()))


def _acyl(m, partner, key, medium, notes):
    if medium not in _DRY | {"pyridine"} or not _simple(m) or not _simple(partner):
        return []
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=O)Cl"))
    donors = partner.GetSubstructMatches(Chem.MolFromSmarts("[NX3!H0,OX2H1,SX2H1]"))
    if len(sites) != 1 or len(donors) != 1:
        return []
    _, carbon, oxygen, chloride = sites[0]
    i, = donors[0]
    donor = partner.GetAtomWithIdx(i)
    if (not _remote_spectators(m, carbon, (oxygen, chloride))
            or not _remote_spectators(partner, i, _ether_oxygens(partner) | {i})
            or any(b.GetBondType() != Chem.BondType.SINGLE and not b.GetIsAromatic()
                   and b.GetIdx() != m.GetBondBetweenAtoms(carbon, oxygen).GetIdx() for b in m.GetBonds())
            or any(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE
                   for b in partner.GetBonds())
            or not donor.GetDegree() and donor.GetAtomicNum() != 7):
        return []
    if donor.GetIsAromatic() or m.GetAtomWithIdx(chloride).GetIsotope():
        return []
    if m.HasSubstructMatch(Chem.MolFromSmarts("cC(=O)Cl")) and len(
            m.GetSubstructMatches(Chem.MolFromSmarts("c-[F,Cl]"))) > 1:
        return []
    base = _CAPTURE.get(key)
    if (not base and donor.GetAtomicNum() == 7 and m.HasSubstructMatch(_ARYL_X)
            and not _acyl_spectators(m)):
        # The fallback uses additional nucleophilic amine to trap HCl.
        # Do not override the polar model's aromatic competition screen.
        notes.append("Additional amine may also displace an activated aryl halide.")
        return []
    if not base:
        base = Chem.MolToSmiles(partner) if donor.GetAtomicNum() == 7 else _BASE_GRAPH["Et3N"]
        notes.append(f"Assumed acid scavenger: {base}.")
    salt = Chem.MolFromSmiles(base)
    n = next(a for a in salt.GetAtoms() if a.GetAtomicNum() == 7)
    n.SetNumExplicitHs(n.GetTotalNumHs() + 1)
    n.SetFormalCharge(1)
    Chem.SanitizeMol(salt)
    g = Chem.RWMol(Chem.CombineMols(m, partner))
    j = m.GetNumAtoms() + i
    atom = g.GetAtomWithIdx(j)
    if atom.GetNumExplicitHs():
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
    g.AddBond(carbon, j, Chem.BondType.SINGLE)
    g.RemoveAtom(chloride)
    Chem.SanitizeMol(g)
    notes.append("Net acid chloride capture with prompt isolation; prolonged aromatic substitution not modeled. "
                 "No stepwise replay is asserted.")
    row = _row(Chem.MolToSmiles(g), "acyl substitution", "net acyl substitution",
               "Replace chloride at the acyl carbon; base captures HCl.",
               "No configuration assigned at the planar carbonyl.",
               dict(broken_bonds=[(carbon, chloride)], formed_bonds=[(carbon, (1, i))],
                    net_inputs=base, coproducts=(Chem.MolToSmiles(salt), "[Cl-]")))
    row["sites"] = {1: (0, carbon), 2: (1, i)}
    return [row]


def _net(m, key, medium, temperature, notes, enumerate_faces):
    """One isolated site only. No reagent analog inherits another profile's replay."""
    if not _simple(m):
        return []
    g = Chem.RWMol(m)
    family, reason, _ = _NET[key]
    stereo = "Retain remote configurations."
    changes = {}
    variants = []
    if key in _OXIDANTS or key in {"PPh3/CBr4", "PPh3/CCl4"}:
        sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4;H1,H2,H3]-[OH]"))
        if len(sites) != 1 or medium not in _OXIDANTS.get(key, _DRY):
            return []
        c, o = sites[0]
        if not _remote_spectators(m, c, (o,)):
            return []
        center = g.GetAtomWithIdx(c)
        if key.startswith("PPh3"):
            if not _accessible(center) or g.GetAtomWithIdx(o).GetIsotope():
                return []
            halogen = "Br" if key.endswith("Br4") else "Cl"
            g.ReplaceAtom(o, Chem.Atom(halogen))
            center.InvertChirality()
            stereo = "Backside displacement inverts the local arrangement, independently of CIP."
            phosphine = "P(c1ccccc1)(c1ccccc1)c1ccccc1"
            changes.update(broken_bonds=[(c, o)], formed_bonds=[(c, halogen)],
                           net_inputs=phosphine + f".{halogen}C({halogen})({halogen}){halogen}",
                           coproducts=("O=" + phosphine, f"{halogen}C({halogen}){halogen}"))
        else:
            if center.GetTotalNumHs() == 3:
                return []
            for atom in (center, g.GetAtomWithIdx(o)):
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
                atom.SetNoImplicit(True)
            g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
            changes.update(bond_order_changes=[(c, o, 1, 2)])
            stereo = "The oxidized carbon becomes planar."
    elif key in _HYDRIDES:
        sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3;H1,H0](=O)[#6]"))
        if not sites or medium not in _HYDRIDES[key]:
            return []
        c, o, _ = sites[0]
        if (not _remote_spectators(m, c, (o,)) or any(
                n.GetAtomicNum() != 6 for n in m.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != o)):
            return []
        g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
        center = g.GetAtomWithIdx(c)
        _gain_h(center)
        _gain_h(g.GetAtomWithIdx(o))
        changes.update(bond_order_changes=[(c, o, 2, 1)])
        stereo = "No facial preference assigned."
        if enumerate_faces and not m.GetAtomWithIdx(c).GetTotalNumHs():
            for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                center.SetChiralTag(tag)
                variants.append(Chem.Mol(g))
    elif key in {"KSAc", "NaSAc"}:
        sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3][Br,I,Cl]"))
        if len(sites) != 1 or medium not in {"", "dmf", "dmso", "acetone"}:
            return []
        c, x = sites[0]
        if not _remote_spectators(m, c, (x,)) or not _accessible(m.GetAtomWithIdx(c)):
            return []
        leaving = m.GetAtomWithIdx(x)
        if leaving.GetIsotope():
            return []
        g.ReplaceAtom(x, Chem.Atom("S"))
        g.InsertMol(Chem.MolFromSmiles("C(=O)C"))
        g.AddBond(x, m.GetNumAtoms(), Chem.BondType.SINGLE)
        metal = "[" + key.removesuffix("SAc") + "+]"
        changes.update(broken_bonds=[(c, x)], formed_bonds=[(c, "S")],
                       net_inputs=metal + ".CC(=O)[S-]", coproducts=(metal, f"[{leaving.GetSymbol()}-]"))
    elif key == "Li/NH3":
        sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4][C]#!@[C][CX4]"))
        if (len(sites) != 1 or medium not in {"", "nh3", "liquidammonia", "nh3(l)"}
                or temperature is not None and not -78 < temperature < -33
                or any(a.GetAtomicNum() != 6 for a in m.GetAtoms())):
            return []
        left, a, b, right = sites[0]
        bond = g.GetBondBetweenAtoms(a, b)
        bond.SetBondType(Chem.BondType.DOUBLE)
        for idx in (a, b):
            _gain_h(g.GetAtomWithIdx(idx))
        bond.SetStereoAtoms(left, right)
        bond.SetStereo(Chem.BondStereo.STEREOE)
        Chem.SetDoubleBondNeighborDirections(g)
        changes.update(bond_order_changes=[(a, b, 3, 2)])
        stereo = "Net anti reduction gives the E alkene."
        if any(a.GetIsAromatic() for a in m.GetAtoms()):
            notes.append("Only the isolated alkyne branch; check competing arene reduction.")
    elif key == _SIA:
        if medium not in _DRY - {"dcm"} or not _isolated_terminal_alkene(m):
            return []
        c, other = m.GetSubstructMatch(Chem.MolFromSmarts("[CH2]=[CH]"))
        g.GetBondBetweenAtoms(c, other).SetBondType(Chem.BondType.SINGLE)
        _gain_h(g.GetAtomWithIdx(other))
        g.AddBond(c, g.AddAtom(Chem.Atom("O")), Chem.BondType.SINGLE)
        changes.update(bond_order_changes=[(c, other, 2, 1)], formed_bonds=[(c, "O")])
    if key != _SIA and sum(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE
                           for b in m.GetBonds()) != int(key in _HYDRIDES or key == "Li/NH3"):
        return []
    products = set()
    for product in variants or [g]:
        Chem.SanitizeMol(product)
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        products.add(Chem.MolToSmiles(product))
    return [_row(s, family, key + " net " + family, reason, stereo, changes.copy())
            for s in sorted(products)]


def _gain_h(atom):
    if atom.GetNoImplicit():
        atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)


def _accessible(center):
    return (not center.IsInRing() and all(n.GetDegree() < 4 and
            n.GetHybridization() == Chem.HybridizationType.SP3 for n in center.GetNeighbors()))


def _chlorination(m, medium):
    from ._additional_paths import _chloride
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4;H1,H2]-[OH]"))
    if len(sites) != 1 or medium not in _DRY | {"pyridine"} or not _simple(m):
        return []
    c, o = sites[0]
    if (_remote_spectators(m, c, (o,)) and _accessible(m.GetAtomWithIdx(c))
            and not m.GetAtomWithIdx(o).GetIsotope()
            and all(b.GetIsAromatic() or b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
        return _chloride(m, c, o, False, True)
    return []
