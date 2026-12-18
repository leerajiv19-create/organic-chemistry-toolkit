"""Couple named conditions to bounded graph search. Never promote an intermediate by mass."""

import json
from functools import lru_cache

from rdkit import Chem

from ._electronic import _orbital_sites
from ._exam_workups import _row
from ._ionic_reagent import _anions

_ACTIVE = {key: ion for ion, key in _anions.items()}
_ACTIVE.update({"NaNH2": "[NH2-]", "NaOtBu": "CC(C)(C)[O-]", "HBr": "Br", "HCl": "Cl"})
_ACYL = "acyl chloride + nucleophile"
_SULFONATE = Chem.MolFromSmarts("[CX4]-[O;X2]-S(=O)(=O)-[#6]")
_NEW = {"NaCCH": "ethynyl", "NaI": "iodide", "NaBr": "bromide", "NaNH2": "amine"}


def _register(add, partners):
    for label, substrate in [("NaI|sodium iodide", "CCCBr"), ("NaBr|sodium bromide", "CCCl"),
                             ("NaCCH|sodium acetylide|sodium ethynide|NaC#CH", "CCCBr")]:
        name = label.split("|")[0]
        add(label, "polar displacement", "The anion attacks the carbon opposite its leaving group.",
            "One simple methyl or primary halide. Halide exchange is reversible; "
            "acetylide requires a compatible dry medium.", substrate, "halide to " + _NEW[name])
    add(_ACYL, "acyl substitution", "N or O adds at the electrophilic carbonyl before elimination.",
        "Acid chloride with amine or alcohol assumes acid scavenging. Simple ester aminolysis may need heat.",
        "CCC(=O)Cl", "acylation by amine", "acylation by alcohol")
    partners[_ACYL] = "CN"


@lru_cache(maxsize=192)
def _checked(smiles, depth):
    from ._path_review import _review_search

    return json.dumps(_review_search(smiles, depth, 32), allow_nan=False)


def _search(smiles, depth):
    # Keep the cache immutable, including arrow histories returned to notebook users.
    return json.loads(_checked(smiles, depth))


def _single(m):
    return (len(Chem.GetMolFrags(m)) == 1 and m.GetNumAtoms() <= 32 and
            all(not (a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum())
                for a in m.GetAtoms()))


def _acylation(m, partner, medium, notes):
    if medium not in {"", "dcm", "thf", "ether", "dryether", "drythf", "pyridine"}:
        notes.append("Check hydrolysis and solvent competition; outside the dry acylation model.")
        return []
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=O)Cl"))
    donors = [a for a in partner.GetAtoms() if a.GetAtomicNum() in (7, 8)]
    if not (_single(m) and _single(partner) and len(sites) == len(donors) == 1
            and all(a.GetAtomicNum() == 6 or a.GetIdx() in sites[0] for a in m.GetAtoms())
            and all(a.GetAtomicNum() in (6, 7, 8) for a in partner.GetAtoms())):
        notes.append("Use a single acid chloride and a monofunctional amine or alcohol.")
        return []
    donor = donors[0]
    nitrogen = donor.GetAtomicNum() == 7
    if (not donor.GetTotalNumHs() or not donor.GetDegree() or donor.GetIsAromatic()
            or any(n.GetAtomicNum() != 6 or not (n.GetHybridization() == Chem.HybridizationType.SP3
                   or (nitrogen and n.GetIsAromatic())) for n in donor.GetNeighbors())):
        return []
    s = Chem.MolToSmiles(partner)
    base = s if nitrogen else "CCN(CC)CC"
    notes.append("Assumed acid scavenger: " + ("a second amine equivalent." if nitrogen else "triethylamine."))
    mixture = ".".join((Chem.MolToSmiles(m), s, base))
    data = _search(mixture, 3)
    _, carbon, _, chloride = sites[0]
    # Independent direct join. Accept only a complete replay with this exact
    # endpoint, including the starting materials' isotope and stereo labels.
    graph = Chem.RWMol(Chem.CombineMols(m, partner))
    index = m.GetNumAtoms()+donor.GetIdx()
    graph.AddBond(carbon, index, Chem.BondType.SINGLE)
    atom = graph.GetAtomWithIdx(index)
    if atom.GetNumExplicitHs():
        atom.SetNumExplicitHs(atom.GetNumExplicitHs()-1)
    graph.RemoveAtom(chloride)
    Chem.SanitizeMol(graph)
    product = Chem.MolToSmiles(graph)
    for path in data["paths"]:
        if (product in path["smiles"].split(".") and "[Cl-]" in path["smiles"].split(".")
                and sorted(step["kind"] for step in path["steps"]) ==
                ["carbonyl addition", "carbonyl reformation", "proton transfer"]):
            row = _row(product, "acyl substitution", "acylation by " + ("amine" if nitrogen else "alcohol"),
                       "Addition and collapse verified separately from proton transfer.",
                       "No stereocenter at the final trigonal acyl carbon.",
                       {"broken_bonds": [(carbon, chloride)], "formed_bonds": [(carbon, (1, donor.GetIdx()))]})
            row.update(sites={1: (0, carbon), 2: (1, donor.GetIdx())}, _history=dict(input=mixture, **path))
            extras = path["smiles"].split(".")
            extras.remove(product)
            row["changes"].update(net_inputs=base, coproducts=tuple(extras))
            return [row]
    notes.append("No fully checked neutral acyl substitution endpoint reached.")
    return []


def _sulfonate_paths(m, key, medium, notes):
    sites = m.GetSubstructMatches(_SULFONATE)
    if not _single(m) or len(sites) != 1:
        return []
    alpha, oxygen, *_ = sites[0]
    center = m.GetAtomWithIdx(alpha)
    graph = Chem.RWMol(m)
    graph.RemoveBond(alpha, oxygen)
    graph.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    fragments = Chem.GetMolFrags(graph, asMols=True)
    if len(fragments) != 2:
        return []
    leaving, substrate = sorted(fragments, key=Chem.GetFormalCharge)
    anion = Chem.MolToSmiles(leaving)
    if anion not in {Chem.CanonSmiles(s) for s in ("CS(=O)(=O)[O-]", "FC(F)(F)S(=O)(=O)[O-]",
                                                  "Cc1ccc(S(=O)(=O)[O-])cc1")}:
        return []
    if any(a.GetAtomicNum() != 6 for a in substrate.GetAtoms()):
        return []
    exchange = key in {"NaI", "KI", "NaBr"}
    if exchange:
        if center.GetTotalNumHs() < 2 or medium not in {"", "acetone", "dmf", "dmso", "mecn", "acetonitrile"}:
            return []
        donor = "[Br-]" if key == "NaBr" else "[I-]"
        routes = {"substitution": "SN2"}
    else:
        if (center.GetDegree() != 4 or substrate.GetRingInfo().NumRings()
                or any(b.GetBondTypeAsDouble() != 1 for b in substrate.GetBonds())
                or medium not in {"", key.lower(), "methanol" if key == "MeOH" else "ethanol"}):
            return []
        alcohol = "CO" if key == "MeOH" else "CCO"
        donor = alcohol + "." + alcohol
        routes = {"ionization → cation capture → proton transfer": "SN1", "ionization → E1": "E1"}
        notes.append("Alcohol solvent doubles as a base. Ionization allows both capture and elimination; "
                     "a product ratio and stereochemical distribution are unresolved.")
    mixture = Chem.MolToSmiles(m) + "." + donor
    rows = []
    for path in _search(mixture, 1 if exchange else 3)["paths"]:
        mechanism = routes.get(path["moves"])
        parts = path["smiles"].split(".")
        if not mechanism or anion not in parts:
            continue
        parts.remove(anion)
        if not exchange:
            protonated = alcohol[:-1] + "[OH2+]"
            if protonated not in parts:
                continue
            parts.remove(protonated)
            if mechanism == "E1":
                if alcohol not in parts:
                    continue
                parts.remove(alcohol)
        if len(parts) != 1:
            continue
        row = _row(parts[0], mechanism, f"alkyl sulfonate {mechanism} ({key})",
                   "Sulfonate departure leaves a resonance-stabilized anion.",
                   "No face preference assigned.", {"broken_bonds": [(alpha, oxygen)]})
        row.update(sites={1: (0, alpha)}, _history=dict(input=mixture, **path))
        rows.append(row)
    return rows


def _from_search(m, key, medium, notes, partner, temperature):
    if key == _ACYL:
        return _acylation(m, partner, medium, notes)
    if key not in _NEW:
        return None
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3;X4]-[Cl,Br,I]"))
    if (not _single(m) or len(sites) != 1 or any(a.GetAtomicNum() != 6 and
            a.GetIdx() != sites[0][1] for a in m.GetAtoms())):
        return None if key == "NaNH2" else []
    alpha, x = sites[0]
    halogen = m.GetAtomWithIdx(x).GetSymbol()
    open_site = all(a.GetAtomicNum() != 6 or a.GetDegree() <= 2
                    for a in m.GetAtomWithIdx(alpha).GetNeighbors())
    if key in {"NaNH2", "NaCCH"}:
        if medium not in {"", "nh3", "liquidammonia", "thf", "ether", "drythf", "dryether"} or any(
                b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()):
            notes.append("Use a saturated primary halide and a compatible dry medium.")
            return []
    elif (key == "NaI" and halogen == "I") or (key == "NaBr" and halogen == "Br"):
        return []
    if not any(s["role"] == "acceptor" and s["atom"] == alpha for s in _orbital_sites(m)):
        return []
    text = Chem.MolToSmiles(m, canonical=False)
    order = json.loads(m.GetProp("_smilesAtomOutputOrder"))
    mixture = text + "." + _ACTIVE[key]
    data = _search(mixture, 1)
    rows = []
    for path in data["paths"]:
        step, = path["steps"]
        transfer = step["transfers"]
        if step["kind"] not in ("substitution", "E2") or transfer[-1]["target"] != order.index(x):
            continue
        parts = path["smiles"].split(".")
        parts.remove(f"[{halogen}-]")
        elimination = step["kind"] == "E2"
        if elimination:
            parts.remove("N" if key == "NaNH2" else "C#C")
        if len(parts) != 1:
            continue
        row = _row(parts[0], "E2" if elimination else "SN2",
                   "dehydrohalogenation" if elimination else "halide to " + _NEW[key],
                   "A strong base may remove a beta H." if elimination else "Accessible C–X acceptor.",
                   "Anti alignment required." if elimination else "Backside displacement.",
                   {"broken_bonds": [(alpha, x)], "pair_transfers": transfer})
        row.update(sites={1: (0, order[transfer[1]["source"][0]]), 2: (0, alpha)} if elimination
                   else {1: (0, alpha)}, _discovered=True, _history=dict(input=mixture, **path))
        if not elimination and open_site and (temperature is None or temperature <= 30):
            if key == "NaCCH" and halogen in {"Br", "I"} and medium in {"drythf", "nh3", "liquidammonia"}:
                row.update(priority=1, selectivity="An unhindered primary or methyl site favors acetylide "
                           "alkylation in the stated medium. Heating or branching can change the competition.")
        rows.append(row)
    if rows:
        notes.append("Products from explicit electron movements with independent ledger and endpoint checks. "
                     "The spectator counterion is omitted. No conversion or product ratio inferred.")
    return rows


def _corroborate(report, mol, partner, histories):
    """Cross-check pre-existing single-step products; never turn a search miss into a rejection."""
    key = report["reagent"]
    ion = _ACTIVE.get(key)
    if key == "alkoxide or thiolate" and partner is not None:
        ion = Chem.MolToSmiles(partner)
    if (not ion or not _single(mol) or histories or report["candidates"].empty
            or not any(r.mechanism in {"SN2", "E2", "polar addition"}
                       for r in report["candidates"].itertuples())):
        return
    mixture = Chem.MolToSmiles(mol) + "." + ion
    depth = 2 if key in {"HBr", "HCl"} else 1
    try:
        data = _search(mixture, depth)
    except (ValueError, RuntimeError):
        report["notes"].append("Explicit-mixture replay outside the bounded polar model.")
        return
    kinds = {"SN2": "substitution", "E2": "E2", "polar addition": "alkene protonation → cation capture"}
    for i, row in enumerate(report["candidates"].itertuples(), 1):
        if len(row.products) != 1:
            continue
        product = Chem.CanonSmiles(row.products[0])
        for path in data["paths"]:
            if path["moves"] == kinds.get(row.mechanism) and product in path["smiles"].split("."):
                histories[i] = dict(input=mixture, **path)
                break
