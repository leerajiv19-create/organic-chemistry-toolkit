"""Competition checks that need both reagent identity and local site context."""

from rdkit import Chem

from ._borohydride import _MEDIA


def _mild_plan(mol, features, plan, medium, temperature):
    """Extend a failed mild comparison only for isolated amides and nitriles."""
    if (not plan or plan["supported"] or medium not in _MEDIA
            or temperature is not None and not 0 <= temperature <= 30):
        return
    active = plan["aldehydes"] + plan["ketones"]
    amides = features.get("amide", ())
    nitriles = features.get("nitrile", ())
    spectators = [c for c, *_ in (*amides, *nitriles)]
    if (not spectators or not 1 <= len(active) <= 4 or len(Chem.GetMolFrags(mol)) != 1
            or mol.GetStereoGroups() or mol.GetRingInfo().NumRings()
            or any(a.GetAtomicNum() not in (6, 7, 8) or a.GetFormalCharge()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in mol.GetAtoms())
            or any(len(Chem.GetShortestPath(mol, i, j)) < 4 for i in active for j in spectators)
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
            != len(active) + len(spectators)
            or len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-C#N"))) != len(nitriles)):
        return
    # Each heteroatom has one assignment. Exclude imides, hydroxamates,
    # activated acyl donors and N substituents other than H or saturated C.
    hetero = [o for _, o in features.get("aldehyde", ())]
    hetero.extend(o for _, _, o, _ in features.get("ketone", ()))
    for c, o, n in amides:
        if (not any(a.GetAtomicNum() == 6 for a in mol.GetAtomWithIdx(c).GetNeighbors())
                or any(a.GetIdx() != c and (a.GetAtomicNum() != 6 or
                       a.GetHybridization() != Chem.HybridizationType.SP3)
                       for a in mol.GetAtomWithIdx(n).GetNeighbors())):
            return
        hetero.extend((o, n))
    hetero.extend(n for _, n in nitriles)
    if sorted(hetero) != [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 6]:
        return
    reason = ("Mild borohydride targets aldehydes and ketones before isolated ordinary "
              "amides or nitriles. No facial preference follows.")
    preferred = active if len(active) == 1 or plan["extent"] == "complete" else []
    if not preferred:
        reason += " Several reducible sites remain; their order is unresolved."
    plan.update(supported=True, preferred_sites=sorted(preferred), retained_amides=[c for c, *_ in amides],
                retained_nitriles=[c for c, _ in nitriles], reason=reason)


def _conflicts(mol, key, features, medium):
    if key in {"LiAlH4", "LiAlH4 (excess) then H2O", "DIBAL-H"} and medium in {
            "acetone", "dmf", "mecn", "acetonitrile", "ethylacetate", "etoac"}:
        yield "The solvent itself accepts hydride. Use a compatible dry medium before aqueous workup."
    if key in {"NaBH4", "NaBH4 (excess)", "NaBH4/CeCl3"}:
        if "acid halide" in features:
            yield "Acyl halide reduction or solvolysis competes; cannot assume an intact acyl halide."
        if medium == "acetone":
            yield "Acetone solvent competes for borohydride; the available hydride amount is unknown."
    if key.endswith("/AlCl3") and mol.HasSubstructMatch(Chem.MolFromSmarts(
            "[N;X3;+0;!$(N-C=O);!$(N-S(=O)=O)]")):
        yield "A free amine binds AlCl3 and can intercept the electrophile. Protect it before ring substitution."


def _ring_competition(mol, rows, medium, temperature, notes):
    """Compare alkylene-linked, para-disubstituted phenyl rings as whole units."""
    if len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings() != 2:
        return False
    # The para bridge occupies the other resonance-directed position.
    ring = "-[c]1[cH][cH]c(-[CH2])[cH][cH]1"
    donors = mol.GetSubstructMatches(Chem.MolFromSmarts("[CH3,CH2]-[OX2]" + ring))
    if not donors:
        return False
    if len(donors) == 2:
        notes.append("Both rings have an alkoxy donor. A local directing score cannot distinguish "
                     "their overall reactivity.")
        return True
    acceptors = mol.GetSubstructMatches(Chem.MolFromSmarts(
        "[$(C#N),$([N+](=O)[O-]),$(C(F)(F)F)]" + ring))
    if len(acceptors) != 1:
        return False
    donor, acceptor = donors[0], acceptors[0]
    bridge = Chem.GetShortestPath(mol, donor[5], acceptor[4])
    if (not bridge or any(a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                          or (a.GetFormalCharge() and a.GetAtomicNum() not in (7, 8))
                          for a in mol.GetAtoms())
            or any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 or
                   mol.GetAtomWithIdx(i).GetTotalNumHs() != 2 for i in bridge[1:-1])):
        notes.append("The bridge is not a simple saturated chain. Inter-ring competition is unresolved.")
        return True
    assigned = {*donor, *acceptor, *bridge}
    assigned.update(n.GetIdx() for n in mol.GetAtomWithIdx(acceptor[0]).GetNeighbors())
    if any(a.GetIdx() not in assigned
           and not (a.GetAtomicNum() == 6 and a.GetTotalNumHs() == 3
                    and mol.GetBondBetweenAtoms(a.GetIdx(), donor[0]))
           for a in mol.GetAtoms()):
        notes.append("Additional substituents fall outside the two-ring comparison.")
        return True
    if medium or temperature is not None:
        notes.append("No inter-ring comparison under modified conditions.")
        return True
    directed = {donor[3], donor[-1]}
    if not any(r["sites"][1][1] in directed for r in rows):
        return True
    reason = ("The saturated bridge separates the two pi systems. Alkoxy donation favors attack "
              "ortho to oxygen on its ring; the para position is occupied. The electron-withdrawing "
              "group deactivates the other ring even at its locally preferred sites.")
    for row in rows:
        row["within"] = int(row["sites"][1][1] in directed)
        row["selectivity"] = reason
    notes.append(reason)
    return False


def _competition(mol, key, features, rows, medium, temperature, notes):
    """Retain individual events without promoting them to a selective endpoint."""
    if key in {"Br2/FeBr3", "Cl2/FeCl3"}:
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[#6]=,#[#6]")):
            notes.append("Halogen addition to the nonaromatic pi bond competes with ring substitution. "
                         "Only ring candidates are shown; no overall preference.")
            return True
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4;!H0]-[$([CH]=O),$(C(=O)-[#6])]")):
            notes.append("An enolizable carbonyl can also undergo alpha halogenation. "
                         "Ring substitution alone cannot establish selectivity.")
            return True
    if key in {"HNO3/H2SO4", "SO3/H2SO4"} and "acetal or ketal" in features:
        notes.append("Strong acid can unmask the carbonyl. Ring predictions assume the mask survives; "
                     "the order of cleavage and substitution is unresolved.")
        return True
    if key in {"HNO3/H2SO4", "Br2/FeBr3", "Cl2/FeCl3"} and all(
            r["template"].startswith("aromatic ") for r in rows):
        return _ring_competition(mol, rows, medium, temperature, notes)
    if key in {"NaBH4/CeCl3", "DIBAL-H", "LiAlH4"}:
        groups = {"aldehyde", "ketone", "acid halide"}
        if key != "NaBH4/CeCl3":
            groups.update({"ester", "amide", "nitrile", "strained epoxide", "acid"})
        if sum(len(features.get(group, ())) for group in groups) > 1:
            notes.append("Several groups can accept hydride. Single-site products do not establish "
                         "reaction order or exhaustive conversion.")
            return True
    return False
