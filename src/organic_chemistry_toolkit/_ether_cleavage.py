"""First cleavage of simple ethers: distinguish the carbon attached to O from its neighbors."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_ACIDS = {"HBr": "Br", "HI": "I", "TFA": "OC(=O)C(F)(F)F"}
_ETHER = Chem.MolFromSmarts("[#6]-[O;D2;X2;!R]-[#6]")
_TERT_BUTYL = Chem.MolFromSmarts("[O]-[CX4]([CH3])([CH3])[CH3]")


def _register(add):
    add("HI|hydrogen iodide|hydroiodic acid", "ether cleavage",
        "Protonate oxygen, then displace the protonated ether or trap a tertiary cation.",
        "One cleavage of a simple aryl alkyl, symmetric primary, unhindered primary/secondary or tert-butyl ether.",
        "CCOc1ccccc1", "ether cleavage with HI")
    add("TFA|trifluoroacetic acid|CF3CO2H|CF3COOH", "ether cleavage",
        "Ionization releases the alcohol or phenol. Loss of a proton gives isobutene.",
        "Simple tert-butyl ethers; illustrative acid regeneration, no trapping ratio.",
        "CC(C)(C)Oc1ccccc1", "tert-butyl ether acidolysis")


def _site(m, key):
    matches = m.GetSubstructMatches(_ETHER)
    if (len(matches) != 1 or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or (a.GetAtomicNum() != 6 and a.GetIdx() != matches[0][1])
                   for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds())):
        return None
    a, oxygen, b = matches[0]
    tert = m.GetSubstructMatch(_TERT_BUTYL)
    if tert:
        return oxygen, tert[1], tert[2]
    if key == "TFA":
        return None
    if m.GetAtomWithIdx(a).GetIsAromatic():
        a, b = b, a
    if not m.GetAtomWithIdx(b).GetIsAromatic():
        ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
        if ranks[a] != ranks[b]:
            if m.GetAtomWithIdx(b).GetTotalNumHs() > m.GetAtomWithIdx(a).GetTotalNumHs():
                a, b = b, a
            if (key != "HI" or m.GetRingInfo().NumRings() or m.GetAtomWithIdx(b).GetTotalNumHs() != 1
                    or any(n.GetAtomicNum() == 6 and n.GetDegree() > 2 for n in m.GetAtomWithIdx(a).GetNeighbors())):
                return None
    carbon = m.GetAtomWithIdx(a)
    if carbon.GetIsAromatic() or not carbon.GetTotalNumHs():
        return None
    # Avoid crowded, resonance-stabilized and constrained secondary sites.
    if carbon.GetTotalNumHs() == 1 and (
            not m.GetAtomWithIdx(b).GetIsAromatic() or m.GetStereoGroups()
            or any(atom.GetAtomMapNum() or atom.GetIsotope() for atom in m.GetAtoms())
            or any(n.GetTotalNumHs() < 2 or n.GetIsAromatic()
                   for n in carbon.GetNeighbors() if n.GetIdx() != oxygen)
            or (carbon.IsInRing() and not any(carbon.IsInRingSize(i) for i in (5, 6, 7)))):
        return None
    if any(n.GetAtomicNum() == 6 and n.GetDegree() == 4 for n in carbon.GetNeighbors()):
        return None
    return oxygen, a, None


def _flow(m, key, site):
    oxygen, carbon, beta = site
    acid = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_ACIDS[key])),
                [acid, beta] if key == "TFA" else [acid])
    p.proton("Protonate ether oxygen so the leaving fragment can depart neutral", acid, oxygen)
    if beta is None:
        from ._carbon_substitution import _invert
        before = p.state
        p.step("Halide attacks the accessible alkyl carbon as its C–O bond breaks",
               (acid, (acid, carbon), .35), ((carbon, oxygen), oxygen, -.35))
        _invert(before, p.state, carbon, oxygen)
    else:
        p.step("Ionize the tertiary C–O bond to release a neutral oxygen fragment",
               ((carbon, oxygen), oxygen, .35))
        if key == "TFA":
            h = p.hydrogen(beta)
            p.step("Trifluoroacetate removes a beta H, giving isobutene and regenerating acid",
                   (acid, (acid, h), .35), ((beta, h), (beta, carbon), -.35))
        else:
            p.step("Halide traps the tert-butyl cation", (acid, (acid, carbon), .35))
    return p


def _predict(m, key, medium, notes):
    site = _site(m, key)
    if not site:
        return None
    if medium not in {"", "water", "h2o", "aqueous", "dcm", "ch2cl2", "acoh"}:
        notes.append("Outside the simple acid cleavage solvent model.")
        return []
    oxygen, carbon, beta = site
    path = _flow(m, key, site)
    fragments = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in Chem.GetMolFrags(path.state, asMols=True)]
    extras = ()
    if key == "TFA":
        extras = (Chem.CanonSmiles(_ACIDS[key]),)
        fragments.remove(extras[0])
    kind = "E1" if key == "TFA" else "SN1" if beta is not None else "SN2"
    reason = {
        "SN1": "Backside attack at tertiary carbon is blocked. Ionization allows halide capture; E1 can compete.",
        "SN2": "Halide attacks the methyl or primary carbon directly bonded to oxygen. No primary cation is needed.",
        "E1": "The weakly nucleophilic conjugate base can remove a beta proton after tertiary ionization.",
    }[kind]
    secondary = kind == "SN2" and m.GetAtomWithIdx(carbon).GetTotalNumHs() == 1
    if secondary:
        reason = ("Conditional on direct displacement at secondary carbon. "
                  "Ionization and elimination can compete; no single pathway is preferred.")
    if any(a.GetIsAromatic() for a in m.GetAtomWithIdx(oxygen).GetNeighbors()):
        reason += " The aryl C–O bond stays intact: aromatic sp² carbon cannot undergo ordinary backside SN2."
    elif kind == "SN2" and any(a.GetTotalNumHs() == 1 for a in m.GetAtomWithIdx(oxygen).GetNeighbors()):
        reason += " Backside approach is less crowded here than at the secondary carbon."
    notes[:] = [("One acid cleavage event. Both displayed fragments form together. "
                 "Further alcohol conversion, trapping ratios and yields are not modeled.")]
    name = "tert-butyl ether acidolysis" if key == "TFA" else "ether cleavage with " + key
    changes = {"ether_site": site, "net_inputs": _ACIDS[key], "coproducts": extras}
    stereo = ("Backside attack inverts the specified alkyl center on this path only."
              if secondary else "No stereogenic substitution center assigned.")
    row = _row(fragments[0], kind, name, reason, stereo, changes)
    row.update(products=tuple(sorted(fragments)), sites={1: (0, carbon), 2: (0, oxygen)})
    return [row]


def _path(m, key, row):
    site = _site(m, key)
    if not site or site != row.changes["ether_site"]:
        raise ValueError("Incorrect ether cleavage site.")
    p = _flow(m, key, site)
    if not p.matches(row.products[0], [*row.products[1:], *row.changes["coproducts"]]):
        raise ValueError("Ether cleavage must reproduce both products.")
    return p.steps
