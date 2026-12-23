"""Explicit exhaustive workups. Keep one-event predictions separate."""

from itertools import product

from rdkit import Chem

from ._exam_workups import _row
from .planning import _stereospecific_alkene_addition

_SURFACES = {f"H2/{metal}-C (excess)": metal for metal in ("Pd", "Pt")}
_ALL = {
    **dict.fromkeys(_SURFACES, ("polyene hydrogenation", "[C]=[C]", "C=CCC=C",
                               "Syn hydrogen delivery at each separate alkene; no face preference.")),
    "NaBH4 (excess)": ("polycarbonyl reduction", None,
                       "CC(=O)CCC=O", "Hydride addition and protonation at each aldehyde or ketone."),
    "PCC (excess)": ("polyol oxidation", "[CX4;H1,H2]-[OH]", "CC(O)CCCO",
                     "Dry oxidation of primary and secondary alcohols to aldehydes and ketones."),
}
_HX = {"HCl (excess)": "Cl", "HBr (excess)": "Br"}
_QUENCH = "Grignard (1 equiv, acid quench)"
_ALPHA_BR = "Br2 excess/NaOMe"


def _register(add, partners):
    add(_ALPHA_BR + "|excess Br2/NaOMe", "enolate bromination",
        "Methoxide removes an alpha hydrogen. Bromination makes the remaining alpha hydrogen "
        "more acidic, permitting a second substitution.",
        "One saturated ketone with a single enolizable CH2 next to the carbonyl. "
        "Assumes excess bromine in methanolic base. Methyl ketones and competing sites excluded.",
        "CC(C)(C)C(=O)CC", "exhaustive alpha bromination")
    add(_QUENCH + "|1 equiv Grignard|1 equivalent Grignard", "acid-base reaction",
        "A carboxylic acid transfers its proton to the carbon donor. One equivalent is consumed "
        "before carbonyl addition.", "Single carboxylic acid, one RMgX equivalent in dry ether or THF, "
        "before aqueous workup. Reports the carboxylate without its magnesium counterion.",
        "CC(=O)O", "carboxylic acid Grignard quench")
    partners[_QUENCH] = "C[Mg]Br"
    for name, (label, _, example, explanation) in _ALL.items():
        if name in _SURFACES:
            metal = _SURFACES[name]
            add(name + f"|excess H2/{metal}-C|excess H2/{metal}/C|H2/{metal} (excess)|H2/{metal}/C (excess)", label,
                "Hydrogen reduces each nonaromatic C=C or C≡C. Alkene hydrogen delivery is syn.",
                "1–4 separate sites. Retains aromatic rings and simple ketones under mild conditions. "
                "No order, facial preference or yield inferred.", example, label)
            continue
        if name == "NaBH4 (excess)":
            add(name, label, explanation,
                "1–4 aldehydes or ketones, optionally with ordinary esters. Saturated chains or "
                "one 5–7 membered carbocycle. Assumes mild conditions and sufficient hydride.",
                example, label)
            continue
        add(name, label, explanation,
            "Explicit excess only: 2–4 independent sites in a single neutral acyclic molecule. "
            "No competing functions, cumulated bonds, or yield estimates.", example, label)
    for name, x in _HX.items():
        hx = "H" + x
        add(f"{name}|excess {hx}|2 {hx}|2 equiv {hx}|{hx} (2 equiv)|{hx} excess",
            "double hydrohalogenation",
            "The first addition makes a vinyl halide. In the second, halogen lone-pair donation "
            "can stabilize positive charge on the carbon already bearing halogen.",
            "Two polar additions to one acyclic hydrocarbon alkyne. No peroxides, other pi bonds "
            "or aqueous competition. Internal orientations are not ranked.",
            "CCC#C", f"alkyne double {hx} addition")


def _jones_endpoint(mol, row, medium):
    """Single oxygen, no other pi system, ordinary aqueous Jones conditions."""
    if (medium not in {"", "acetone", "water", "h2o", "aqueous", "acetone/h2o"}
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1
            or any(b.GetBondType() != Chem.BondType.SINGLE and
                   b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum()
                   for b in mol.GetBonds())
            or any(len(ring) not in (5, 6, 7) for ring in mol.GetRingInfo().AtomRings())
            or mol.GetRingInfo().NumRings() > 1):
        return False
    if row["template"] == "Jones secondary alcohol oxidation":
        row["selectivity"] = ("Oxidation gives a ketone. Further oxidation would require C–C "
                              "cleavage, so the ketone is expected under ordinary Jones conditions.")
    else:
        row["selectivity"] = ("With sufficient aqueous Jones reagent the aldehyde forms a hydrate "
                              "that oxidizes to the acid. Stopping at the aldehyde is unlikely.")
    return True


def _simple_lactone_endpoint(mol, row, medium):
    """The aldehyde released by acyl cleavage reacts faster than the original ester."""
    if (row["template"] != "LiAlH4 lactone reduction"
            or medium not in {"", "ether", "dryether", "diethylether", "thf", "drythf"}
            or len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings() != 1
            or len(mol.GetRingInfo().AtomRings()[0]) not in (5, 6)
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 2
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 1):
        return False
    row["selectivity"] = ("Assuming sufficient hydride and aqueous workup, the ring-opened aldehyde "
                          "is more readily reduced than the ester. Expect the diol rather than stopping "
                          "at the aldehyde. Unspecified starting configurations remain unspecified.")
    return True


def _acid_quench(mol, donor, medium, notes):
    from ._reaction_audit import _ledger

    acids = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OH]"))
    from ._site_reasoning import _GRIGNARD
    metals = donor.GetSubstructMatches(_GRIGNARD)
    if (medium not in {"", "ether", "dryether", "diethylether", "thf", "drythf"}
            or len(acids) != 1 or len(metals) != 1
            or any(len(Chem.GetMolFrags(m)) != 1 or any(
                a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomMapNum()
                for a in m.GetAtoms()) for m in (mol, donor))
            or any(a.GetAtomicNum() not in (6, 8) or (a.GetAtomicNum() == 8
                   and a.GetTotalNumHs() and a.GetIdx() != acids[0][2]) for a in mol.GetAtoms())
            or any(a.GetAtomicNum() != 6 and a.GetIdx() not in metals[0][1:] for a in donor.GetAtoms())):
        notes.append("Need one free carboxylic acid, one hydrocarbon RMgX and a compatible dry medium.")
        return []
    oxygen = acids[0][2]
    carbon, magnesium, halide = metals[0]
    acid = Chem.RWMol(mol)
    o = acid.GetAtomWithIdx(oxygen)
    o.SetNumExplicitHs(0)
    o.SetFormalCharge(-1)
    Chem.SanitizeMol(acid)
    rest = Chem.RWMol(donor)
    rest.RemoveBond(carbon, magnesium)
    rest.RemoveBond(magnesium, halide)
    rest.GetAtomWithIdx(magnesium).SetFormalCharge(2)
    rest.GetAtomWithIdx(halide).SetFormalCharge(-1)
    c = rest.GetAtomWithIdx(carbon)
    c.SetNumExplicitHs(0)
    c.SetNoImplicit(False)
    c.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(rest)
    if _ledger([mol, donor], [acid, rest]):
        notes.append("Quench inventory could not be balanced.")
        return []
    notes.append(f"Balanced formal products: {Chem.MolToSmiles(acid)}.{Chem.MolToSmiles(rest)}. "
                 "Only the substrate ion is listed. Magnesium coordination is omitted. "
                 "Acidic workup would protonate it again.")
    row = _row(Chem.MolToSmiles(acid), "proton transfer", "carboxylic acid Grignard quench",
               "One equivalent is spent on the acidic O–H site, leaving other carbonyl groups intact.",
               "Substrate stereochemistry retained.", {"donor_bond_broken": (carbon, magnesium),
               "proton_transfer": ((0, oxygen), (1, carbon)), "other_fragments": Chem.MolToSmiles(rest)})
    row["sites"] = {1: (0, oxygen), 2: (1, carbon)}
    return [row]


def _alpha_bromination(mol, medium, notes):
    ketones = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]C(=O)[CX4]"))
    if (medium not in {"", "meoh", "methanol"} or len(ketones) != 1
            or len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings() > 1
            or any(len(r) not in (5, 6, 7) for r in mol.GetRingInfo().AtomRings())
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in mol.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 1):
        notes.append("Use one simple saturated ketone with methanolic base.")
        return []
    left, carbonyl, _, right = ketones[0]
    counts = {i: mol.GetAtomWithIdx(i).GetTotalNumHs() for i in (left, right)}
    if 3 in counts.values():
        notes.append("Methyl ketones can undergo haloform cleavage; do not stop at a dibromide.")
        return []
    if sorted(counts.values()) != [0, 2]:
        notes.append("Need one alpha CH2 and no alpha hydrogen on the other side.")
        return []
    alpha = max(counts, key=counts.get)
    graph = Chem.RWMol(mol)
    atom = graph.GetAtomWithIdx(alpha)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(False)
    steps = []
    for n in (1, 2):
        graph.AddBond(alpha, graph.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        steps.append(dict(template=f"Alpha bromination {n} at C[{alpha}]", product=Chem.MolToSmiles(graph)))
    row = _row(steps[-1]["product"], "enolate bromination", "exhaustive alpha bromination",
               "Both alpha hydrogens can be replaced. Base-induced rearrangement is not assessed.",
               "The temporary stereocenter loses its configuration on re-enolization.",
               {"steps": steps, "Br2_equivalents": 2})
    row["sites"] = {1: (0, alpha), 2: (0, carbonyl)}
    return [row]


def _double_hx(key, mol, medium, notes):
    x = _HX[key]
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("C#C"))
    if (medium not in {"", "dcm", "ch2cl2", "ccl4", "dichloromethane"}
            or len(sites) != 1 or len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings()
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetIsotope() or a.GetAtomMapNum() for a in mol.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.TRIPLE)
                   for b in mol.GetBonds())):
        notes.append("Use one isolated hydrocarbon alkyne under polar, nonaqueous conditions.")
        return []
    a, b = sites[0]
    ends = [i for i in (a, b) if mol.GetAtomWithIdx(i).GetDegree() == 2]
    terminal = len(ends) == 1
    reason = ("Markovnikov orientation: H adds twice at the terminal carbon." if terminal else
              "Compare geminal products at both ends. Equivalent orientations give one structure.")
    rows = {}
    for site in ends or [a]:
        edited = Chem.RWMol(mol)
        for i in (a, b):
            atom = edited.GetAtomWithIdx(i)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        steps = []
        for order in (Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            edited.GetBondBetweenAtoms(a, b).SetBondType(order)
            edited.AddBond(site, edited.AddAtom(Chem.Atom(x)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(edited)
            smiles = Chem.MolToSmiles(edited)
            steps.append(dict(template=f"Add H{x} with {x} at C[{site}]", product=smiles))
        row = _row(smiles, "double hydrohalogenation", f"alkyne double H{x} addition", reason,
                   "Intermediate E/Z unresolved; two identical halogens at the final site.", {"steps": steps})
        row["sites"] = {1: (0, site), 2: (0, b if site == a else a)}
        rows.setdefault(smiles, row)
    return list(rows.values())


def _complete_hydrogenation(mol, notes, *, minimum=2):
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[C]=,#[C]"))
    ends = {i for pair in sites for i in pair}
    if (not minimum <= len(sites) <= 4 or len(ends) != 2 * len(sites)
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   or (a.GetIdx() in ends and a.GetNoImplicit()) for a in mol.GetAtoms())):
        return []
    ketones = mol.GetSubstructMatches(Chem.MolFromSmarts("[#6][C](=O)[#6]"))
    if sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != len(ketones):
        return []
    edited = Chem.RWMol(mol)
    alkenes, changes = [], []
    for a, b in sites:
        bond = edited.GetBondBetweenAtoms(a, b)
        order = int(bond.GetBondTypeAsDouble())
        changes.append((a, b, order, 1))
        if order == 3:
            bond.SetBondType(Chem.BondType.SINGLE)
        else:
            alkenes.append((a, b))
    Chem.SanitizeMol(edited)
    products = set()
    for variant in _reduce_pi(edited, alkenes):
        for bond in variant.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        products.add(Chem.MolToSmiles(variant))
    equivalents = sum(order - 1 for _, _, order, _ in changes)
    notes.append(f"Full C–C reduction consumes {equivalents} H2 per molecule. Assumes mild conditions "
                 "that retain aromatic rings and ketones. Site order and face preference unresolved.")
    return [_row(s, "hydrogenation", "polyene hydrogenation",
                 f"Complete reduction of {len(sites)} sites with sufficient H2.",
                 "Syn at each alkene; both faces considered where distinguishable.",
                 {"bond_order_changes": changes, "H2_equivalents": equivalents}) for s in sorted(products)]


def _reduce_pi(mol, sites):
    # Keep the original indices and stereo references throughout. Each C=C
    # contributes two correlated approaches, not four independent tags.
    variants = [mol]
    # Establish syn ring relationships before testing exocyclic faces:
    # the two ring paths may become distinguishable only after that step.
    for a, b in sorted(sites, key=lambda pair: not mol.GetBondBetweenAtoms(*pair).IsInRing()):
        following = []
        for start in variants:
            edited = Chem.RWMol(start)
            bond = edited.GetBondBetweenAtoms(a, b)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondType(Chem.BondType.SINGLE)
            for atom in edited.GetAtoms():
                atom.SetIntProp("react_atom_idx", atom.GetIdx())
                atom.SetIntProp("old_mapno", 1 if atom.GetIdx() == a else 2 if atom.GetIdx() == b else 0)
            following.extend(_stereospecific_alkene_addition(start, edited, atomic_num=1, anti=False))
        variants = following
    return variants


def _exhaustive(key, mol, medium, faces, notes, plan=None):
    if key in _HX:
        return _double_hx(key, mol, medium, notes)
    if key in _SURFACES:
        return _complete_hydrogenation(mol, notes, minimum=1)
    label, pattern, _, explanation = _ALL[key]
    if key == "NaBH4 (excess)":
        if not plan or not plan["supported"]:
            return []
        sites = [(i, j) for i, j in mol.GetSubstructMatches(Chem.MolFromSmarts("C=O"))
                 if i in plan["preferred_sites"]]
        return _redox(mol, sites, label, explanation, False, faces, notes)
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
    ends = {i for pair in sites for i in pair}
    if (not 2 <= len(sites) <= 4 or len(ends) != 2*len(sites)
            or len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings()
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   or a.GetNumRadicalElectrons() or (a.GetAtomicNum() == 8 and a.GetIdx() not in ends)
                   for a in mol.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())):
        return []
    if medium not in ("", "dcm", "ch2cl2", "dichloromethane"):
        notes.append("Use a dry PCC medium; aqueous workup is outside this profile.")
        return []
    if any(sum(n.GetAtomicNum() == 8 for n in mol.GetAtomWithIdx(i).GetNeighbors()) != 1
           for i, _ in sites):
        return []
    return _redox(mol, sites, label, explanation, True, faces, notes)


def _redox(mol, sites, label, explanation, oxidize, faces, notes):
    ends = {i for pair in sites for i in pair}
    edited = Chem.RWMol(mol)
    for a, b in sites:
        for i in (a, b):
            atom = edited.GetAtomWithIdx(i)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        edited.GetBondBetweenAtoms(a, b).SetBondType(
            Chem.BondType.DOUBLE if oxidize else Chem.BondType.SINGLE)
    Chem.SanitizeMol(edited)
    centers = []
    if faces and not oxidize:
        # A symmetry-related ring partner may acquire a relative configuration
        # only after reduction. Never resolve unspecified starting centers.
        original = {s.centeredOn for s in Chem.FindPotentialStereo(mol)
                    if s.type == Chem.StereoType.Atom_Tetrahedral}
        centers = [s.centeredOn for s in Chem.FindPotentialStereo(edited)
                   if s.type == Chem.StereoType.Atom_Tetrahedral
                   and (s.centeredOn in ends or (s.centeredOn not in original
                        and edited.GetAtomWithIdx(s.centeredOn).IsInRing()))]
        if set(centers) - ends:
            notes.append("Ring paths become distinguishable on reduction. Compare relative "
                         "configurations; no bond at the opposite ring carbon is inverted.")
    results = {}
    for choice in product((Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                           Chem.ChiralType.CHI_TETRAHEDRAL_CCW), repeat=len(centers)):
        variant = Chem.Mol(edited)
        for i, tag in zip(centers, choice):
            variant.GetAtomWithIdx(i).SetChiralTag(tag)
        for bond in variant.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        tags = {i: int(variant.GetAtomWithIdx(i).GetChiralTag()) for i in centers}
        results.setdefault(Chem.MolToSmiles(variant), tags)
    notes.append(f"Net endpoint after {len(sites)} modeled events. The order of reaction is unresolved.")
    changes = {"bond_order_changes": [(a, b, 1, 2) if oxidize else (a, b, 2, 1) for a, b in sites]}
    return [_row(s, label, label, explanation, "No product ratio or facial preference assigned.",
                 dict(changes, center_tags=results[s]) if not oxidize else changes)
            for s in sorted(results)]
