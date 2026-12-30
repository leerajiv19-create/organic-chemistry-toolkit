"""Build displacement and elimination directly from explicit donor and acceptor graphs."""

import json

from rdkit import Chem

from ._exam_stereo import _template_e2
from ._exam_workups import _row

_PAIR = "alkoxide or thiolate"
_ATTACK = "anion backside displacement"
_LOSS = "anion beta elimination"
_ALCOHOLS = {"meoh": "CO", "methanol": "CO", "ch3oh": "CO",
             "etoh": "CCO", "ethanol": "CCO", "ch3ch2oh": "CCO", "c2h5oh": "CCO"}


def _register(add, partners):
    add(_PAIR, "anion competition",
        "Locate the charged O or S. Compare backside access with abstraction of an anti beta H.",
        "Use a saturated alkoxide or thiolate anion without counterion as Partner, or enter "
        "a labeled anion or its Na/K salt directly as reagent. "
        "One saturated acyclic alkyl chloride, bromide or iodide. No mixed functions.",
        "CC(Br)CC", _ATTACK, _LOSS)
    partners[_PAIR] = "CCCC[O-]"


def _donor(mol):
    sites = [a for a in mol.GetAtoms() if a.GetAtomicNum() in (8, 16) and a.GetFormalCharge() == -1
             and a.GetDegree() == 1 and not a.GetTotalNumHs()]
    if len(sites) == 1 and all(a.GetIdx() == sites[0].GetIdx() or
                               (a.GetAtomicNum() == 6 and not a.GetFormalCharge()) for a in mol.GetAtoms()):
        return sites[0]


def _simple(mol):
    return (len(Chem.GetMolFrags(mol)) == 1 and not mol.GetRingInfo().NumRings()
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in mol.GetBonds())
            and not any(a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in mol.GetAtoms()))


def _pair_paths(mol, partner, medium, temperature, notes):
    donor = _donor(partner)
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4][Cl,Br,I]"))
    if (donor is None or len(sites) != 1 or not _simple(mol) or not _simple(partner)
            or any(a.GetFormalCharge() or (a.GetAtomicNum() != 6 and a.GetIdx() != sites[0][1])
                   for a in mol.GetAtoms())):
        notes.append("Outside scope: supply one unfunctionalized alkyl halide and one free RO− or RS−.")
        return []
    alcohol = _ALCOHOLS.get(medium)
    if alcohol and Chem.MolToSmiles(partner, isomericSmiles=False) in {"C[O-]", "CC[O-]"}:
        if temperature is not None and not 15 <= temperature <= (64 if alcohol == "CO" else 70):
            notes.append("Alcohol exchange outside the supported temperature window.")
            return []
        return _exchange_paths(mol, partner, alcohol, sites[0], notes)
    if medium not in {"", "ether", "thf", "dmso", "dmf", "acetone", "acetonitrile", "mecn"}:
        notes.append("Solvent exchange or compatibility unresolved in this medium.")
        return []
    return _direct(mol, partner, sites[0], temperature, notes)


def _conjugate(partner):
    alcohol = Chem.Mol(partner)
    oxygen = _donor(alcohol)
    oxygen.SetFormalCharge(0)
    oxygen.SetNumExplicitHs(1)
    Chem.SanitizeMol(alcohol)
    return alcohol


def _exchange_paths(mol, partner, alcohol, site, notes):
    """Keep the two histories distinct even when the final mixtures coincide."""
    solvent = Chem.MolFromSmiles(alcohol)
    other = Chem.Mol(solvent)
    oxygen = other.GetAtomWithIdx(other.GetNumAtoms() - 1)
    oxygen.SetFormalCharge(-1)
    oxygen.SetNoImplicit(True)
    Chem.SanitizeMol(other)
    notes.append("Compare one supplied alkoxide with proton exchange involving one solvent molecule. "
                 "Ionization is outside this comparison. No equilibrium ratio or preference inferred. Input slots: "
                 "0 substrate, 1 supplied alkoxide, 2 alcohol solvent.")

    def origins(graph, slot):
        Chem.MolToSmiles(graph)
        return tuple((slot, i) for i in json.loads(graph.GetProp("_smilesAtomOutputOrder")))

    rows = []
    for swap, active, spectator in ((False, partner, solvent), (True, other, _conjugate(partner))):
        slot = 2 if swap else 1
        source = (slot, _donor(active).GetIdx())
        for row in _direct(mol, active, site, None, []):
            changes = row["changes"]
            changes.update(net_inputs=alcohol, alcohol_exchange=swap, active_oxygen=source,
                           conditional_site=True, coproducts=(*changes["coproducts"], Chem.MolToSmiles(spectator)))
            extra_origins = [((0, site[1]),)]
            if row["mechanism"] == "SN2":
                changes["formed_bonds"] = [(site[0], f"{'solvent' if swap else 'partner'}[{source[1]}]")]
                if swap:
                    row["_origins"] = [[(2 if s == 1 else s, i) for s, i in row["_origins"][0]]]
            else:
                extra_origins.append(origins(_conjugate(active), slot))
            extra_origins.append(origins(spectator, 3-slot))
            changes["coproduct_origins"] = tuple(extra_origins)
            changes["product_origins"] = tuple(row["_origins"][0])
            row["priority"] = row["within"] = 0
            row["selectivity"] = ("After proton exchange, the solvent-derived alkoxide acts. " if swap else
                                  "The supplied alkoxide acts directly. ") + row["selectivity"]
            rows.append(row)
    if not rows:
        notes.append("No accessible backside approach or beta hydrogen in this model.")
    return rows


def _direct(mol, partner, site, temperature, notes):
    donor = _donor(partner)
    a, x = site
    halide = mol.GetAtomWithIdx(x)
    coproduct = f"[{halide.GetIsotope() or ''}{halide.GetSymbol()}-]"
    alpha = mol.GetAtomWithIdx(a)
    neighbors = [n for n in alpha.GetNeighbors() if n.GetIdx() != x]
    beta = [n for n in neighbors if n.GetTotalNumHs()]
    crowded = any(n.GetDegree() == 4 for n in neighbors)
    sulfur = donor.GetAtomicNum() == 16
    bulk = donor.GetNeighbors()[0].GetDegree() == 4
    hot = temperature is not None and temperature >= 60
    notes.append(f"{donor.GetSymbol()}[{donor.GetIdx()}] is the donor. C[{a}] has {len(neighbors)} "
                 f"carbon neighbors; beta H sites: {[n.GetIdx() for n in beta]}.")
    rows = []
    if len(neighbors) < 3 and not crowded and not (bulk and len(neighbors) >= 2):
        graph = Chem.RWMol(Chem.CombineMols(mol, partner))
        d = mol.GetNumAtoms() + donor.GetIdx()
        graph.GetAtomWithIdx(d).SetFormalCharge(0)
        graph.AddBond(a, d, Chem.BondType.SINGLE)
        # The incoming atom is last, not necessarily in the old ligand's slot.
        old = [n.GetIdx() for n in alpha.GetNeighbors()]
        if (len(old) - 1 - old.index(x)) % 2 == 0:
            graph.GetAtomWithIdx(a).InvertChirality()
        graph.RemoveAtom(x)
        Chem.SanitizeMol(graph)
        smiles = Chem.MolToSmiles(graph)
        order = json.loads(graph.GetProp("_smilesAtomOutputOrder"))
        origins = [(0, i) for i in range(mol.GetNumAtoms()) if i != x]
        origins += [(1, i) for i in range(partner.GetNumAtoms())]
        reason = ("Thiolate is a good nucleophile and a weaker base than alkoxide." if sulfur else
                  "Backside attack is accessible at a methyl or primary carbon." if len(neighbors) <= 1 else
                  "Backside attack at secondary carbon competes with proton abstraction.")
        row = _row(smiles, "SN2", _ATTACK, reason, "Backside displacement inverts the attacked geometry.",
                   {"broken_bonds": [(a, x)], "formed_bonds": [(a, f"partner[{donor.GetIdx()}]")],
                    "net_inputs": "", "coproducts": (coproduct,)})
        row.update(sites={1: (0, a)}, _origins=[[origins[i] for i in order]],
                   priority=int(len(neighbors) <= 1 and not bulk and not hot))
        rows.append(row)
    else:
        notes.append("Crowding blocks ordinary backside displacement in this model.")
    if sulfur:
        notes.append("Only substitution is modeled for thiolates; no elimination preference inferred.")
        return rows
    conjugate = Chem.MolToSmiles(_conjugate(partner))
    seen = set()
    for atom in beta:
        b = atom.GetIdx()
        graph = Chem.RWMol(mol)
        for i in (a, b):
            node = graph.GetAtomWithIdx(i)
            node.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            node.SetNumExplicitHs(0)
            node.SetNoImplicit(False)
        for node in graph.GetAtoms():
            node.SetIntProp("react_atom_idx", node.GetIdx())
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
        graph.RemoveAtom(x)
        Chem.SanitizeMol(graph)
        _template_e2(mol, graph, {1: b, 2: a})
        reason = ("Crowded alkoxide favors the more accessible beta H." if bulk else
                  "Compare substitution of the new alkene within E2.")
        if hot:
            reason += " Heating favors elimination in this teaching model."
        smiles = Chem.MolToSmiles(graph)
        if smiles in seen:
            continue
        seen.add(smiles)
        order = json.loads(graph.GetProp("_smilesAtomOutputOrder"))
        row = _row(smiles, "E2", _LOSS, reason,
                   "Anti alignment required; unspecified geometry is unresolved.",
                   {"broken_bonds": [(a, x), (b, "H")], "bond_order_changes": [(a, b, 1, 2)],
                    "net_inputs": "", "coproducts": (coproduct, conjugate)})
        row.update(sites={1: (0, b), 2: (0, a)}, priority=int(bulk or hot),
                   _origins=[[(0, graph.GetAtomWithIdx(i).GetIntProp("react_atom_idx")) for i in order]],
                   within=(-1 if bulk else 1) * atom.GetDegree())
        rows.append(row)
    return rows
