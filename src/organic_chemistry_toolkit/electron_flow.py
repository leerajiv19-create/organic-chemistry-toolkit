"""Replay electron-pair and radical moves using stable RDKit atom indices."""

from collections import Counter

import pandas as pd
from rdkit import Chem

from .core import molecule
from .mechanisms import draw_mechanism
from .planning import _bond_geometries, _diaryl_elimination, _hydride_face
from .prediction import predict_reaction

_donors = {
    "NaBH4": "[B-]([H])([H])([H])[H].O",
    "LiAlH4": "[Al-]([H])([H])([H])[H].O",
    "NaOH": "[OH-]",
    "NaOMe": "[O-]C",
    "NaOEt": "[O-]CC",
    "KOtBu": "[O-]C(C)(C)C",
    "NaN3": "[N-]=[N+]=[N-]",
    "NaCN": "[C-]#N",
    "NaSH": "[SH-]",
    "NaSMe": "[S-]C",
    "NaSPh": "[S-]c1ccccc1",
    "NaOAc": "[O-]C(=O)C",
    "H2O": "O.O",
    "HBr": "[H]Br",
    "HBr/ROOR": "[Br].[H]Br",
    "HCl": "[H]Cl",
    "HCl (thermodynamic)": "[H]Cl",
    "HBr (thermodynamic)": "[H]Br",
    "MeOH": "OC.OC",
    "EtOH": "OCC.OCC",
    "Br2": "BrBr",
    "Cl2": "ClCl",
    "H2O/H+": "[OH3+].O.O",
}


def _point(site):
    return f"bond {site[0]}–{site[1]}" if isinstance(site, tuple) else f"atom {site}"


def _inventory(m):
    full = Chem.AddHs(m)
    charge = Chem.GetFormalCharge(full)
    atoms = Counter((a.GetAtomicNum(), a.GetIsotope()) for a in full.GetAtoms())
    return atoms, charge, sum(z * n for (z, _), n in atoms.items()) - charge


def _transfer(m, moves):
    # An atom owns two electrons in a lone pair, one in a bond. Take all
    # sources before adding destinations so concerted moves stay simultaneous.
    out = Chem.RWMol(m)
    orders = [None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE]
    for side, delta in [(0, -1), (1, 1)]:
        for move in moves:
            point = move[side]
            if isinstance(point, tuple):
                bond = out.GetBondBetweenAtoms(*point)
                order = int(bond.GetBondTypeAsDouble()) if bond else 0
                if not 0 <= order + delta <= 3:
                    raise ValueError("Invalid bond-order change.")
                if not order:
                    out.AddBond(*point, orders[1])
                elif order + delta == 0:
                    out.RemoveBond(*point)
                else:
                    bond.SetBondType(orders[order + delta])
            else:
                point = (point, point)
            for i in point:
                atom = out.GetAtomWithIdx(i)
                atom.SetFormalCharge(atom.GetFormalCharge() - delta)
    Chem.SanitizeMol(out)
    if _inventory(m) != _inventory(out) or any(a.GetNumRadicalElectrons() for a in out.GetAtoms()):
        raise ValueError("Unbalanced or open-shell intermediate.")
    return out.GetMol()


def _propagate(m, moves):
    """Replay three fishhooks: one radical and one bonding pair redistribute."""
    out = Chem.RWMol(m)
    changes = Counter()
    for source, target, _ in moves:
        changes[source] -= 1
        changes[target] += 1
    # In propagation an atom point is one unpaired electron. A bond must
    # gain or lose a whole pair, supplied by two independent fishhooks.
    if sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) != 1:
        raise ValueError("Propagation requires exactly one radical.")
    for point, delta in changes.items():
        if isinstance(point, tuple):
            bond = out.GetBondBetweenAtoms(*point)
            if delta == 2 and bond is None:
                out.AddBond(*point, Chem.BondType.SINGLE)
            elif delta == -2 and bond and bond.GetBondType() == Chem.BondType.DOUBLE:
                bond.SetBondType(Chem.BondType.SINGLE)
                bond.SetStereo(Chem.BondStereo.STEREONONE)
            elif delta == -2 and bond and bond.GetBondType() == Chem.BondType.SINGLE:
                out.RemoveBond(*point)
            else:
                raise ValueError("Unpaired bond transfer.")
        else:
            atom = out.GetAtomWithIdx(point)
            count = atom.GetNumRadicalElectrons() + delta
            if count not in (0, 1):
                raise ValueError("Invalid radical transfer.")
            atom.SetNumRadicalElectrons(count)
    Chem.SanitizeMol(out)
    radicals = [(a.GetIdx(), a.GetNumRadicalElectrons()) for a in out.GetAtoms()
                if a.GetNumRadicalElectrons()]
    expected = [(i, 1) for i, delta in changes.items() if isinstance(i, int) and delta == 1]
    if len(expected) != 1 or radicals != expected or _inventory(m) != _inventory(out):
        raise ValueError("Propagation did not conserve the radical chain.")
    return out.GetMol()


def _path(m, key, row, face=0):
    kind = row.mechanism
    sites = {k: v[1] for k, v in row.sites.items()}
    d = m.GetNumAtoms()
    params = Chem.SmilesParserParams()
    params.removeHs = False
    donor = Chem.MolFromSmiles(_donors[key], params)
    capture = kind in ("halohydrin", "haloether")
    if capture:
        solvent = Chem.MolFromSmiles("O" if kind == "halohydrin" else "OC")
        oxygen = d + 2
        base = oxygen + solvent.GetNumAtoms()
        donor = Chem.CombineMols(donor, Chem.CombineMols(solvent, solvent))
    if kind == "epoxide opening":
        water = d + donor.GetNumAtoms()
        donor = Chem.CombineMols(donor, Chem.MolFromSmiles("O"))
    state = Chem.CombineMols(m, donor)
    # Freeze implicit hydrogens, exposing only transferred ones in drawings.
    expose = []
    if capture:
        expose.append(oxygen)
    if kind == "epoxide opening":
        expose.append(water)
    if key in {"NaBH4", "LiAlH4"}:
        expose.append(d + 5)
    if kind in ("E1", "E2"):
        expose.append(sites[1])
    if key == "H2O/H+":
        expose.extend([d, d + 1])
    if kind == "SN1" and key == "H2O":
        expose.append(d)
    if key in {"MeOH", "EtOH"} or row.template.endswith("hydride shift capture"):
        expose.append(d)
    if row.template.endswith("hydride shift capture"):
        expose.append(sites[2])
    if row.template.endswith("addition with hydride shift"):
        expose.append(sites[3])
    if row.template.endswith("epoxyalkene cyclization"):
        expose.append(sites[10])
    if row.template.endswith("bromoetherification"):
        expose.append(sites[1])
    state = Chem.AddHs(state, onlyOnAtoms=expose) if expose else state
    for atom in state.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    state.UpdatePropertyCache()

    def hydrogen(i):
        return next(n.GetIdx() for n in state.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1)

    steps = []

    def step(title, *moves):
        nonlocal state
        result = _propagate(state, moves) if key == "HBr/ROOR" else _transfer(state, moves)
        steps.append((title, state, moves, result))
        state = result

    def backside(carbon, leaving, title):
        neighbors = [n.GetIdx() for n in state.GetAtomWithIdx(carbon).GetNeighbors()]
        step(title, (d, (d, carbon), 0.36), ((carbon, leaving), leaving, -0.45))
        # The incoming ligand is appended last. Correct for that permutation
        # before inverting spatial geometry, independently of CIP priority.
        if (len(neighbors) - 1 - neighbors.index(leaving)) % 2 == 0:
            state.GetAtomWithIdx(carbon).InvertChirality()

    if key == "HBr/ROOR":
        a, b = sites[1], sites[2]
        h, bromide = d + 1, d + 2
        step("Br radical adds; a carbon radical remains",
             (d, (d, a), 0.32), ((a, b), (d, a), -0.35), ((a, b), b, 0.55))
        step("Carbon radical abstracts H from HBr; Br radical regenerated",
             (b, (b, h), 0.32), ((h, bromide), (b, h), -0.35), ((h, bromide), bromide, 0.55))
    elif kind == "epoxide opening":
        oxygen, carbon, retained = (sites[i] for i in (1, 2, 3))
        backside(carbon, oxygen, f"Backside attack at C[{carbon}] opens the ring; C[{retained}] retains oxygen")
        h = hydrogen(water)
        step("Protonate the alkoxide at workup",
             (oxygen, (oxygen, h), 0.35), ((water, h), water, -0.35))
    elif row.template == "enone conjugate hydride reduction":
        carbon, oxygen, alpha, beta = (sites[i] for i in (2, 3, 4, 5))
        hydride, water = hydrogen(d), d + 5
        step("Hydride adds at the beta carbon to form an enolate",
             ((d, hydride), (hydride, beta), 0.35),
             ((beta, alpha), (alpha, carbon), -0.35), ((carbon, oxygen), oxygen, 0.35))
        proton = hydrogen(water)
        step("Protonate the enolate at carbon during workup",
             (oxygen, (oxygen, carbon), 0.35), ((carbon, alpha), (alpha, proton), -0.35),
             ((water, proton), water, 0.35))
    elif key in {"NaBH4", "LiAlH4"}:
        if row.template == key + " aldehyde reduction":
            carbon, oxygen = sites[1], sites[2]
        elif row.template == key + " ketone reduction":
            carbon, oxygen = sites[2], sites[3]
        else:
            raise ValueError("Hydride arrow replay covers aldehydes and ketones only.")
        h = hydrogen(d)
        # Mixed candidate tables can represent an unlabelled face as NaN.
        face = None if pd.isna(row.hydride_face) else row.hydride_face
        step(f"Transfer hydride to the {face} face of C[{carbon}]" if face else
             "Transfer hydride to the carbonyl carbon",
              ((d, h), (h, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
        if face:
            centre = state.GetAtomWithIdx(carbon)
            centre.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
            if _hydride_face(state, carbon) != face:
                centre.InvertChirality()
            if _hydride_face(state, carbon) != face:
                raise ValueError("Cannot distinguish the requested ketone face.")
        water = d + 5
        h = hydrogen(water)
        step("Protonate the alkoxide at workup",
             (oxygen, (oxygen, h), 0.35), ((water, h), water, -0.35))
    elif kind in {"imine hydrolysis", "enamine hydrolysis"}:
        h = hydrogen(d)
        if kind == "imine hydrolysis":
            carbon, nitrogen = sites[1], sites[2]
            step("Protonate imine nitrogen", (nitrogen, (nitrogen, h), 0.35), ((d, h), d, -0.35))
        else:
            beta, carbon, nitrogen = sites[1], sites[2], sites[3]
            step(
                "Protonate the enamine to form an iminium ion",
                ((beta, carbon), (beta, h), 0.35),
                ((d, h), d, -0.35),
                (nitrogen, (nitrogen, carbon), 0.35),
            )
        oxygen = d + 1
        step(
            "Water attacks the iminium carbon",
            (oxygen, (oxygen, carbon), 0.35),
            ((carbon, nitrogen), nitrogen, -0.35),
        )
        h = hydrogen(oxygen)
        step("Deprotonate the oxygen", (d, (d, h), 0.35), ((oxygen, h), oxygen, -0.35))
        step(
            "Protonate nitrogen to make a leaving group",
            (nitrogen, (nitrogen, h), 0.35),
            ((d, h), d, -0.35),
        )
        step(
            "Release the amine as the carbonyl reforms",
            (oxygen, (oxygen, carbon), 0.35),
            ((carbon, nitrogen), nitrogen, -0.35),
        )
        h = hydrogen(oxygen)
        step("Regenerate hydronium", (d, (d, h), 0.35), ((oxygen, h), oxygen, -0.35))
    elif row.template in {"tertiary alcohol bromination", "secondary alcohol bromination"}:
        a = sites[1]
        oxygen = next(n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() == 8)
        step("Protonate the alcohol", (oxygen, (oxygen, d), 0.35), ((d, d + 1), d + 1, -0.35))
        step("Water leaves; form a planar carbocation", ((a, oxygen), oxygen, -0.35))
        state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        step("Bromide captures the carbocation", (d + 1, (d + 1, a), 0.35))
    elif capture or kind == "halogenation":
        from .planning import _stereospecific_alkene_addition

        inner, outer = sites[1], sites[2]
        step("Form a bridged halonium ion", ((inner, outer), (outer, d), 0.35),
             ((d, d + 1), d + 1, -0.4), (d, (d, inner), 0.35))
        # The two bridge bonds approach the same face. Try each face and
        # require the final stereoisomer to match the independent prediction.
        bridge = Chem.Mol(state)
        for i in range(d):
            bridge.GetAtomWithIdx(i).SetIntProp("react_atom_idx", i)
        for n, i in enumerate((inner, outer), 1):
            bridge.GetAtomWithIdx(i).SetIntProp("old_mapno", n)
        variants = _stereospecific_alkene_addition(
            m, bridge, atomic_num=state.GetAtomWithIdx(d).GetAtomicNum(), anti=False
        )
        for i in (inner, outer):
            state.GetAtomWithIdx(i).SetChiralTag(variants[face].GetAtomWithIdx(i).GetChiralTag())
        nucleophile = oxygen if capture else d + 1
        attack = "Solvent" if capture else "Halide"
        step(f"{attack} attacks opposite the bridge", (nucleophile, (nucleophile, inner), 0.35),
             ((inner, d), d, -0.4))
        # The leaving bridge and incoming atom are both last in neighbor order.
        state.GetAtomWithIdx(inner).InvertChirality()
        if capture:
            h = hydrogen(oxygen)
            step("A second solvent molecule removes the oxonium proton",
                 (base, (base, h), 0.35), ((oxygen, h), oxygen, -0.4))
    elif row.template.endswith("bromoetherification"):
        oxygen, inner, outer = sites[1], sites[2], sites[7]
        step("Form a bridged bromonium ion", ((inner, outer), (outer, d), 0.35),
             ((d, d + 1), d + 1, -0.4), (d, (d, inner), 0.35))
        step("Tethered oxygen opens the bromonium ring", (oxygen, (oxygen, inner), 0.35),
             ((inner, d), d, -0.4))
        h = hydrogen(oxygen)
        step("Remove the oxonium proton", (d + 1, (d + 1, h), 0.35), ((oxygen, h), oxygen, -0.4))
    elif row.template.endswith("epoxyalkene cyclization"):
        o, c, a, b = sites[1], sites[2], sites[10], sites[11]
        h = hydrogen(d)
        step("Protonate the epoxide", (o, (o, h), 0.35), ((d, h), d, -0.4))
        step("Alkene attacks as the epoxide opens", ((a, b), (a, c), 0.35), ((c, o), o, -0.4))
        h = hydrogen(a)
        step("Eliminate to restore the alkene", (d, (d, h), 0.35), ((a, h), (a, b), -0.4))
    elif row.template.startswith("conjugated diene 1,4"):
        a, b, c, e = (sites[i] for i in range(1, 5))
        step("Protonate to form an allylic cation", ((a, b), (a, d), 0.35), ((d, d + 1), d + 1, -0.4))
        step("Remote halide capture with pi bond shift", ((c, e), (b, c), 0.35),
             (d + 1, (d + 1, e), -0.35))
    elif row.template.endswith("hydride shift capture") or (key in {"MeOH", "EtOH"} and kind == "SN1"):
        a = sites[1]
        x = next(n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() in (17, 35, 53))
        step("Ionize the halide", ((a, x), x, -0.4))
        state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if row.template.endswith("hydride shift capture"):
            donor = sites[2]
            h = hydrogen(donor)
            step("1,2 hydride shift to form a tertiary carbocation", ((donor, h), (a, h), 0.35))
            a = donor
            state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if row.template.endswith("allylic transposition"):
            step("Alternative allylic resonance contributor", ((sites[2], sites[3]), (a, sites[2]), 0.35))
            a = sites[3]
        step("Solvent captures the carbocation", (d, (d, a), 0.35))
        base = d + {"H2O": 1, "MeOH": 2, "EtOH": 3}[key]
        h = hydrogen(d)
        step("Solvent deprotonates the oxonium ion", (base, (base, h), 0.35), ((d, h), d, -0.4))
    elif row.template == "bridged epoxide bromide rearrangement":
        a, oxygen, bridge, head = (sites[i] for i in (1, 2, 6, 7))
        step("Protonate the epoxide", (oxygen, (oxygen, d), 0.35), ((d, d + 1), d + 1, -0.35))
        step("Open the epoxide to a tertiary carbocation", ((a, oxygen), oxygen, -0.35))
        step("Expand the strained ring as bromide captures the bridgehead",
             ((head, bridge), (bridge, a), 0.35), (d + 1, (d + 1, head), -0.35))
    elif kind == "polar addition":
        a, b = sites[1], sites[2]
        if row.template == "alkene hydration with methyl shift":
            a, b = b, a
        acid = key.removesuffix(" (thermodynamic)")
        h, x = (d, d + 1) if acid in {"HBr", "HCl"} else (hydrogen(d), d)
        step(
            "Protonate the alkene; form a planar carbocation", ((a, b), (b, h), 0.35), ((h, x), x, -0.4)
        )
        if acid in {"HBr", "HCl"}:
            if row.template.endswith(("addition with hydride shift", "addition with methyl shift")):
                donor = sites[3]
                hydride = row.template.endswith("hydride shift")
                migrating = hydrogen(donor) if hydride else sites[4]
                step("1,2 " + ("hydride" if hydride else "methyl") + " shift before halide capture",
                     ((donor, migrating), (a, migrating), 0.35))
                a = donor
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            step("Bromide captures the carbocation" if acid == "HBr" else "Chloride captures the carbocation",
                 (x, (x, a), 0.35))
        else:
            if row.template == "alkene hydration with methyl shift":
                step("1,2 methyl shift to a tertiary carbocation", ((sites[3], sites[4]), (a, sites[4]), 0.35))
                a = sites[3]
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            step("Water attacks the carbocation", (d + 1, (d + 1, a), 0.35))
            h = hydrogen(d + 1)
            step(
                "Remove a proton; regenerate hydronium",
                (d + 2, (d + 2, h), 0.35),
                ((d + 1, h), d + 1, -0.35),
            )
    elif kind in {"SN2", "SN1", "E1", "E2"}:
        a = sites[2] if kind in ("E1", "E2") else sites[1]
        neighbors = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()]
        elements = (8,) if row.template.startswith("sulfonate") else (17, 35, 53)
        x = next(i for i in neighbors if m.GetAtomWithIdx(i).GetAtomicNum() in elements)
        departure = ((a, x), x, -0.45)
        if kind == "SN2":
            backside(a, x, "Backside attack and simultaneous departure")
        else:
            if kind in ("SN1", "E1"):
                step("Ionization to a planar carbocation", departure)
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if kind == "SN1":
                step("Water capture gives an oxonium ion", (d, (d, a), 0.35))
                h = hydrogen(d)
                step("A second water removes a proton", (d + 1, (d + 1, h), 0.35), ((d, h), d, -0.4))
            else:
                b = sites[1]
                h = hydrogen(b)
                moves = [(d, (d, h), 0.35), ((b, h), (a, b), -0.4)]
                if kind == "E2":
                    moves.append(departure)
                step(
                    "Concerted anti elimination" if kind == "E2" else "Deprotonation forms the alkene",
                    *moves,
                )
                for i in (a, b):
                    state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                if _diaryl_elimination(m, b, a):
                    bond = state.GetBondBetweenAtoms(a, b)
                    ends = (bond.GetBeginAtom(), bond.GetEndAtom())
                    refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIsAromatic())
                            for atom in ends]
                    for label, variant in zip(("E", "Z"), _bond_geometries(state, bond, refs)):
                        if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(variant)).split("."):
                            state = variant
                            title, before, moves, _ = steps[-1]
                            steps[-1] = (f"{title} · pathway to {label} alkene", before, moves, state)
                            break
    else:
        raise ValueError("No verified arrow sequence for this transformation.")
    products = Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")
    if not Counter(row.products) <= Counter(products):
        if (capture or kind == "halogenation") and not face and len(variants) == 2:
            return _path(m, key, row, face=1)
        raise ValueError("Arrow product differs from the predicted structure.")
    return steps


def generate_mechanism(substrate, reagent, solvent="", temperature=None, *, show=True, enumerate_faces=False):
    """Replay arrows for substitution, elimination, polar addition, selected shifts, cyclizations and hydrolyses.

    NaCN and NaN3 open epoxides. NaBH4 and LiAlH4 cover aldehydes and ketones.
    HBr/ROOR shows one radical propagation cycle with single-electron arrows.
    Set enumerate_faces=True to compare both ketone faces even without a supplied
    stereocentre. Br2 and Cl2 support solvent capture in water or methanol.
    Br2 also supports tethered bromoethers. Read paths separately;
    atom numbers start at zero.
    """
    m = molecule(substrate)
    report = predict_reaction(m, reagent, solvent, temperature, enumerate_faces=enumerate_faces)
    key = report["reagent"]
    if key not in _donors:
        raise ValueError("Supported reagents: " + ", ".join(_donors))
    if key in ("Br2", "Cl2") and not any(
        t.endswith(("bromoetherification", "halohydrin", "haloether")) for t in report["candidates"].mechanism
    ):
        raise ValueError("Choose water or methanol for solvent capture, or a supported tethered bromoether.")
    notes = list(report["notes"])
    if key in ("Br2", "Cl2"):
        notes.append("The bridge shields one face. Backside attack breaks the carbon–halogen bond "
                     "at the attacked site. Inversion is spatial; a CIP letter need not change.")
    radical = key == "HBr/ROOR"
    if radical:
        notes.append("Fishhooks move one electron each. Starts after initiation and shows one propagation cycle; termination omitted.")
    if "secondary alcohol bromination" in report["candidates"].template.values:
        notes.append("One possible ionization path is shown. Concerted substitution and elimination can compete.")
    if "epoxide opening" in report["candidates"].mechanism.values:
        notes.append("Water represents later workup. Inversion describes spatial geometry, not a required R/S change.")
    if key in {"NaBH4", "LiAlH4"}:
        notes.append("Formal single hydride transfer. Water represents later workup only; metal coordination and subsequent inorganic reactions omitted.")
    if not radical:
        notes.append(
            "Schematic 2D arrows; explicit transferring H is representative. Counterions omitted. Only selected shifts are modeled. Paths are formal possibilities, not evidence that unstable cations form."
        )
    rows = []
    candidates = report["candidates"]
    for path, r in enumerate(candidates.itertuples(), 1):
        if r.mechanism == "halogenation" and "haloether" not in candidates.mechanism.values:
            notes.append(f"Path {path} withheld: only tethered opening is replayed in this medium.")
            continue
        try:
            steps = _path(m, key, r)
        except (ValueError, KeyError, StopIteration) as exc:
            notes.append(f"Path {path} withheld: {exc or 'incomplete atom mapping'}")
            continue
        for i, (title, before, moves, after) in enumerate(steps, 1):
            # For new bonds draw toward the acceptor atom; retain the exact
            # destination bond in the machine-readable electron ledger.
            arrows = [
                (s, t[1] if not radical and isinstance(t, tuple) and not before.GetBondBetweenAtoms(*t) else t, c)
                for s, t, c in moves
            ]
            if show:
                draw_mechanism(before, arrows, True, f"{path}.{i} {r.mechanism} · {title}",
                               single_electron=radical)
            _, charge, electrons = _inventory(after)
            indexed = Chem.Mol(before)
            for atom in indexed.GetAtoms():
                atom.SetAtomMapNum(atom.GetIdx() + 1)
            rows.append(
                dict(
                    path=path,
                    step=i,
                    mechanism=r.mechanism,
                    rank=r.rank,
                    action=title,
                    before=Chem.MolToSmiles(before),
                    after=Chem.MolToSmiles(after),
                    mapped_before=Chem.MolToSmiles(indexed),
                    transfers=[(s, t) for s, t, _ in moves],
                    arrow_guide="; ".join(
                        f"{j}: {_point(s)} → {_point(t)}" for j, (s, t, _) in enumerate(moves, 1)
                    ),
                    electrons_per_arrow=1 if radical else 2,
                    charge=charge,
                    electrons=electrons,
                    verified=True,
                )
            )
        if show:
            draw_mechanism(steps[-1][-1], numbering=True, title=f"Path {path} · {r.rank} products")
    count = len({r["path"] for r in rows})
    return dict(
        status="no mechanism"
        if not rows
        else "partial"
        if count < len(candidates)
        else report["status"],
        reasoning=report["reasoning"],
        notes=notes,
        candidates=candidates,
        steps=pd.DataFrame(rows),
    )
