"""Polar exam pathways with explicit proton donors, acceptors and leaving groups."""

from rdkit import Chem

from ._carbonyl_flow import _Replay


_polar_keys = {"CH3I/K2CO3", "alkylamine/SNAr", "H2SO4/benzene", "H3O+ then TsOH"}


def _anhydride_path(m, row):
    """One formal mixed-anhydride activation, using a molecular P4O10 cage."""
    sites = {i: pos for i, (_, pos) in row.sites.items()}
    ring_o, first, acyl, carbonyl = (sites[i] for i in (1, 2, 4, 5))
    acids = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OH]"))
    size = len(Chem.GetShortestPath(m, ring_o, acyl))
    if (size not in (5, 6) or row.template != f"{size}-membered anhydride closure"
            or len(acids) != 2 or (first, sites[3], ring_o) not in acids
            or m.GetRingInfo().NumRings() or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 4
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        raise ValueError("Requires an acyclic saturated diacid closing a five- or six-membered ring.")
    leaving, = (o for c, ox, o in acids if (c, ox) == (acyl, carbonyl))
    oxide = Chem.MolFromSmiles("O=P12OP3(=O)OP(=O)(O1)OP(=O)(O2)O3")
    phosphorus = m.GetNumAtoms()+1
    bridge = phosphorus+1
    path = _Replay(Chem.CombineMols(m, oxide), [ring_o, leaving])
    path.step("Formal activation: carboxyl OH attacks phosphorus as a P–O–P bridge opens",
              (leaving, (leaving, phosphorus), .35), ((phosphorus, bridge), bridge, -.35))
    path.proton("The newly exposed phosphate oxygen removes H, giving a mixed anhydride", leaving, bridge)
    path.step(f"The second acid oxygen attacks C[{acyl}], closing a {size}-membered ring "
              "as the carbonyl pi pair moves to oxygen",
              (ring_o, (ring_o, acyl), .35), ((acyl, carbonyl), carbonyl, -.35))
    path.step("Collapse restores C=O and expels a phosphate group rather than hydroxide",
              (carbonyl, (carbonyl, acyl), .35), ((acyl, leaving), leaving, -.35))
    path.proton("Phosphate removes the ring oxygen proton, completing dehydration", ring_o, leaving)
    hydrated = Chem.CanonSmiles("O=P1(O)OP2(=O)OP(=O)(O)OP(=O)(O1)O2")
    if not path.matches(row.products[0], [hydrated]):
        raise ValueError("Anhydride stereochemistry or phosphorus coproduct did not match.")
    return path.steps


def _aryl_quench(m, row):
    """Check net Mg insertion, then replay only the proton transfer."""
    from .electron_flow import _inventory

    stages = row.changes.get("steps", ())
    if [s["template"] for s in stages] != ["Grignard formation", "aryl Grignard protonation"]:
        raise ValueError("Expected Mg insertion followed by a water quench.")
    carbon, halide = (row.sites[i][1] for i in (1, 2))
    if (carbon, halide) not in m.GetSubstructMatches(Chem.MolFromSmarts("c-[Br,I]")):
        raise ValueError("The mapped site must be an aryl bromide or iodide.")
    intermediate = Chem.RWMol(m)
    mg = intermediate.AddAtom(Chem.Atom(12))
    intermediate.RemoveBond(carbon, halide)
    intermediate.AddBond(carbon, mg, Chem.BondType.SINGLE)
    intermediate.AddBond(mg, halide, Chem.BondType.SINGLE)
    Chem.SanitizeMol(intermediate)
    if (_inventory(intermediate) != _inventory(Chem.CombineMols(m, Chem.MolFromSmiles("[Mg]")))
            or Chem.CanonSmiles(stages[0]["product"]) != Chem.MolToSmiles(intermediate)):
        raise ValueError("Net insertion does not match the predicted Grignard intermediate.")
    water = mg+1
    path = _Replay(Chem.CombineMols(intermediate, Chem.MolFromSmiles("O")), [water])
    h = path.hydrogen(water)
    path.step("Workup only: the polarized C–Mg bond takes H from water; the O–H pair returns to oxygen",
              ((mg, carbon), (carbon, h), .35), ((water, h), water, -.35))
    x = m.GetAtomWithIdx(halide).GetSymbol()
    if not path.matches(row.products[0], [Chem.CanonSmiles(f"[Mg+][{x}]"), "[OH-]"]):
        raise ValueError("The water quench does not give the selected arene and salt.")
    return path.steps


def _polar_path(m, key, row, partner):
    d = m.GetNumAtoms()
    sites = {i: pos + slot*d for i, (slot, pos) in row.sites.items()}
    if key == "CH3I/K2CO3":
        oxygen = sites[4]
        extras = Chem.MolFromSmiles("CI.[O-]C(=O)[O-]")
        expose = [oxygen]
    elif key == "alkylamine/SNAr":
        carbon, nitrogen = sites[1], sites[2]
        if partner is None or m.GetRingInfo().NumRings() != 1:
            raise ValueError("Use a single nitrobenzene ring and a primary alkylamine.")
        extras = Chem.CombineMols(partner, partner)
        base = nitrogen + partner.GetNumAtoms()
        expose = [nitrogen]
    elif key == "H2SO4/benzene":
        if partner is None or Chem.MolToSmiles(partner) != "c1ccccc1":
            raise ValueError("Supply unsubstituted benzene as the partner.")
        end, center, ipso = sites[1], sites[2], sites[5]
        acid = d + partner.GetNumAtoms()
        extras = Chem.CombineMols(partner, Chem.MolFromSmiles("OS(=O)(=O)O"))
        expose = [acid, ipso]
    else:
        # The sequence's public site numbers describe the first transformation.
        query = Chem.MolFromSmarts("[CH3]O[CH](O[CH3])CCc1ccccc1[NH2]")
        matches = m.GetSubstructMatches(query)
        if len(matches) != 1 or matches[0][2] != sites[1]:
            raise ValueError("Requires the ortho aminoaryl dimethyl acetal.")
        _, first, center, second, *_, nitrogen = matches[0]
        acid, water = d, d+1
        extras = Chem.MolFromSmiles("[OH3+].O")
        expose = [acid, water, nitrogen]

    path = _Replay(Chem.CombineMols(m, extras), expose)
    step, proton = path.step, path.proton

    def pi_neighbor(i):
        return next(b.GetOtherAtomIdx(i) for b in path.state.GetAtomWithIdx(i).GetBonds()
                    if b.GetBondType() == Chem.BondType.DOUBLE)

    if key == "CH3I/K2CO3":
        proton("Carbonate removes the acidic O–H proton, forming a resonance-stabilized carboxylate",
               oxygen, d+2)
        step("Carboxylate oxygen attacks methyl carbon from behind as iodide leaves (SN2); "
             "there is no beta carbon for E2",
             (oxygen, (oxygen, d), .35), ((d, d+1), d+1, -.35))
    elif key == "alkylamine/SNAr":
        Chem.Kekulize(path.state, clearAromaticFlags=True)
        adjacent = pi_neighbor(carbon)
        halogen, = (a for a in m.GetAtomWithIdx(carbon).GetNeighbors() if a.GetAtomicNum() in (9, 17, 35))
        leaving = halogen.GetIdx()
        step(f"The amine lone pair attacks the carbon bearing {halogen.GetSymbol()}. The ortho or para nitro group "
             "stabilizes the anionic ring by resonance; one sigma-adduct contributor is shown",
             (nitrogen, (nitrogen, carbon), .35), ((carbon, adjacent), adjacent, -.35))
        proton("A second equivalent of amine removes a proton from the positively charged nitrogen",
               nitrogen, base)
        step("The ring electron pair restores aromaticity as halide leaves",
             (adjacent, (adjacent, carbon), .35), ((carbon, leaving), leaving, -.35))
    elif key == "H2SO4/benzene":
        h = path.hydrogen(acid)
        step("Alkene pi electrons take H from sulfuric acid at the less substituted end, "
             "leaving a tertiary carbocation at the other carbon",
             ((center, end), (end, h), .35), ((acid, h), acid, -.35))
        Chem.Kekulize(path.state, clearAromaticFlags=True)
        adjacent = pi_neighbor(ipso)
        step("Benzene donates a pi pair to the carbocation, forming a nonaromatic arenium ion",
             ((adjacent, ipso), (ipso, center), .35))
        h = path.hydrogen(ipso)
        step("Bisulfate removes H from the substituted carbon, restoring aromaticity and the acid catalyst",
             (acid, (acid, h), .35), ((ipso, h), (ipso, adjacent), -.35))
    else:
        proton("Protonate one acetal oxygen so neutral methanol can leave", acid, first)
        step("The other oxygen donates a lone pair as methanol leaves, forming an oxocarbenium ion",
             (second, (second, center), .35), ((center, first), first, -.35))
        step("Water attacks the electrophilic carbon; the pi pair returns to oxygen",
             (water, (water, center), .35), ((center, second), second, -.35))
        proton("Water removes a proton to give the hemiacetal", water, acid)
        proton("Activate the remaining methoxy group", acid, second)
        step("The hydroxyl oxygen reforms the carbonyl and expels methanol",
             (water, (water, center), .35), ((center, second), second, -.35))
        proton("Recover the aldehyde and regenerate acid", water, acid)
        proton("Under catalytic acid, protonate the aldehyde oxygen to promote ring closure", acid, water)
        step("The neutral aniline lone pair attacks intramolecularly to close a six-membered ring",
             (nitrogen, (nitrogen, center), .35), ((center, water), water, -.35))
        proton("Deprotonate nitrogen to give the cyclic carbinolamine", nitrogen, acid)
        proton("Convert the hydroxyl group to a water leaving group", acid, water)
        step("The nitrogen lone pair forms C=N as water leaves, giving an iminium ion",
             (nitrogen, (nitrogen, center), .35), ((center, water), water, -.35))
        proton("Deprotonation gives the cyclic imine; water removal favors condensation", nitrogen, acid)
    if len(row.products) != 1 or row.products[0] not in Chem.MolToSmiles(Chem.RemoveHs(path.state)).split("."):
        raise ValueError("The polar replay did not reach the predicted stereoisomer.")
    return path.steps
