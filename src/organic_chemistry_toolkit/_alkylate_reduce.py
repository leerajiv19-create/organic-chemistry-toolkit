"""Net alpha alkylation, isolation and ketone reduction (no face ranking)."""

from itertools import product

from rdkit import Chem

from ._exam_workups import _row


_KEY = "LDA then alkyl halide then water then NaBH4"
_NAME = "enolate C-alkylation then ketone reduction"
_DRY = {"", "thf", "drythf", "ether", "dryether", "diethylether"}


def _scope(mol, partner):
    for graph in (mol, partner):
        if (len(Chem.GetMolFrags(graph)) != 1 or graph.GetStereoGroups()
                or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                       for a in graph.GetAtoms())):
            return
    ketones = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-C(=O)-[CX4]"))
    sites = partner.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3]-[Br,I]"))
    if len(ketones) != 1 or len(sites) != 1:
        return
    left, c, o, right = ketones[0]
    donor, x = sites[0]
    if (any(a.GetIdx() != x and (a.GetAtomicNum() != 6 or
            a.GetHybridization() != Chem.HybridizationType.SP3) for a in partner.GetAtoms())
            or partner.GetAtomWithIdx(x).GetIsotope()
            or partner.HasSubstructMatch(Chem.MolFromSmarts("[Br,I]-C-[CX4;H0]"))
            or any(len(r) < 5 for r in mol.GetRingInfo().AtomRings())):
        return
    for atom in mol.GetAtoms():
        if atom.GetIdx() in (c, o):
            continue
        if atom.GetAtomicNum() == 6 and atom.GetHybridization() == Chem.HybridizationType.SP3:
            continue
        # Remote dialkyl ethers and acetals survive the assumed neutral isolation.
        if not (atom.GetAtomicNum() == 8 and atom.GetDegree() == 2
                and all(a.GetAtomicNum() == 6 for a in atom.GetNeighbors())
                and len(Chem.GetShortestPath(mol, c, atom.GetIdx())) >= 5):
            return
    for alpha in (left, right):
        if mol.GetAtomWithIdx(alpha).GetTotalNumHs() and mol.GetRingInfo().NumAtomRings(alpha) <= 1:
            yield alpha, c, o, donor, x


def _predict(mol, partner, medium, temperature, notes, faces):
    if medium not in _DRY or temperature is not None and not -85 <= temperature <= -40:
        notes.append("Specify cold dry ether or THF for enolate formation. Water comes after alkylation.")
        return []
    results = {}
    for alpha, c, o, donor, x in _scope(mol, partner):
        offset = mol.GetNumAtoms()
        graph = Chem.RWMol(Chem.CombineMols(mol, partner))
        graph.AddBond(alpha, offset + donor, Chem.BondType.SINGLE)
        graph.RemoveAtom(offset + x)
        center = graph.GetAtomWithIdx(alpha)
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        center.SetNumExplicitHs(0)
        center.SetNoImplicit(False)
        Chem.SanitizeMol(graph)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        isolated = Chem.MolToSmiles(graph)
        graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
        for index in (c, o):
            graph.GetAtomWithIdx(index).SetNoImplicit(False)
        Chem.SanitizeMol(graph)
        centers = [s.centeredOn for s in Chem.FindPotentialStereo(graph)
                   if s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn in (alpha, c)] if faces else []
        for tags in product((Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW),
                            repeat=len(centers)):
            variant = Chem.Mol(graph)
            for index, tag in zip(centers, tags):
                variant.GetAtomWithIdx(index).SetChiralTag(tag)
            Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
            endpoint = Chem.MolToSmiles(variant)
            row = _row(endpoint, _NAME, _NAME, "Compare alpha sites; no C/O or conversion ratio.",
                       "Planar enolate and carbonyl; no face selected.",
                       {"isolated_ketone": isolated, "bond_order_changes": [(c, o, 2, 1)]})
            row["sites"] = {1: (0, alpha), 2: (0, c), 3: (0, o), 4: (1, donor), 5: (1, x)}
            results.setdefault((isolated, endpoint), row)
    if results:
        notes.append("Assume cold dry enolization, one C-alkylation, neutral isolation, then mild "
                     "borohydride in alcohol. Reducing first would remove the enolate precursor.")
    else:
        notes.append("Requires one enolizable saturated ketone and an accessible methyl or primary "
                     "bromide or iodide. Protic groups and extra electrophiles are outside scope.")
    return list(results.values())


def _path(mol, partner, row):
    """Balanced local C-capture ledger. Later reagents are reserved, not mixed."""
    from ._carbonyl_flow import _Replay
    from ._ester_enolate import _INPUTS, _EXTRAS

    if partner is None or row.template != _NAME or len(row.products) != 1:
        raise ValueError("Supply one alkyl halide and a single C-capture product.")
    for alpha,c,o,donor,x in _scope(mol,partner):
        if row.sites == {1:(0,alpha),2:(0,c),3:(0,o),4:(1,donor),5:(1,x)}:
            break
    else:
        raise ValueError("Ketone or halide site mismatch.")
    combined = Chem.CombineMols(mol,partner)
    offset = mol.GetNumAtoms()
    nitrogen = combined.GetNumAtoms()
    combined = Chem.CombineMols(combined,Chem.MolFromSmiles(_INPUTS))
    boron = combined.GetNumAtoms()
    path = _Replay(Chem.CombineMols(combined,Chem.MolFromSmiles("[BH4-].[Na+].O")),
                   [alpha,boron,boron+2])
    path.proton("LDA removes the alpha H; show the carbon contributor",alpha,nitrogen)
    path.state.GetAtomWithIdx(alpha).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    path.step("Add the halide: enolate carbon attacks and halide leaves",
              (alpha,(alpha,offset+donor),.35), ((offset+donor,offset+x),offset+x,-.35))
    leaving = f"[{partner.GetAtomWithIdx(x).GetSymbol()}-]"
    salts = (*_EXTRAS,leaving,"[Na+]")
    if not path.matches(row.changes["isolated_ketone"],(*salts,"[BH4-]","O")):
        raise ValueError("Capture did not give the recorded isolated ketone.")
    h = path.hydrogen(boron)
    path.step("After neutral isolation, transfer hydride to the ketone",
              ((boron,h),(h,c),.35), ((c,o),o,-.35))
    path.proton("Protonate the alkoxide at workup",boron+2,o)
    if not path.matches(row.products[0],(*salts,"B","[OH-]")):
        raise ValueError("Only unresolved new faces are supported for ordered replay.")
    return path.steps
