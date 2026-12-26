"""Check atom inventories, mapped donors and non-unique outcomes on new scaffolds."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _assembly470 as rules
from organic_chemistry_toolkit._resonance_reasoning import _drawing_forms


def _inventory(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(".".join(smiles)))
    assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for a in mol.GetAtoms()), Chem.GetFormalCharge(mol)


@pytest.mark.parametrize("name,feeds", [(n, x) for n, _, _, _, x, _ in rules._families()])
def test_balanced_endpoints(name, feeds):
    before, charge = _inventory(feeds)
    outcomes = octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]
    assert outcomes
    if name == rules._CYCLIC:
        before[1, 0] += 2  # net hydride plus proton
    if name == rules._AZO:
        before[1, 0] -= 1  # base traps the displaced proton
        charge -= 1
    for group in outcomes:
        assert _inventory(group) == (before, charge)


def _plan(target, feeds, steps):
    return octk.plan_retrosynthesis(target, feeds, max_steps=steps, max_nodes=30,
                                    stock_only=True, carbon_stock=True, first_match=True,
                                    review_competition=True, show=False)


@pytest.mark.parametrize("group", ["CC", "F", "CO"])
def test_azo_competition(group):
    aryl = f"c1ccc({group})cc1"
    target = "Oc1ccc(N=N" + aryl.replace("1", "2") + ")cc1"
    plan = _plan(target, ["N" + aryl, "O=NO", "Oc1ccccc1"], 2)
    diazo, capture = plan["steps"].itertuples()
    assert "O=NO" in diazo.inputs and capture.reaction == rules._AZO
    assert (Chem.CanonSmiles("Oc1ccccc1N=N" + aryl),) in capture.other_products
    assert len(capture.route_origins) == target.count("c") + group.count("C")


@pytest.mark.parametrize("tail", ["c1ccc(F)cc1", "c1cccc(Cl)c1", "c1ccccc1"])
def test_nitrile_ester_join_preserves_donor_and_pays_for_preparation(tail):
    target = "Nc1cc(-" + tail.replace("1", "2") + ")no1"
    feeds = ["OC(=O)" + tail, "CCO", "CC#N", "NO"]
    first, second, third = _plan(target, feeds, 3)["steps"].itertuples()
    assert first.reaction == "esterification" and first.forward_product in second.inputs
    assert "CCO" in second.coproducts
    assert Counter(x[1] for x in third.route_origins.values()) == {Chem.CanonSmiles(feeds[0]): 7, "CC#N": 2}
    assert not _plan(target, feeds, 2)["found"]


@pytest.mark.parametrize("hand", ["@", "@@"])
@pytest.mark.parametrize("halogen", ["Br", "I"])
def test_sulfur_and_stereo(hand, halogen):
    partner = f"C[C{hand}H](F)C[34SH]"
    target = f"C[C{hand}H](F)C[34S]c1ccc(C)cc1"
    step, = _plan(target, [partner, halogen + "c1ccc(C)cc1"], 1)["steps"].itertuples()
    assert step.forward_product == Chem.CanonSmiles(target)
    assert tuple(step.coproducts) == (halogen,)
    assert not _plan(target, [partner.replace("34", ""), halogen + "c1ccc(C)cc1"], 1)["found"]


@pytest.mark.parametrize("name,x,y", [
    (rules._ALPHA, "CCC(C)=O", "O=S(=O)(Cl)Cl"),
    (rules._ALPHA, "CC(C)=O", "O=S(Cl)Cl"),
    (rules._OXIME, "CS(=O)(=O)Cl", "CC=NO"),
    (rules._CYANOETHYL[0], "C=CC#N", "NCCN"),
    (rules._SULFIDE[0], "Brc1ccccc1", "CC(=O)S"),
    (rules._INDOLE, "c1cc[nH]c1", "BrCCN"),
    (rules._AZO, "N#[N+]c1ccccc1", "COc1ccccc1"),
])
def test_transfer_scope(name, x, y):
    assert not octk.reaction_outcomes(x, name, y)["outcomes"]


@pytest.mark.parametrize("label,start,goal", [
    ("2-iodoxybenzoic acid in DMSO", "CC[13CH2][18OH]", "CC[13CH]=[18O]"),
    ("Collins reagent, dichloromethane", "CC(O)CC", "CC(=O)CC"),
    ("tetrabutylammonium borohydride in THF", "CC[13CH]=[18O]", "CC[13CH2][18OH]"),
])
def test_net_only(label, start, goal):
    r = octk.generate_mechanism(start, label, show=False)
    assert r["status"] == "no mechanism" and r["steps"].empty
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles(goal),)]


@pytest.mark.parametrize("label,start,medium", [
    ("IBX", "CCO", "water"), ("Collins reagent", "CC(O)CO", "DCM"),
    ("Bu4NBH4", "CCC(=O)OC", "THF"), ("Bu4NBH4", "CCC=O", "water"),
])
def test_net_scope(label, start, medium):
    assert octk.predict_reaction(start, label, solvent=medium)["candidates"].empty


@pytest.mark.parametrize("ring", ["c1ccccn1", "c1cccnc1", "c1ccncc1"])
def test_pyridine_chain_preserves_ring_and_regenerates_bromine_radical(ring):
    report = octk.generate_mechanism("CC" + ring, "NBS, heat", enumerate_faces=True, show=False)
    assert set(report["candidates"].products) == {
        (Chem.CanonSmiles(f"C[C{hand}H](Br)" + ring),) for hand in ("@", "@@")}
    assert len(report["steps"]) == 4
    for _, path in report["steps"].groupby("path"):
        first, second = path.itertuples()
        assert first.mapped_after == second.mapped_before
        for step in (first, second):
            assert step.independent_electrons == "pass" and step.electrons_per_arrow == 1
            assert len(step.transfers) == 3
        assert "[Br]" in second.after.split(".")


@pytest.mark.parametrize("smiles,count", [
    ("c1ccccc1", 2), ("Oc1ccccc1", 5), ("Nc1ccccc1", 5), ("CC(=O)OC", 2),
    ("[18O-]C(C)=O", 2), ("NC(N)=O", 3), ("C[C@H](F)C(=O)N", 2),
])
def test_indexed_drawings(smiles, count):
    m = Chem.MolFromSmiles(smiles)
    forms, capped = _drawing_forms(m)
    assert len(forms) == count and not capped
    assert all((f.GetConformer().GetPositions() == forms[0].GetConformer().GetPositions()).all()
               for f in forms)
    def nuclei(mol):
        return [(a.GetAtomicNum(), a.GetIsotope(), a.GetTotalNumHs(), a.GetChiralTag(),
                 sorted(n.GetIdx() for n in a.GetNeighbors())) for a in mol.GetAtoms()]
    assert all(nuclei(f) == nuclei(m) and Chem.GetFormalCharge(f) == Chem.GetFormalCharge(m)
               for f in forms)
    if smiles == "Oc1ccccc1":
        assert {a.GetIdx() for f in forms for a in f.GetAtoms() if a.GetFormalCharge() == -1} == {2, 4, 6}
        assert _drawing_forms(m, limit=3)[1]


def test_symmetric_ring_paths_and_oxygen_donation():
    from organic_chemistry_toolkit._resonance_player import _ledger_mol, _moves
    from organic_chemistry_toolkit._independent_review import _electron_check

    report = octk.generate_mechanism("COc1ccccc1", "Br2/FeBr3", show=False)
    totals = []
    for item in report["steps"].itertuples():
        if item.step != 1:
            continue
        mol = _ledger_mol(item.mapped_after)
        forms, capped = _drawing_forms(mol, limit=24)
        assert not capped
        totals.append(len(forms))
        attacked, = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6
                     and any(n.GetAtomicNum() == 35 for n in a.GetNeighbors())]
        positives = {a.GetIdx() for m in forms for a in m.GetAtoms() if a.GetFormalCharge() == 1}
        assert positives == ({1, 2, 4, 6} if attacked in (3, 5, 7) else {3, 5, 7})
        for i, left in enumerate(forms):
            for right in forms[i+1:]:
                moves = _moves(left, right)
                assert moves and _electron_check(left, moves, right) == "pass"
                assert _electron_check(left, moves[:-1], right) == "fail"
    assert sorted(totals) == [3, 4, 4]


def test_lecture_comparison_clears_with_step():
    import ipywidgets as w
    from organic_chemistry_toolkit._mechanism_player import _player

    report = octk.generate_mechanism("Cc1ccccc1", "Br2/FeBr3", show=False)
    view = _player(w, report, 1, overview=lambda rows: None)
    buttons, box = view.children[-2:]
    buttons.children[1].click()
    choices, pictures, caption = box.children[1].children[1:]
    assert len(choices.options) == 3
    old = caption.value
    choices.index = 1
    assert old != caption.value and all(bytes(pictures.children[i].value).startswith(b"\x89PNG") for i in (0, 2))
    view.children[1].children[2].click()
    assert not box.children


def test_pyrrole_protection_precedes_bromination():
    feeds = ["Cc1ccc2[nH]ccc2c1", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
             "O=C1CCC(=O)N1Br", "C#N"]
    plan = _plan("N#CCc1ccc2n(C(=O)OC(C)(C)C)ccc2c1", feeds, 4)
    assert plan["steps"].reaction.tolist() == [
        rules._BOC, "benzylic methyl bromination with NBS", "HCN deprotonation",
        "alkyl halide cyanation with cyanide ion"]
