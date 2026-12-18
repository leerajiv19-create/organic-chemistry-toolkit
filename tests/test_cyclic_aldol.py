"""Compare stages, carbon origins, reverse cuts and anti elimination geometry."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._cyclic_aldol import _path
from organic_chemistry_toolkit._independent_review import _verify


ALDOL = "intramolecular aldol"


@pytest.mark.parametrize("start,size,targets", [
    ("O=CCCCCC=O", 5, ["O=CC1=CCCC1"]),
    ("CC(=O)CCC(=O)CC", 5, ["O=C1C(C)=C(C)CC1", "O=C1C=C(CC)CC1"]),
    ("O=CCCCCCC=O", 6, ["O=CC1=CCCCC1"]),
    ("CC(=O)CCCC(C)=O", 6, ["CC1=CC(=O)CCC1"]),
    ("CC(=O)CCCCC=O", 5, ["CC(=O)C1=CCCC1", "CC1=C(C=O)CCC1"]),
])
def test_aldol_stages_and_reverse_inventory(start, size, targets):
    report = kit.predict_reaction(start, ALDOL)
    assert not report["favored_groups"] and not report["excluded"]
    assert all(e["mechanism"] == "pass" for e in report["audit"]["independent"])
    rows = report["candidates"]
    assert len(rows) == 2 * len(targets)
    steps = kit.generate_mechanism(start, ALDOL, show=False)["steps"]
    assert steps.independent_electrons.eq("pass").all()
    for row in rows.itertuples():
        dry = row.template.endswith("condensation")
        track = steps[steps.path == row.Index + 1]
        assert len(track) == (5 if dry else 3)
        assert track.before.tolist()[1:] == track.after.tolist()[:-1]
        assert track.charge.eq(-1).all() and track.electrons.nunique() == 1
        assert row.changes["ring_size"] == size
        assert sorted(Chem.CanonSmiles(track.after.iloc[2]).split(".")) == sorted(
            ["[OH-]", row.changes["aldol"]])
        assert sorted(Chem.CanonSmiles(track.after.iloc[-1]).split(".")) == sorted(
            [row.products[0], "[OH-]"] + (["O"] if dry else []))
        route = kit.plan_retrosynthesis(row.products[0], [start], max_steps=1, show=False,
                                       forward_depth=0, carbon_stock=True, reagents=[row.template])
        assert route["found"] and not route["routes"].missing_count.any()
    for stage in ("addition", "condensation"):
        name = ALDOL + " " + stage
        expected = set(rows[rows.template == name].products)
        assert set(kit.reaction_outcomes(start, name)["outcomes"]) == expected
        assert set(kit.predict_reaction(start, name)["candidates"].products) == expected
        if stage == "condensation":
            assert expected == {(Chem.CanonSmiles(s),) for s in targets}


def test_a_single_alpha_h_cannot_supply_both_protons():
    start = "O=C[C@H](C)CCCC=O"
    report = kit.predict_reaction(start, ALDOL)
    assert len(report["candidates"]) == 3
    row, = [r for r in report["candidates"].itertuples() if r.sites[1] == (0, 2)]
    assert row.template.endswith("addition") and "@" not in row.products[0]
    assert any("no alpha H remains" in n for n in report["notes"])
    assert len(kit.generate_mechanism(start, ALDOL, show=False)["steps"]) == 11
    with pytest.raises(ValueError):
        _path(Chem.MolFromSmiles(start), ALDOL, row._replace(changes={**row.changes, "aldol": "CCO"}))


@pytest.mark.parametrize("start", ["O=CCCCC=O", "O=CCCCCCCC=O", "CC(=O)CCCC(=O)OC",
                                   "O=C1CCCCC1CCC=O", "O=CCCCCC=O.CC", "O=CC=CCCC=O"])
def test_scope_agrees_across_workflows(start):
    assert kit.predict_reaction(start, ALDOL)["candidates"].empty
    for stage in (" addition", " condensation"):
        assert not kit.reaction_outcomes(start, ALDOL + stage)["outcomes"]


@pytest.mark.parametrize("tag,other,geometry", [
    ("@", "@", "Z"), ("@@", "@@", "Z"), ("@", "@@", "E"), ("@@", "@", "E"),
])
def test_anti_ketone_geometry_independent_of_input_order(tag, other, geometry):
    m = Chem.MolFromSmiles(f"CCC[C{tag}H](Cl)[C{other}H](C)C(=O)CC")
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        r = kit.predict_reaction(mol, "NaNH2")
        assert len(r["candidates"]) == 2 and not r["favored_groups"]
        (enone,), = r["preferred_elimination"]
        product = Chem.MolFromSmiles(enone)
        assert [str(b.GetStereo()) for b in product.GetBonds() if b.GetStereo()] == ["STEREO" + geometry]
        assert r["audit"]["independent"][0]["stereo"] == "pass"
        steps = kit.generate_mechanism(mol, "NaNH2", show=False)["steps"]
        assert len(steps) == 2 and steps.independent_electrons.eq("pass").all()
        assert sorted(Chem.CanonSmiles(steps.after[0]).split(".")) == sorted([enone, "N", "[Cl-]"])
        r["candidates"].at[0, "products"] = (Chem.MolToSmiles(product, isomericSmiles=False),)
        assert _verify(r, [mol])[0]["stereo"] == "fail"


def test_unassigned_center_and_protic_solvent():
    start = "CC(Br)[C@H](C)C(C)=O"
    r = kit.predict_reaction(start, "NaNH2")
    (enone,), = r["preferred_elimination"]
    assert not any(b.GetStereo() for b in Chem.MolFromSmiles(enone).GetBonds())
    assert kit.predict_reaction(start, "NaNH2", solvent="water")["candidates"].empty


@pytest.mark.parametrize("start,count", [("C1=CC=CCC1", 2), ("C=CC=C", 2), ("C=C/C=C/CC", 4)])
def test_deuterium_preserves_distinction_between_traps(start, count):
    r = kit.predict_reaction(start, "DCl")
    assert len(set(r["candidates"].products)) == count and not r["favored_groups"]
    assert all(e["mechanism"] == e["isotopes"] == "pass" for e in r["audit"]["independent"])
    f = kit.generate_mechanism(start, "DCl", show=False)["steps"]
    assert len(f) == 2 * count and f.independent_electrons.eq("pass").all()
    for row in r["candidates"].itertuples():
        p = Chem.MolFromSmiles(row.products[0])
        d, = [a.GetIdx() for a in p.GetAtoms() if a.GetIsotope() == 2]
        x, = [a.GetIdx() for a in p.GetAtoms() if a.GetAtomicNum() == 17]
        assert len(Chem.GetShortestPath(p, d, x)) == (4 if row.mechanism.startswith("1,2") else 6)
    if start == "C=CC=C":
        r["candidates"].at[0, "products"] = ("CC(Cl)C=C[2H]",)
        e = _verify(r, [Chem.MolFromSmiles(start)])[0]
        assert e["isotopes"] == "pass" and e["mechanism"] == "fail"


@pytest.mark.parametrize("leaving", ["Br", "I", "OS(=O)(=O)c1ccc(C)cc1"])
def test_solvent_capture_competes_with_elimination(leaving):
    start = f"CCC(C)({leaving})C(C)C"
    r = kit.predict_reaction(start, "AcOH")
    assert not r["favored_groups"] and r["preferred_elimination"] == [("CCC(C)=C(C)C",)]
    assert len(r["candidates"]) == 4 and ("CCC(C)(OC(C)=O)C(C)C",) in r["candidates"].products.tolist()
    assert all(e["mechanism"] == "pass" for e in r["audit"]["independent"])
    f = kit.generate_mechanism(start, "CH3COOH", show=False)["steps"]
    assert len(f) == 9 and f.independent_electrons.eq("pass").all() and f.charge.eq(0).all()


@pytest.mark.parametrize("start,reagent,medium", [
    ("C=CCC=C", "DCl", ""), ("C=CC=C", "DCl", "water"), ("OC=CC=C", "DCl", ""),
    ("CC(Br)CC", "HOAc", ""), ("CC(C)(Br)CC", "HOAc", "water"),
    ("CC1(Br)CCCCC1", "HOAc", ""), ("CC(C)(I)C#C", "HOAc", ""),
])
def test_unmodeled_ionization(start, reagent, medium):
    assert kit.predict_reaction(start, reagent, medium)["candidates"].empty


@pytest.mark.parametrize("start,target", [
    ("CC(=O)CCC1(C)C(=O)CCC1=O", "CC12CCC(=O)C=C1CCC2=O"),
    ("CC(=O)CCC1(C)C(=O)CCCC1=O", "CC12CCC(=O)C=C1CCCC2=O"),
])
def test_annulation_shares_one_edge(start, target):
    r = kit.predict_reaction(start, ALDOL + " condensation")
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles(target),)]
    product = Chem.MolFromSmiles(target)
    left, right = map(set, product.GetRingInfo().BondRings())
    assert len(left & right) == 1
    assert r["audit"]["independent"][0]["mechanism"] == "pass"
    assert not r["favored_groups"]
    f = kit.generate_mechanism(start, ALDOL, show=False)
    assert len(f["steps"]) == 8 and f["steps"].independent_electrons.eq("pass").all()


def test_two_step_annulation_needs_both_carbon_sources():
    target = "CC12CCC(=O)C=C1CCCC2=O"
    stock = ["CC1C(=O)CCCC1=O", "C=CC(C)=O"]
    args = dict(max_steps=2, forward_depth=0, stock_only=True, carbon_stock=True, show=False)
    result = kit.plan_retrosynthesis(target, stock, **args)
    assert result["steps"].reaction.tolist() == ["Michael addition", ALDOL + " condensation"]
    assert result["steps"].check.eq("exact_match").all()
    assert not kit.plan_retrosynthesis(target, stock[:1], **args)["found"]
    assert not kit.plan_retrosynthesis(target, stock, exclude=["Michael addition"], **args)["found"]


@pytest.mark.parametrize("alkyl,medium,wrong", [("CC", "EtOH", "MeOH"), ("C", "MeOH", "EtOH")])
def test_ester_annulation_leaves_activating_group_intact(alkyl, medium, wrong):
    start = f"CC(=O)C(C(=O)O{alkyl})CCC(C)=O"
    name = ALDOL + " condensation"
    r = kit.predict_reaction(start, name, solvent=medium)
    assert len(r["candidates"]) == 2 and not r["favored_groups"]
    assert all(e["mechanism"] == "pass" for e in r["audit"]["independent"])
    for s in ("water", wrong):
        assert kit.predict_reaction(start, name, solvent=s)["candidates"].empty
    f = kit.generate_mechanism(start, name, solvent=medium, show=False)
    assert len(f["steps"]) == 10 and f["steps"].independent_electrons.eq("pass").all()
    for row in r["candidates"].itertuples():
        assert Chem.MolFromSmiles(row.products[0]).HasSubstructMatch(Chem.MolFromSmarts("C(=O)O" + alkyl))
        last = f["steps"][f["steps"].path == row.Index + 1].iloc[-1]
        assert sorted(Chem.CanonSmiles(last.after).split(".")) == sorted([row.products[0], "[OH-]", alkyl+"O"])


@pytest.mark.parametrize("start", [
    "CC(=O)CCC1(C)CC(=O)CC1=O", "CC(=O)CCC1C(=O)CCCC1=O",
    "CC(=O)CCC1(C)C(=O)CCCCC1=O", "CC(=O)C(C(=O)O)CCC(C)=O",
    "CC(=O)C(C(=O)OCC)CC(C)=O",
])
def test_do_not_force_ineligible_adducts_into_six_membered_rings(start):
    assert kit.predict_reaction(start, ALDOL)["candidates"].empty
    assert not kit.reaction_outcomes(start, ALDOL + " condensation")["outcomes"]
