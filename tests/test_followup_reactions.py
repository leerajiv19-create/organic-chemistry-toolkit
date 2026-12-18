"""Test charged intermediates, competing closures and complete arrow inventories."""
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify
from organic_chemistry_toolkit._tether import _replay


def _checked(start, reagent, **kwargs):
    report = predict_reaction(start, reagent, **kwargs)
    assert not report["favored_groups"] and not report["excluded"]
    assert not report["candidates"].empty
    for check in report["audit"]["independent"]:
        assert all(check[field] == "pass" for field in ("atoms", "charge", "mechanism", "skeleton"))
    flow = generate_mechanism(start, reagent, show=False, **kwargs)
    assert flow["steps"].path.nunique() == len(report["candidates"])
    for _, steps in flow["steps"].groupby("path"):
        assert steps.independent_electrons.eq("pass").all()
        assert steps.charge.nunique() == steps.electrons.nunique() == 1
        assert steps.after.tolist()[:-1] == steps.before.tolist()[1:]
    return report, flow["steps"]


@pytest.mark.parametrize("start,product", [
    ("OCCBr", "C1CO1"), ("CC(C)(O)CBr", "CC1(C)CO1"), ("OCCCBr", "C1COC1"),
    ("OCCCCCl", "C1CCOC1"), ("OCCCCCI", "C1CCOCC1"),
])
def test_count_tether_from_oxygen_to_leaving_site(start, product):
    r, steps = _checked(start, "NaOH")
    rows = r["candidates"]
    closure, = rows[rows.mechanism == "intramolecular SN2"].itertuples()
    assert closure.products == (Chem.CanonSmiles(product),)
    path = steps[steps.path == closure.Index + 1]
    assert len(path) == 2 and "[O-]" in path.iloc[0].after
    expected = Chem.MolFromSmiles(product)
    assert closure.changes["ring_size"] == len(expected.GetRingInfo().AtomRings()[0])
    if start == "OCCCBr":
        assert ("OCCCO",) in rows.products.tolist()


@pytest.mark.parametrize("start", ["OCC(CBr)CCl", "ClCC(CO)CBr", "BrCC(CCl)CO"])
def test_leaving_group_only_breaks_matched_tether_tie(start):
    r, steps = _checked(start, "NaOH")
    assert r["preferred_closure"] == [("ClCC1COC1",)]
    assert set(r["candidates"].products) == {("BrCC1COC1",), ("ClCC1COC1",)}
    assert not predict_reaction(start, "NaOH", product_formula="C4H7BrO")["preferred_closure"]
    assert len(steps) == 4


def test_different_ring_sizes_and_neopentyl_crowding():
    r = predict_reaction("OCC(CCl)CCBr", "NaOH")
    assert len(r["candidates"]) == 2 and not r["preferred_closure"]
    for start in ("OCCCCCCBr", "OCCC(C)(C)CBr", "OCCC(F)", "OCCC(Br)C"):
        assert "hydroxide alkoxide closure" not in predict_reaction(start, "NaOH")["candidates"].template.tolist()


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_terminal_opening_preserves_remote_configuration(tag):
    start = f"ClCCC[C{tag}H]1CO1"
    # Keep ligand order at the untouched center: tether, O, former epoxide CH2, H.
    target = Chem.CanonSmiles(f"C1CC[C{tag}H](O1)CC")
    r, steps = _checked(start, "RLi", second="[Li]C", solvent="THF")
    assert r["candidates"].products.tolist() == [(target,)]
    assert len(steps) == 2 and "[O-]" in steps.after[0] and "[Li+]" in steps.after[0]
    assert sorted(Chem.CanonSmiles(steps.after[1]).split(".")) == sorted([target, "[Cl-]", "[Li+]"])
    assert r["audit"]["independent"][0]["stereo"] == "pass"


def test_cascade_needs_a_dry_medium_and_suitable_tether():
    r, _ = _checked("ClCCCCC1CO1", "n-butyllithium")
    assert r["candidates"].products.tolist() == [("CCCCCC1CCCCO1",)]
    for s, solvent in [("ClCCCC1CO1", "EtOH"), ("BrCCCC1CO1", ""), ("ClCCC1CO1", ""),
                       ("ClCCCC1CO1", "water"), ("ClCCCC1CO1", "AcOH")]:
        assert predict_reaction(s, "RLi", solvent, second="C[Li]")["candidates"].empty


def test_replay_refuses_stale_intermediate_metadata():
    m, partner = map(Chem.MolFromSmiles, ("ClCCCC1CO1", "CC[Li]"))
    row, = predict_reaction(m, "RLi", second=partner)["candidates"].itertuples()
    for forged in [row._replace(sites={**row.sites, 3: (0, 0)}),
                   *(row._replace(changes={**row.changes, **change}) for change in
                     (dict(ring_size=6), dict(formed_bonds=[]), dict(alkoxide="CCO")))]:
        with pytest.raises(ValueError):
            _replay(m, "RLi", forged, partner)


def test_protonation_before_benzylic_displacement():
    r, steps = _checked("COc1cccc(CO)c1", "HBr")
    assert r["candidates"].products.tolist() == [("COc1cccc(CBr)c1",)]
    assert len(steps) == 2 and "[Br-]" in steps.after[0]
    assert "O" in Chem.CanonSmiles(steps.after[1]).split(".")
    assert predict_reaction("COc1cccc(CO)c1", "HBr", temperature=90)["candidates"].empty
    assert predict_reaction("OCCc1ccccc1", "HBr")["candidates"].empty


@pytest.mark.parametrize("base,metal", [("potassium hydride", "[K+]"), ("NaH", "[Na+]")])
@pytest.mark.parametrize("start", ["CC(=O)CC(C)=O", "COC(=O)CC#N", "N#CCP(=O)(OCC)OCC", "N#CCC#N"])
def test_hydride_can_remove_a_proton_instead_of_reducing(start, base, metal):
    r, steps = _checked(start, base, solvent="dry THF")
    assert len(steps) == 1 and steps.charge[0] == 0
    product, = r["candidates"].products.iloc[0]
    assert sorted(Chem.CanonSmiles(steps.after[0]).split(".")) == sorted([metal, product, "[H][H]"])
    assert r["audit"]["independent"][0]["expected_charge_delta"] == -1
    assert Chem.MolFromSmiles(product).HasSubstructMatch(Chem.MolFromSmarts("[CH-]"))


@pytest.mark.parametrize("start,solvent", [("CC(C)=O", ""), ("N#CCC#N", "MeOH"),
                                          ("CC(=O)CC(=O)O", ""), ("CC(=O)C(C)C(C)=O", ""),
                                          ("N#CCC(=O)CCO", "")])
def test_outside_doubly_activated_methylene_scope(start, solvent):
    assert predict_reaction(start, "KH", solvent)["candidates"].empty


def test_remote_attack_moves_pi_pair_and_retains_carboxylate():
    s = "CC(=O)OC(CC)(CC)C=C"
    r, steps = _checked(s, "KF")
    assert len(steps.transfers[0]) == 3
    assert r["candidates"].products.tolist() == [("CCC(=CCF)CC", "CC(=O)[O-]")]
    r["candidates"].at[0, "products"] = ("CCC(F)(CC)C=C", "CC(=O)[O-]")
    check, = _verify(r, [Chem.MolFromSmiles(s)])
    assert check["atoms"] == "pass" and check["mechanism"] == "fail"
    for substrate, medium in [(s, "water"), ("C=CCOC(C)=O", ""), ("CC(C)(C)OC(C)=O", "")]:
        assert predict_reaction(substrate, "KF", medium)["candidates"].empty
