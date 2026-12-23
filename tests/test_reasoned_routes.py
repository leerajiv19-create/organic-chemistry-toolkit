"""Check electron-discovered products against independent graph and inventory constraints."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _site_closures
from organic_chemistry_toolkit._site_reasoning import _analyze


def plan(target, feeds, steps=1, **options):
    return octk.plan_retrosynthesis(target, feeds, max_steps=steps, max_nodes=30,
                                    carbon_stock=True, first_match=True, show=False, **options)


@pytest.mark.parametrize("source,product,leaving", [
    ("[18O-]CCC[C@H](Br)C", "C[C@H]1CCC[18O]1", "[Br-]"),
    ("[S-]CCCCCCl", "C1CCSCC1", "[Cl-]"),
    ("[NH-]CCCCI", "C1CCNC1", "[I-]"),
    ("[O-]CCCCOS(=O)(=O)C", "C1CCOC1", "CS(=O)(=O)[O-]"),
])
def test_displacement_closure_matches_whole_mixture(source, product, leaving):
    name = "tethered anion displacement"
    outcome = octk.reaction_outcomes(source, name)
    assert outcome["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (product, leaving))))]
    step, = plan(product, [source], final_reaction=name)["steps"].itertuples()
    assert step.reaction == name and step.check == "exact_match" and step.coproducts == (leaving,)
    assert {v[1] for v in step.route_origins.values()} == {Chem.CanonSmiles(source)}


def test_discovery_is_required_and_cannot_supply_an_unmapped_edit(monkeypatch):
    name = "tethered anion displacement"
    assert not plan("C[C@@H]1CCCO1", ["[O-]CCC[C@H](Br)C"], final_reaction=name)["found"]
    monkeypatch.setattr(_site_closures, "_displacement_products", lambda _: {("C1CCCC1", "[Br-]")})
    assert not octk.reaction_outcomes("[O-]CCCCBr", name)["outcomes"]


@pytest.mark.parametrize("s", ["[O-]CCCBr", "OCCCCBr", "[S-]CCCCC=CBr", "[O-]CCCC(C)(C)Cl",
                               "[O-]CC.CCBr", "[O-]CCCCF", "CC(=O)[O-].CCCCI"])
def test_no_unverified_ring(s):
    assert not octk.reaction_outcomes(s, "tethered anion displacement")["outcomes"]


def test_proton_balance_in_amine_closure():
    assert octk.reaction_outcomes("NCCCCBr", "tethered amine displacement")["outcomes"] == [
        ("C1CC[NH2+]C1", "[Br-]")]
    assert not plan("C1CCNC1", ["NCCCCBr"], final_reaction="tethered amine displacement")["found"]


@pytest.mark.parametrize("acid,product,rx", [
    ("O=C(Cl)[C@H](C)Cc1ccccc1", "O=C1[C@H](C)Cc2ccccc21", _site_closures._ACYL[0]),
    ("O=C(Cl)CCOc1ccccc1Br", "O=C1CCOc2c(Br)cccc21", _site_closures._ACYL[1]),
])
def test_intramolecular_acylation_and_backwards_recovery(acid, product, rx):
    step, = plan(product, [acid], forward_depth=0, final_reaction=rx)["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(acid),) and step.coproducts == ("Cl",)
    path = octk.generate_mechanism(acid, "AlCl3", show=False)
    assert path["steps"].independent_electrons.tolist() == ["pass"] * 4


def test_phenol_must_displace_before_acid_activation():
    steps = plan("O=C1CCOc2ccccc21", ["Oc1ccccc1", "O=C(O)CCBr"], 3)["steps"]
    assert steps.reaction.tolist() == ["phenol Williamson synthesis", "acid chloride formation",
                                       "intramolecular aryl acylation"]
    assert steps.iloc[0].cautions
    assert not octk.reaction_outcomes("Oc1ccccc1", "phenol Williamson synthesis", "O=C(Cl)CCBr")["outcomes"]


@pytest.mark.parametrize("group,feed", [("dimethyl", "COC(CN)OC"), ("diethyl", "CCOC(CN)OCC")])
def test_acetal_and_sulfur_release_are_charged_separate_steps(group, feed):
    target = "O=CCNC(=O)CCS"
    stock = ["CCC(=O)SCCC(=O)O", feed]
    r = plan(target, stock, 3)
    assert r["steps"].reaction.tolist() == ["amide formation", "thioester hydrolysis to thiol",
                                           group + " acetal hydrolysis"]
    assert r["steps"].iloc[1].coproducts == ("CCC(=O)O",)
    assert not plan(target, stock, 2)["found"]
    assert not plan(target, stock, 3, exclude=[group + " acetal hydrolysis"])["found"]


@pytest.mark.parametrize("name", ["LiAlH4 acid chloride reduction", "Rosenmund reduction",
                                  "DIBAL-H acid chloride reduction"])
def test_no_single_end_acyl_halide_reduction(name):
    assert not octk.reaction_outcomes("O=C(Cl)CCC(=O)Cl", name)["outcomes"]
    assert octk.reaction_outcomes("CCC(=O)Cl", name)["outcomes"]


def test_activation_and_deactivation_are_path_specific():
    source = "Clc1ccncc1"
    sites = _analyze(Chem.MolFromSmiles(source))
    assert any(s["kind"] == "aryl halide" and s["center"] == 1 for s in sites)
    assert not octk.reaction_outcomes(source, "Friedel-Crafts acylation", "CC(=O)Cl")["outcomes"]
    assert not octk.reaction_outcomes(source, "Friedel-Crafts isobutyrylation")["outcomes"]
    assert octk.reaction_outcomes(source, "activated chloroazine substitution with ammonia", "N")["outcomes"]
    assert not any(s["kind"] == "aryl halide" for s in _analyze(Chem.MolFromSmiles("Clc1cccnc1")))
