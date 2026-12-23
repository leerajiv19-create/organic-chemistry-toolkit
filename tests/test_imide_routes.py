"""Distinguish donor identity, retained N–O bonds and coformed hydrazide."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


DIRECT = "Mitsunobu substitution with phthalimide"
OXY = "Mitsunobu substitution with N-hydroxyphthalimide"
CLEAVE = "phthalimide hydrazinolysis"
RING = "1C(=O)c2ccccc2C1=O"
HYDRAZIDE = Chem.CanonSmiles("O=C1NNC(=O)c2ccccc21")


@pytest.mark.parametrize("tag", ["@", "@@", ""])
@pytest.mark.parametrize("reaction,partner,end", [
    (DIRECT, "[15NH]", "[15NH2]"), (OXY, "[18OH][15N]", "[18O][15NH2]"),
])
def test_atom_sources_across_substitution_and_release(tag, reaction, partner, end):
    chain = f"C[C{tag}H](F)[13CH2]"
    alcohol = Chem.MolFromSmiles(chain + "[17OH]")
    donor = partner + RING
    for feed in (alcohol, Chem.RenumberAtoms(alcohol, [4, 3, 2, 1, 0])):
        protected, = octk.reaction_outcomes(feed, reaction, donor)["outcomes"]
        intermediate, = protected
        assert "17O" not in intermediate
        products, = octk.reaction_outcomes(intermediate, CLEAVE)["outcomes"]
        assert set(products) == {Chem.CanonSmiles(chain + end), HYDRAZIDE}


@pytest.mark.parametrize("feed", [
    "CC(C)O", "CC(C)(C)O", "CC(C)(C)CO", "Oc1ccccc1", "OCCO", "NCCO", "CCO.C",
])
def test_outside_primary_substitution_scope(feed):
    assert not octk.reaction_outcomes(feed, OXY, "ON" + RING)["outcomes"]


@pytest.mark.parametrize("reaction,partner", [
    (DIRECT, "ON"), (OXY, "N"), (OXY, "CON"), (OXY, "C.ON"),
])
def test_wrong_partner_is_not_substituted(reaction, partner):
    assert not octk.reaction_outcomes("CCO", reaction, partner + RING)["outcomes"]


@pytest.mark.parametrize("feed", ["CC(=O)CO", "COC(=O)CC", "BrCC", "C1OC1CO"])
def test_competing_hydrazine_acceptors(feed):
    assert not octk.reaction_outcomes(feed + "N" + RING, CLEAVE)["outcomes"]


def test_workup_independent_review_checks_oxygen_and_coproduct():
    mol = Chem.MolFromSmiles("CCOCC[18O][15N]" + RING)
    result = octk.predict_reaction(mol, "hydrazine then workup", solvent="ethanol")
    products, = result["candidates"].products
    assert set(products) == {"CCOCC[18O][15NH2]", HYDRAZIDE}
    audit, = _verify(result, [mol])
    assert audit["mechanism"] == audit["atoms"] == audit["isotopes"] == "pass"
    result["candidates"].at[0, "products"] = (HYDRAZIDE, "[15NH2][18O]CCOCC")
    reordered, = _verify(result, [mol])
    assert reordered["isotopes"] == "pass" and reordered["status"] != "fail"
    result["candidates"].at[0, "products"] = ("CC[18O]CCO[15NH2]", HYDRAZIDE)
    assert _verify(result, [mol])[0]["status"] == "fail"
    result["candidates"].at[0, "products"] = (products[0],)
    assert _verify(result, [mol])[0]["status"] == "fail"


@pytest.mark.parametrize("depth", [0, 2])
def test_exact_stock_and_labelled_reverse_search(depth):
    target = "C[C@H](F)C[18O][15NH2]"
    feed = "C[C@H](F)CO"
    donor = "[18OH][15N]" + RING
    options = dict(forward_depth=depth, max_steps=2, carbon_stock=True, show=False, top=1)
    result = octk.plan_retrosynthesis(target, [feed, donor], **options)
    first, last = result["steps"].itertuples()
    assert (first.reaction, last.reaction) == (OXY, CLEAVE)
    assert first.inputs == (Chem.CanonSmiles(feed), Chem.CanonSmiles(donor))
    assert last.coproducts == (HYDRAZIDE,)
    assert len(last.route_origins) == 3
    assert {ref[1] for ref in last.route_origins.values()} == {Chem.CanonSmiles(feed)}
    for wrong in ([feed, "O[15N]" + RING], ["C[C@@H](F)CO", donor], [feed]):
        assert not octk.plan_retrosynthesis(target, wrong, **options)["found"]
