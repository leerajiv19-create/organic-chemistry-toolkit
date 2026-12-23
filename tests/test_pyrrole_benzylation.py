"""The benzyl group must be available from the exact stock halide."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _pyrrole_benzylation as benzyl


@pytest.mark.parametrize("x", ["Cl", "Br", "I"])
@pytest.mark.parametrize("search", ["guided", "hybrid"])
def test_fused_pyrrole_exact_independent_cut(x, search):
    stock = ["Cc1ccc2[nH]ccc2c1", x + "Cc1cccc(F)c1"]
    target = "Cc1ccc2n(Cc3cccc(F)c3)ccc2c1"
    result = octk.plan_retrosynthesis(target, stock, max_steps=1, forward_depth=0,
                                      stock_only=True, carbon_stock=True, search=search,
                                      review_competition=True, first_match=True, show=False)
    step, = result["steps"].itertuples()
    assert step.reaction in benzyl._STEPS and step.coproducts == (x,)
    assert step.check == "exact_match"
    assert {v[1] for v in step.route_origins.values()} == set(map(Chem.CanonSmiles, stock))
    assert len(step.route_origins) == sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(target).GetAtoms())


def test_isotope_and_remote_stereo_survive_benzylation():
    donor = "C[C@H](F)c1ccc[15nH]1"
    partner = "[81Br][13CH2]c1ccccc1"
    target = "C[C@H](F)c1ccc[15n]1[13CH2]c1ccccc1"
    report = octk.reaction_outcomes(donor, benzyl._STEPS[0], partner, explain=True)
    row, = report["ranked_outcomes"]
    assert set(row["products"]) == {Chem.CanonSmiles(target), "[81BrH]"}
    refs = row["why"]["changes"]["product_origins"]
    assert sorted(ref for part in refs for ref in part) == [
        (j, a.GetIdx()) for j, s in enumerate((donor, partner)) for a in Chem.MolFromSmiles(s).GetAtoms()]
    for stock in ([donor, "BrCc1ccccc1"], [donor.replace("@", "@@"), partner]):
        result = octk.plan_retrosynthesis(target, stock, max_steps=1, forward_depth=0,
                                          stock_only=True, carbon_stock=True, show=False)
        assert result["steps"].empty


@pytest.mark.parametrize("donor", [
    "Cn1cccc1", "c1cn[nH]c1", "Oc1cc[nH]c1", "NCCc1cc[nH]c1",
    "c1cc[nH]c1-c1cc[nH]c1", "c1cc[nH]c1.O", "BrCCc1cc[nH]c1",
    "COC(=O)Cc1cc[nH]c1", "O=Cc1cc[nH]c1",
])
def test_competing_donors_and_unsupported_rings(donor):
    assert not octk.reaction_outcomes(donor, benzyl._STEPS[0], "BrCc1ccccc1")["outcomes"]


@pytest.mark.parametrize("partner", [
    "Brc1ccccc1", "CC(Br)c1ccccc1", "BrCCc1ccccc1", "BrCc1cccc(CBr)c1",
    "BrCc1cccc(O)c1", "BrCc1ccccc1.Br", "ClCc1ccccc1", "BrCc1ccccn1",
])
def test_benzyl_bromide_scope(partner):
    assert not octk.reaction_outcomes("c1cc[nH]c1", benzyl._STEPS[0], partner)["outcomes"]
