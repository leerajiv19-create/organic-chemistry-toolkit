"""Check donor identity, competition, and complete replay across acyl activation."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("name,donor,gases", [
    ("oxalyl chloride", "O=C(Cl)C(=O)Cl", ["O=C=O", "[C-]#[O+]"]),
    ("thionyl chloride", "O=S(Cl)Cl", ["O=S=O"]),
])
def test_activation_then_thiolysis(name, donor, gases):
    acid = "CC[13C](=O)O"
    target = Chem.CanonSmiles("CC[13C](=O)S[13CH3]")
    reaction = "carboxylic acid activation with " + name
    report = octk.reaction_outcomes(acid, reaction, donor)
    assert report["outcomes"] == [tuple(sorted(["CC[13C](=O)Cl", "Cl", *gases]))]
    assert not octk.reaction_outcomes(acid, reaction, "CC(=O)Cl")["outcomes"]
    feeds = [donor, acid, "[13CH3]S"]
    r = octk.plan_retrosynthesis(target, feeds, max_steps=2, carbon_stock=True, show=False,
                                 first_match=True, exclude=["acid chloride formation"])
    first, last = r["steps"].itertuples()
    assert first.reaction == reaction and last.reaction == "acid chloride thiolysis"
    assert last.inputs[0] == first.forward_product and last.forward_product == target
    assert {v[1] for v in last.route_origins.values()} == set(feeds[1:])


@pytest.mark.parametrize("partner", ["CS(=O)C", "CSC", "NCCS", "OCCS", "SCCS", "CC(=O)S"])
def test_no_unjustified_thiolysis(partner):
    assert not octk.reaction_outcomes("CCC(=O)Cl", "acid chloride thiolysis", partner)["outcomes"]
    assert octk.predict_reaction("CCC(=O)Cl", "acyl chloride + nucleophile",
                                 second=partner)["candidates"].empty


def test_acyl_bromide_and_competing_electrophiles():
    name = "acid bromide thiolysis"
    assert octk.reaction_outcomes("CC(=O)Br", name, "C[34SH]")["outcomes"] == [
        ("Br", Chem.CanonSmiles("CC(=O)[34S]C"))]
    for feed in ["CC(=O)Cl", "BrCC(=O)Br", "C=CC(=O)Br", "O=C(Br)CCC(=O)Br"]:
        assert not octk.reaction_outcomes(feed, name, "CS")["outcomes"]
    assert octk.predict_reaction("CCC(=O)Cl", "acyl chloride + nucleophile",
                                 "water", second="CCS")["candidates"].empty
