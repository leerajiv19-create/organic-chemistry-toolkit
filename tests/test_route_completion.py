"""Transfer controls for mapped partners, competitive sites and joint closure."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import (
    _ARYL_AMMONIA, _AZINE_ALCOHOL, _OXIME_CAPTURE, _OXIME_REDUCTION,
)


@pytest.mark.parametrize("substrate,partner,name", [
    ("Clc1cccnc1", "CCO", _AZINE_ALCOHOL),
    ("Clc1ccc(C#N)cc1", "CCO", _AZINE_ALCOHOL),
    ("Clc1ccncc1", "CCO.C", _AZINE_ALCOHOL),
    ("Clc1ccncc1", "NCCO", _AZINE_ALCOHOL),
    ("N#Cc1cccc(F)c1", "N", _ARYL_AMMONIA),
    ("N#CCc1ccc(F)cc1", "N", _ARYL_AMMONIA),
    ("N#Cc1ccc(F)cc1", "CN", _ARYL_AMMONIA),
    ("N#Cc1ccc(F)cc1", "N.O", _ARYL_AMMONIA),
    ("CC(=O)OC", "NO", _OXIME_CAPTURE),
    ("CCC=O", "CNO", _OXIME_CAPTURE),
    ("CCC=O", "NO.O", _OXIME_CAPTURE),
    ("O=CCC=O", "NO", _OXIME_CAPTURE),
    ("N#CCCC=NO", None, _OXIME_REDUCTION),
    ("CCC=NOC", None, _OXIME_REDUCTION),
])
def test_donor_and_competition_scope(substrate, partner, name):
    assert not octk.reaction_outcomes(substrate, name, partner)["outcomes"]


def test_activated_sites_use_labelled_partner_without_assigning_preference():
    r = octk.reaction_outcomes("N#Cc1ccc(F)cc1F", _ARYL_AMMONIA, "[15NH3]")
    assert not r["major_outcomes"]
    assert set(r["outcomes"]) == {(Chem.CanonSmiles(s),) for s in (
        "N#Cc1ccc([15NH2])cc1F", "N#Cc1ccc(F)cc1[15NH2]")}
    r = octk.reaction_outcomes("Clc1ccncc1", _AZINE_ALCOHOL, "[13CH3][18OH]")
    assert r["outcomes"] == [("[13CH3][18O]c1ccncc1",)]


def test_oxime_atom_origins_and_hydrogen_workup():
    result = octk.reaction_outcomes("CC(C)=[18O]", _OXIME_CAPTURE, "[15NH2][17OH]")
    assert result["outcomes"] == [("CC(C)=[15N][17OH]", "[18OH2]")]
    assert octk.reaction_outcomes(result["outcomes"][0][0], _OXIME_REDUCTION)["outcomes"] == [
        ("CC(C)[15NH2]", "[17OH2]")]
    kwargs = dict(max_steps=2, max_nodes=30, carbon_stock=True, forward_depth=0, show=False)
    route = octk.plan_retrosynthesis("CC(C)[15NH2]", ["CC(C)=O", "[15NH2]O"], **kwargs)
    assert list(route["steps"].reaction) == [_OXIME_CAPTURE, _OXIME_REDUCTION]
    assert not octk.plan_retrosynthesis("CC(C)[15NH2]", ["CC(C)=O", "NO"], **kwargs)["found"]


@pytest.mark.parametrize("search", ["guided", "hybrid"])
def test_ordered_acyl_substitutions_require_both_feeds(search):
    options = dict(max_steps=2, max_nodes=30, forward_depth=1, carbon_stock=True,
                   stock_only=True, first_match=True, search=search, show=False)
    stock = ["COC(=O)CCC(=O)Cl", "CN", "CCN"]
    target = "CCNC(=O)CCC(=O)NC"
    plan = octk.plan_retrosynthesis(target, stock, **options)
    first, last = plan["steps"].itertuples()
    assert [first.reaction, last.reaction] == ["acid chloride aminolysis", "ester aminolysis"]
    assert first.forward_product in last.inputs and plan["routes"].iloc[0].outside_stock == 0
    assert not octk.plan_retrosynthesis(target, stock[:-1], **options)["found"]
    assert not octk.plan_retrosynthesis(target, stock, exclude=[first.reaction], **options)["found"]


@pytest.mark.parametrize("substrate,reaction", [
    ("COC(=O)CCC#N", "LiAlH4 ester reduction"),
    ("CCOC(=O)CCC(=O)NC", "LiAlH4 ester reduction"),
    ("O=C(O)CCC#N", "carboxylic acid reduction"),
    ("O=C(O)CCC(=O)O", "carboxylic acid reduction"),
    ("O=C(O)c1ccc(CBr)cc1", "carboxylic acid reduction"),
    ("CCOC(=O)CCCI", "LiAlH4 ester reduction"),
    ("Clc1cc(F)ccc1", "Friedel-Crafts methylation"),
    ("Brc1ccc(Cl)cc1", "Friedel-Crafts ethylation"),
])
def test_no_unsupported_single_site_reduction_or_alkylation(substrate, reaction):
    r = octk.reaction_outcomes(substrate, reaction)
    assert r["blocked"] and not r["outcomes"]


def test_aryl_bromide_is_not_alkyl_and_jones_does_not_spare_an_exposed_primary_oh():
    assert octk.reaction_outcomes("COC(=O)c1ccc(Br)cc1", "LiAlH4 ester reduction")["outcomes"]
    plan = octk.plan_retrosynthesis("OCCCC(=O)O", ["OCCCCO"], max_steps=1,
                                    final_reaction="Jones primary alcohol oxidation",
                                    stock_only=True, show=False)
    assert not plan["found"]


@pytest.mark.parametrize("halide", ["Cl", "I"])
def test_phenol_coupling_uses_exact_stock_handle(halide):
    feed = "[13CH3]C" + halide
    plan = octk.plan_retrosynthesis("[13CH3]COc1ccc(F)cc1", [feed, "Oc1ccc(F)cc1"],
                                    max_steps=1, forward_depth=0, carbon_stock=True,
                                    final_reaction="phenol Williamson synthesis", show=False)
    step, = plan["steps"].itertuples()
    assert feed in step.inputs and ("starting material", feed, 0) in step.route_origins.values()
