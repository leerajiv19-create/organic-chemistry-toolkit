"""Chemistry Steps near misses: distinguish a corrected route from the frozen operation."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes, retrosynthesis


def _stock(target, *inputs, **options):
    return plan_retrosynthesis(target, list(inputs), show=False, max_steps=1,
                               forward_depth=0, carbon_stock=True, **options)


@pytest.mark.parametrize("aldehyde,diol,target", [
    ("CC1=CCC(C=O)C(C)(c2ccccc2)C1", "OCCCO", "CC1=CCC(C2OCCCO2)C(C)(c2ccccc2)C1"),
    ("CC=O", "OCCO", "CC1OCCO1"),
    ("CCC=O", "OCCCO", "CCC1OCCCO1"),
])
def test_acetal_carbons_require_actual_glycol(aldehyde, diol, target):
    step = _stock(target, aldehyde, diol)["steps"].iloc[0]
    assert step.check == "exact_match"
    assert step.inputs[1] == diol
    assert sum(ref[1] == diol for ref in step.route_origins.values()) == diol.count("C")
    wrong = "OCCO" if diol == "OCCCO" else "OCCCO"
    assert not _stock(target, aldehyde, wrong)["found"]
    assert not _stock(target, aldehyde, diol, protection=False)["found"]


def test_implicit_reagents_do_not_change_identity():
    mask = reaction_outcomes("CCC=O", "cyclic acetal protection")
    assert mask["outcomes"] == [("CCC1OCCO1",)]
    assert "1,3-propanediol" in mask["template_scope"]
    acid = "CCCC(=O)O"
    acetate = reaction_outcomes(acid, "carboxylic acid to anhydride")
    assert acetate["outcomes"] == [("CCCC(=O)OC(C)=O",)]
    assert "anhydride condensation" in acetate["template_scope"]
    assert _stock("CCCC(=O)OC(=O)CCC", acid)["steps"].iloc[0].inputs == (acid, acid)


def test_stocked_glycol_replaces_duplicate_implicit_route_only_when_allowed():
    settings = dict(max_steps=1, stock_only=True, show=False)
    target, stock = "CCC1OCCCO1", ["CCC=O", "OCCCO"]
    explicit = "aldehyde protection with 1,3-propanediol"
    assert plan_retrosynthesis(target, stock, **settings)["steps"].reaction.tolist() == [explicit]
    result = plan_retrosynthesis(target, stock, exclude=[explicit], **settings)
    assert result["steps"].reaction.tolist() == ["six-membered acetal protection"]


def test_nitrile_ketone_uses_supplied_metal_halide_and_workup():
    donor = "Cl[Mg]c1ccccc1"
    wrong = reaction_outcomes("CCCC#N", "Grignard addition", donor)
    assert not wrong["outcomes"] and "Grignard nitrile addition" in wrong["template_scope"]
    step = _stock("CCCC(=O)c1ccccc1", "CCCC#N", donor)["steps"].iloc[0]
    assert step.inputs == ("CCCC#N", Chem.MolToSmiles(Chem.MolFromSmiles(donor)))
    assert step.reaction == "Grignard nitrile addition"
    assert "hydrolysis" in step.conditions


@pytest.mark.parametrize("metal,donor", [("Grignard", "C[Mg]Br"), ("organolithium", "C[Li]")])
def test_no_selective_nitrile_addition_past_unprotected_carbonyl(metal, donor):
    name = metal + " nitrile addition"
    blocked = reaction_outcomes("O=CCCC#N", name, donor, explain=True)
    assert not blocked["outcomes"] and "Input 1 contains competing carbonyl." in blocked["blocked_reasons"]
    assert reaction_outcomes("CCC#N", name, donor)["outcomes"] == [("CCC(C)=O",)]


def test_opposite_acetylide_cut_avoids_secondary_halide():
    wrong = reaction_outcomes("CC#C", "acetylide alkylation", "CCC(Br)C")
    assert not wrong["outcomes"] and "E2" in wrong["template_scope"]
    assert not _stock("CCC(C)C#CC", "CC#C", "CCC(Br)C")["found"]
    assert _stock("CCC(C)C#CC", "CCC(C)C#C", "CI")["steps"].iloc[0].inputs[1] == "CI"
    assert _stock("CC#CCCC", "CC#C", "CCCI")["steps"].iloc[0].inputs[1] == "CCCI"


@pytest.mark.parametrize("partner", ["CC(C)(C)CBr", "CC(C)(C)Br", "OCCBr", "BrCC=O", "BrCCN"])
def test_acetylide_avoids_hindered_or_incompatible_electrophile(partner):
    assert not reaction_outcomes("CC#C", "acetylide alkylation", partner)["outcomes"]


def test_alkene_migration_replays_the_sulfonate_with_bulky_base():
    result = plan_retrosynthesis("C=CC(C)C1CCCC1", ["CC=C(C)C1CCCC1"], show=False,
                                 max_steps=3, carbon_stock=True, exclude=["dehydrohalogenation"])
    steps = next(group for _, group in result["steps"].groupby("route")
                 if "alcohol tosylation" in set(group.reaction))
    assert steps.reaction.tolist() == [
        "internal alkene hydroboration", "alcohol tosylation", "sulfonate elimination",
    ]
    assert steps.check.eq("exact_match").all()
    last = steps.iloc[-1]
    assert last.conditions.startswith("KOtBu") and last.selectivity == "favored"
    wrong = reaction_outcomes(last.inputs[0], "dehydrohalogenation")
    assert not wrong["outcomes"] and "sulfonate elimination" in wrong["template_scope"]
    assert not _stock("C/C=C/C", "CC(OS(=O)(=O)C)CC")["found"]


@pytest.mark.parametrize("acid,naphthoic", [
    ("C1C=CCC2C1(C(=O)O)C=Cc1ccccc12", "O=C(O)c1ccc2ccccc2c1"),
    ("C1C=CCC2C1(C(=O)O)c1ccccc1C=C2", "O=C(O)c1cccc2ccccc12"),
])
def test_aromatizing_inverse_is_not_an_ordinary_dienophile(acid, naphthoic):
    cut = next(c for c in retrosynthesis(acid, return_details=True)
               if c["forward_reaction"] == "Diels-Alder")
    assert naphthoic in cut["precursors"] and cut["forward_compatible"] is False
    assert not reaction_outcomes("C=CC=C", "Diels-Alder", naphthoic)["outcomes"]


def test_bridge_detail_is_not_an_exact_stock_match():
    target = "C1C2C(c3ccccc3)C(c3ccccc3)C1C1=C2NCCN1"
    stock = ("C1=C2NCCNC2=CC1", "c1ccccc1C=Cc1ccccc1")
    settings = dict(stock_only=True, max_steps=1, forward_depth=0, show=False)
    assert not plan_retrosynthesis(target, stock, **settings)["found"]
    result = plan_retrosynthesis(target, stock, allow_target_variants=True, **settings)
    assert result["status"] == "target variant"
    assert result["steps"].iloc[0].check == "target_variant"
