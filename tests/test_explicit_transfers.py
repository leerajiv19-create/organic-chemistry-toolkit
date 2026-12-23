"""Transferable stereo, isotope and competing-site checks for explicit donors."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._explicit_transfers import _PEROXY, _FLUORIDE_CN


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_only_distal_oxygen_enters_epoxide(tag):
    feed = f"C=CC[C{tag}H](F)C"
    r = octk.reaction_outcomes(feed, _PEROXY, "CC(=O)[17O][18OH]", enumerate_faces=True, explain=True)
    assert not r["major_outcomes"]
    assert len(r["product_outcomes"]) == 2
    expected = {Chem.CanonSmiles(f"C1[18O][C{face}H]1C[C{tag}H](F)C") for face in ("@", "@@")}
    assert {tuple(sorted((Chem.CanonSmiles("CC(=O)[17OH]"), s))) for s in expected} == set(r["product_outcomes"])


def test_unranked_terminal_alkenes():
    r = octk.reaction_outcomes("C=CCCC(C)=C", _PEROXY, "CCC(=O)OO")
    assert len(r["outcomes"]) == 2 and not r["major_outcomes"]


@pytest.mark.parametrize("bad", ["O=C(O)C", "OO", "COOC(C)=O", "CC(=O)OO.C"])
def test_require_whole_peroxyacid(bad):
    assert not octk.reaction_outcomes("CC=C", _PEROXY, bad)["outcomes"]


@pytest.mark.parametrize("bad", ["C=C", "COC=C", "CC=CC", "C=CCS", "C=CCN", "C=CCC=O"])
def test_unsupported_oxidations(bad):
    assert not octk.reaction_outcomes(bad, _PEROXY, "CC(=O)OO")["outcomes"]


def test_cyanide_attack_is_local_and_retains_isotopes():
    feed = "N#Cc1cc(F)c(F)cc1"
    r = octk.reaction_outcomes(feed, _FLUORIDE_CN, "[K+].[13C-]#[15N]")
    target = Chem.CanonSmiles("N#Cc1cc(F)c([13C]#[15N])cc1")
    assert r["outcomes"] == [tuple(sorted((target, "[F-]")))]
    for bad in ("C#N", "CC#N", "[C-]#N.C", "[Li+].[C-]#N"):
        assert not octk.reaction_outcomes(feed, _FLUORIDE_CN, bad)["outcomes"]


@pytest.mark.parametrize("feed", ["Fc1ccccc1", "Fc1cccc(C#N)c1", "Fc1ccc(CC#N)cc1", "Fc1ccc(C=O)cc1"])
def test_no_unactivated_or_competing_site(feed):
    assert not octk.reaction_outcomes(feed, _FLUORIDE_CN, "[C-]#N")["outcomes"]


def test_cyanide_requires_preparation_and_exact_donor():
    args = dict(stock_only=True, carbon_stock=True, max_nodes=30, forward_depth=1, first_match=True, show=False)
    target = "[15N]#[13C]c1ccncc1"
    stock = ["Fc1ccncc1", "[13CH]#[15N]"]
    assert not octk.plan_retrosynthesis(target, stock, max_steps=1, **args)["found"]
    r = octk.plan_retrosynthesis(target, stock, max_steps=2, **args)
    assert list(r["steps"].reaction) == ["HCN deprotonation", _FLUORIDE_CN]


def test_prepared_alkene_meets_actual_peracid():
    r = octk.plan_retrosynthesis("CCC1CO1", ["C=CCC", "CCC(=O)OO"], max_steps=1, max_nodes=30,
                                 final_reaction=_PEROXY, forward_depth=0, stock_only=True,
                                 carbon_stock=True, show=False)
    step, = r["steps"].itertuples()
    assert step.inputs == ("C=CCC", "CCC(=O)OO")


def test_acetate_preparation_meets_oxidation_without_a_second_mask():
    feeds = ["OCCCCC(O)C", "CC(=O)OC(C)=O"]
    result = octk.plan_retrosynthesis(
        "CC(=O)CCCCOC(C)=O", feeds, max_steps=4, max_nodes=30, forward_depth=1,
        first_match=True, strict_stereo=True, stock_only=True, carbon_stock=True, show=False)
    first, last = result["steps"].itertuples()
    assert first.reaction == "alcohol acetylation with acetic anhydride"
    assert first.alternatives and last.inputs == (first.product,)
    assert last.reaction == "PCC secondary alcohol oxidation"


def test_avoid_acidic_cleavage_before_enamine_cyclization():
    feed = "COc1ccc(C(=O)C=CN(C)C)cc1"
    assert not octk.reaction_outcomes(feed, "aryl methyl ether cleavage")["outcomes"]
    assert octk.reaction_outcomes("COc1ccc(-c2cc[nH]n2)cc1", "aryl methyl ether cleavage")["outcomes"]


def test_deamination_of_prepared_heteroaryls_requires_both_steps():
    feeds = ["CCCS", "Clc1ncccc1N"]
    def plan(steps):
        return octk.plan_retrosynthesis("CCCSc1ccccn1", feeds, max_steps=steps, max_nodes=30,
                                       forward_depth=1, first_match=True, carbon_stock=True,
                                       stock_only=True, show=False)
    assert not plan(2)["found"]
    r = plan(3)
    assert set(r["steps"].reaction) == {"activated chloroazine substitution with a thiol",
                                        "aniline diazotization", "diazonium reduction"}
