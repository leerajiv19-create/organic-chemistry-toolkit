"""Competing pyridone sites, complete ester cleavage and oxidative ring closure."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _diesters488 as esters, _pyridone_transfer as pyr
from organic_chemistry_toolkit._advanced_families import _OXIME_CAPTURE
from organic_chemistry_toolkit._closures474 import _ARYL_THIOUREA
from organic_chemistry_toolkit.route_planner import _step


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


@pytest.mark.parametrize("ring,targets", [
    ("Nc1ccc(=O)[nH]c1", ("Cn1cc(N)ccc1=O", "COc1ccc(N)cn1", "CNc1ccc(=O)[nH]c1")),
    ("Nc1cc(=O)cc[nH]1", ("Cn1ccc(=O)cc1N", "COc1ccnc(N)c1", "CNc1cc(=O)cc[nH]1")),
])
def test_reciprocal_amino_competition(ring, targets):
    names = pyr._HALIDES["I"][:2] if ring.startswith("Nc1ccc") else pyr._HALIDES["I"][2:]
    groups = [group(s, "I") for s in targets[:2]] + [group(targets[2])]
    for name, target, selected in zip((*names, "amine alkylation"), targets, groups):
        step = _step(("CI", ring), name, Chem.CanonSmiles(target), "compare")
        assert step["selectivity"] == "unranked"
        assert set(step["other_products"]) == set(groups) - {selected}


@pytest.mark.parametrize("tail", ["Cl", "Br", "I"])
def test_four_pyridone_exact_donor_label_and_remote_stereo(tail):
    ring = "[18O]=c1cc[15nH]cc1"
    chain = "C[C@H](F)[13CH2]"
    for name, suffix in zip(pyr._HALIDES[tail][2:], ("[15n]1ccc(=[18O])cc1", "[18O]c1cc[15n]cc1")):
        donor = chain + tail
        target = chain + suffix
        assert octk.reaction_outcomes(donor, name, ring)["outcomes"] == [group(target, tail)]
        assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
                   and tuple(sorted(cut["precursors"])) == group(donor, ring)
                   for cut in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("donor,ring", [
    ("CC(C)Br", "O=c1cc[nH]cc1"), ("NCCBr", "O=c1cc[nH]cc1"),
    ("CBr", "Oc1ccncc1"), ("CBr", "O=c1cc[nH]c(=O)[nH]1"),
    ("CBr", "O=c1cc[nH]c(N)c1N"), ("CBr", "O=c1cc[nH]cc1-c1ccncc1"),
])
def test_no_overbroad_pyridone_capture(donor, ring):
    for name in pyr._HALIDES["Br"]:
        assert not octk.reaction_outcomes(donor, name, ring)["outcomes"]


@pytest.mark.parametrize("name,forward,reverse,note,feeds,expected", list(esters._families()))
def test_both_ester_arms_leave_in_one_operation(name, forward, reverse, note, feeds, expected):
    assert octk.reaction_outcomes(feeds[0], name)["outcomes"] == [group(*expected)]
    plan = octk.plan_retrosynthesis(expected[0], list(feeds), stock_only=True, carbon_stock=True,
        final_reaction=name, max_steps=1, max_nodes=30, first_match=True, show=False)
    step, = plan["steps"].itertuples()
    assert tuple(sorted(step.coproducts)) == group(*expected[1:])
    assert {item[1] for item in step.route_origins.values()} == {Chem.CanonSmiles(feeds[0])}


def test_mixed_diester_labels_and_asymmetric_reverse():
    feed = "C[18O]C(=O)C[C@H](C)C(=O)OCC"
    goal = "OC(=O)C[C@H](C)C(=O)O"
    name = esters._STEPS[1]
    assert octk.reaction_outcomes(feed, name)["outcomes"] == [group(goal, "C[18OH]", "CCO")]
    assert {r["precursors"][0] for r in octk.retrosynthesis(goal, return_details=True)
            if r["forward_reaction"] == name and r["forward_status"] == "exact_match"} == {
        Chem.CanonSmiles(s) for s in ("COC(=O)C[C@H](C)C(=O)OCC", "CCOC(=O)C[C@H](C)C(=O)OC")}


@pytest.mark.parametrize("feed", ["COC(=O)CC(=O)OC", "COC(=O)CCC(=O)OC(C)C",
    "COC(=O)CCC(=O)O", "COC(=O)CC(C(=O)OC)CC(=O)OC", "COC(=[18O])CCC(=O)OC"])
def test_diester_exclusions(feed):
    for name in esters._STEPS:
        assert not octk.reaction_outcomes(feed, name)["outcomes"]


def test_ester_and_aldoxime():
    r = octk.reaction_outcomes("COC(=O)c1ccc(C=[18O])cc1", _OXIME_CAPTURE, "[15NH2]O")
    assert r["outcomes"] == [group("COC(=O)c1ccc(C=[15N]O)cc1", "[18OH2]")]
    for feed in ("CCOC(=O)CC(C)=O", "CCOC(=O)CC=O", "O=CCC=O", "O=Cc1ccc(C(=O)Oc2ccccc2)cc1"):
        assert not octk.reaction_outcomes(feed, _OXIME_CAPTURE, "NO")["outcomes"]


def test_ortho_alternatives_and_retained_sulfur():
    feed = "N[13C](=[34S])[15NH]c1cc(C)ccc1"
    r = octk.reaction_outcomes(feed, _ARYL_THIOUREA)
    assert not r["major_outcomes"]
    assert set(r["outcomes"]) == {group("N[13c]1[15n]c2cc(C)ccc2[34s]1"),
                                  group("N[13c]1[15n]c2cccc(C)c2[34s]1")}
    for target, in r["outcomes"]:
        assert any(cut["forward_reaction"] == _ARYL_THIOUREA and cut["precursors"] == group(feed)
                   for cut in octk.retrosynthesis(target, return_details=True))
    for blocked in ("NC(=S)Nc1c(C)cccc1C", "CNC(=S)Nc1ccccc1", "NC(=S)Nc1cccc(S)c1"):
        assert not octk.reaction_outcomes(blocked, _ARYL_THIOUREA)["outcomes"]
