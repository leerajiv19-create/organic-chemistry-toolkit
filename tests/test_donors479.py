"""Independent donor and competition controls for stock-constrained synthesis."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _benzylic479 as b, _donors479 as d, _substitution479 as sn
from organic_chemistry_toolkit import _pyrazoles479 as py


def plan(target, stock, limit):
    return octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
        strict_stereo=True, max_steps=limit, max_nodes=30, forward_depth=1,
        review_competition=True, first_match=True, show=False)


@pytest.mark.parametrize("x,rule", list(zip(("Br", "I"), b._FORMYL)))
def test_formyl_carbon_survives_reduction_and_bromination(x, rule):
    stock = ["COc1ccc(" + x + ")cc1", "CN(C)[13CH]=O", "BrC(Br)(Br)Br"]
    target = "COc1ccc([13CH2]Br)cc1"
    steps = plan(target, stock, 3)["steps"]
    assert steps.reaction.tolist() == [rule, "NaBH4 aldehyde reduction", b._APPEL]
    assert Counter(v[1] for v in steps.iloc[-1].route_origins.values()) == {
        Chem.CanonSmiles(stock[0]): 7, Chem.CanonSmiles(stock[1]): 1}
    assert not plan(target, [stock[0], "CN(C)C=O", stock[2]], 3)["found"]


def test_appel_fragment_balance():
    actual = octk.reaction_outcomes("CC[18OH]", b._APPEL, "[81Br][13C](Br)(Br)Br")
    oxide = "[18O]=P(c1ccccc1)(c1ccccc1)c1ccccc1"
    assert set(actual["outcomes"]) == {("Br[13CH](Br)Br", "CC[81Br]", oxide),
                                       ("Br[13CH](Br)[81Br]", "CCBr", oxide)}


def test_benzylic_capture():
    stock = ["CCC(O)c1ccc(F)cc1", "O=S(Cl)Cl", "N1CCNCC1"]
    goal = "CCC(c1ccc(F)cc1)N1CCNCC1"
    steps = plan(goal, stock, 2)["steps"]
    assert steps.reaction.tolist() == [b._CHLORIDE, b._CAPTURE[0]]
    assert steps.iloc[0].coproducts == ("Cl", "O=S=O")
    assert len(steps.iloc[1].route_origins) == 13
    assert not plan("CC[C@H](c1ccc(F)cc1)N1CCNCC1", stock, 2)["found"]


def test_remote_benzylic_stereo_survives():
    r = octk.reaction_outcomes("CC[C@H](C)c1ccc(C(O)C)cc1", b._CHLORIDE, "O=S(Cl)Cl")
    target = Chem.CanonSmiles("CC[C@H](C)c1ccc(C(Cl)C)cc1")
    assert r["outcomes"] == [tuple(sorted((target, "Cl", "O=S=O")))]


@pytest.mark.parametrize("name,x", [(d._BROMO, "Br"), (d._CHLORO, "Cl")])
def test_halogen_transfer_and_competing_sites(name, x):
    result = octk.reaction_outcomes("Cn1cncc1", name, "O=C1CCC(=O)N1" + x)
    assert set(result["outcomes"]) == {
        tuple(sorted([Chem.CanonSmiles(s), "O=C1CCC(=O)N1"]))
        for s in ("Cn1cnc(" + x + ")c1", "Cn1cncc1" + x)}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("name,x", list(zip(d._ETHER, ("Cl", "Br"))))
def test_haloacetate_preserves_oxygen(name, x):
    feeds = ["C[C@H](F)C[18OH]", x + "[13CH2]C(=O)O"]
    goal = "C[C@H](F)C[18O][13CH2]C(=O)O"
    step, = plan(goal, feeds, 1)["steps"].itertuples()
    assert step.reaction == name and step.coproducts == (x,)
    assert not plan(goal, feeds[:1], 1)["found"]


@pytest.mark.parametrize("name,feed,target", [
    (d._RELEASE, "Cc1ccc2n(S(=O)(=O)c3ccccc3)ccc2c1", "Cc1ccc2[nH]ccc2c1"),
    (sn._SEVEN, "[18OH]CCN(CC)Cc1cccnc1Cl", "[18O]1CCN(CC)Cc2cccnc21"),
])
def test_single_feed(name, feed, target):
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               for c in octk.retrosynthesis(target, return_details=True))
    assert plan(target, [feed], 1)["steps"].reaction.tolist() == [name]


def test_diarylamine_spectator():
    r = octk.reaction_outcomes("CC(=O)C(CC)C(C)=O", py._C4, "NNc1ccc(Nc2ccccc2)cc1")
    assert r["outcomes"] == [tuple(sorted(("CCc1c(C)nn(-c2ccc(Nc3ccccc3)cc2)c1C", "O", "O")))]


@pytest.mark.parametrize("name,feeds", [
    (b._FORMYL[0], ["Oc1ccc(Br)cc1", "CN(C)C=O"]),
    (b._FORMYL[0], ["Brc1ccc(Br)cc1", "CN(C)C=O"]),
    (b._FORMYL[1], ["Ic1ccc(C#N)cc1", "CN(C)C=O"]),
    (b._CHLORIDE, ["C[C@H](O)c1ccccc1", "O=S(Cl)Cl"]),
    (b._CHLORIDE, ["CC(C)(O)c1ccccc1", "O=S(Cl)Cl"]),
    (b._CAPTURE[0], ["C[C@@H](Cl)c1ccccc1", "N1CCNCC1"]),
    (b._CAPTURE[1], ["CC(Br)CC", "N1CCNCC1"]),
    (b._APPEL, ["CC(O)C", "BrC(Br)(Br)Br"]),
    (b._APPEL, ["OCCO", "BrC(Br)(Br)Br"]),
    (d._BROMO, ["c1ccncc1", "O=C1CCC(=O)N1Br"]),
    (d._CHLORO, ["Cn1cccc1", "O=C1CCC(=O)N1Br"]),
    (d._ETHER[0], ["NCCO", "ClCC(=O)O"]),
    (d._ETHER[0], ["CCO", "ClCC(=O)OC"]),
    (d._RELEASE, ["O=S(=O)(NCC)c1ccccc1"]),
    (sn._SEVEN, ["OCCN(C)Cc1ccncc1Cl"]),
])
def test_exclusions(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]


def test_competition_at_other_end_of_carbonyl_partner():
    from organic_chemistry_toolkit.route_planner import _cautions

    rx = "secondary amine reductive amination"
    assert "self-condensation" in " ".join(_cautions(rx, ("NCCC(C)=O", "CNC")))
    assert "self-condensation" not in " ".join(_cautions(rx, ("CC(=O)NCCC(C)=O", "CNC")))
    assert "displace chloride" in " ".join(_cautions(rx, ("O=Cc1cccc2nc(Cl)oc12", "CCNC")))
    assert "displace chloride" not in " ".join(_cautions(rx, ("O=Cc1ccc(Cl)cc1", "CCNC")))
    assert "hydrolysis" in " ".join(_cautions("DIBAL-H nitrile reduction", ("N#Cc1cccc2nc(Cl)oc12",)))
