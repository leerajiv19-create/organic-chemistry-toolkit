import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _capture516 as c


@pytest.mark.parametrize("rule,feed,donor,goal", [
    (c._SULFONAMIDE, "Clc1ncccn1", "C[34S](=O)(=O)[15NH2]", "C[34S](=O)(=O)[15NH]c1ncccn1"),
    (c._AMIDE, "Clc1ccccn1", "C[13C](=O)[15NH2]", "C[13C](=O)[15NH]c1ccccn1"),
    (c._THIAZOLE, "Clc1nc(C)cs1", "[15NH2]c1ccncc1", "Cc1csc([15NH]c2ccncc2)n1"),
    (c._QUINOLONE, "CCn1cc(C(=O)O)c(=O)c2ccc(Cl)cc21", "C1CNCC1",
     "CCn1cc(C(=O)O)c(=O)c2ccc(N3CCCC3)cc21"),
])
def test_net_and_inverse(rule, feed, donor, goal):
    goal = Chem.CanonSmiles(goal)
    result = octk.reaction_outcomes(feed, rule, donor)
    assert result["outcomes"] == [tuple(sorted((goal, "Cl")))]
    assert any(row["forward_reaction"] == rule and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (feed, donor)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("rule,donor", [(c._SULFONAMIDE, "CS(=O)(=O)N"), (c._AMIDE, "CC(=O)N")])
def test_activated_positions(rule, donor):
    result = octk.reaction_outcomes("Clc1nccc(Cl)n1", rule, donor)
    assert len(result["outcomes"]) == 2 and not result["major_outcomes"]
    for feed in ("Clc1ccccc1", "Clc1cccnc1", "Clc1ccc(CBr)cn1", "Clc1ccc(N)cn1"):
        assert not octk.reaction_outcomes(feed, rule, donor)["outcomes"]


@pytest.mark.parametrize("rule,feed,donor", [
    (c._THIAZOLE, "Clc1cscn1", "Nc1ccccc1"),
    (c._THIAZOLE, "Clc1nccs1", "NCC"),
    (c._THIAZOLE, "Clc1nccs1", "Nc1ccc(O)cc1"),
    (c._AMIDE, "Clc1ccncc1", "CN(C)C(=O)C"),
    (c._AMIDE, "Clc1ccncc1", "NC(=O)CN"),
    (c._SULFONAMIDE, "Clc1ccncc1", "CS(=O)(=O)NC"),
    (c._QUINOLONE, "CCn1cc(C(=O)O)c(=O)c2cc(Cl)ccc21", "C1CNCC1"),
    (c._QUINOLONE, "ClCCn1cc(C(=O)O)c(=O)c2ccc(Cl)cc21", "C1CNCC1"),
    (c._QUINOLONE, "CCn1cc(C(=O)O)c(=O)c2ccc(Cl)cc21", "CNC1CCNC1"),
])
def test_negative_controls(rule, feed, donor):
    assert not octk.reaction_outcomes(feed, rule, donor)["outcomes"]


def test_unmasked_piperazine_can_react_at_both_nitrogens():
    acid = "CCn1cc(C(=O)O)c(=O)c2ccc(Cl)cc21"
    report = octk.reaction_outcomes(acid, c._QUINOLONE, "C[C@H]1CNCCN1")
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {
        tuple(sorted(("Cl", Chem.CanonSmiles(acid.replace("Cl", arm)))))
        for arm in ("N3C[C@H](C)NCC3", "N3[C@@H](C)CNCC3")}


def test_symmetry_collapses_equivalent_ring_sites():
    report = octk.reaction_outcomes("Clc1ncnc(Cl)c1", c._SULFONAMIDE, "CS(=O)(=O)N")
    assert len(report["outcomes"]) == 1 and not report["major_outcomes"]
