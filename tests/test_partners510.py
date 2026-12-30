import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners510 as p


@pytest.mark.parametrize("i,x", [(0, "Br"), (1, "Cl")])
@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_carbamate_ring_preserved(i, x, tag):
    ring = f"O=C1O[C{tag}H](C)C[15NH]1"
    benzyl = x + "[13CH2]c1ccc(Br)cc1"
    goal = Chem.CanonSmiles(f"O=C1O[C{tag}H](C)C[15N]1[13CH2]c1ccc(Br)cc1")
    report = octk.reaction_outcomes(benzyl, p._BENZYL[i], ring)
    assert report["outcomes"] == [tuple(sorted((goal, x)))]
    assert not report["major_outcomes"]
    assert any(c["forward_reaction"] == p._BENZYL[i] and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (benzyl, ring)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("i,x", [(0, "Br"), (1, "Cl")])
def test_two_nitrogens_and_lost_oxygen(i, x):
    feed = "[15NH2]c1nc(C)cs1"
    donor = "C[13C](=[18O])C" + x
    goal = Chem.CanonSmiles("C[13c]1cn2c(C)csc2[15n]1")
    out = octk.reaction_outcomes(feed, p._FUSED[i], donor)
    assert out["outcomes"] == [tuple(sorted((goal, "[18OH2]", x)))]
    assert not out["major_outcomes"]
    assert any(c["forward_reaction"] == p._FUSED[i] and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (feed, donor.replace("[18O]", "O"))))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("name,feed,donor", [
    (p._BENZYL[0], "Brc1ccccc1", "O=C1NCCO1"),
    (p._BENZYL[0], "BrCc1ccccc1", "O=C1NCCN1"),
    (p._BENZYL[0], "BrCc1ccccc1", "O=C1N(C)CCO1"),
    (p._FUSED[0], "Nc1nccs1", "BrCC=O"),
    (p._FUSED[0], "Nc1nccs1", "BrCC(=O)OC"),
    (p._FUSED[0], "Nc1nccs1", "BrCC(=O)N"),
    (p._FUSED[0], "Nc1cncs1", "CC(=O)CBr"),
])
def test_partner_scope(name, feed, donor):
    assert not octk.reaction_outcomes(feed, name, donor)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_ionization_discards_only_the_benzylic_configuration(tag):
    feed = f"C[13C{tag}]([18OH])(c1ccccc1)C[C@H](F)CC"
    goal = Chem.CanonSmiles("C[13CH](c1ccccc1)C[C@H](F)CC")
    out = octk.reaction_outcomes(feed, p._REDUCE)
    assert out["outcomes"] == [tuple(sorted((goal, "[18OH2]")))]
    assert not out["major_outcomes"]


@pytest.mark.parametrize("feed", ["CC(O)c1ccccc1", "CC(C)(O)CC", "CC(C)(O)c1ccc(C=O)cc1",
                                  "CC(C)(O)c1ccc(OC(C)(C)C)cc1", "CC(C)(O)c1ccc(C=C)cc1"])
def test_deoxygenation_scope(feed):
    assert not octk.reaction_outcomes(feed, p._REDUCE)["outcomes"]


def test_secondary_aniline_requires_supported_acyl_activation():
    from organic_chemistry_toolkit.route_planner import _step
    target = Chem.CanonSmiles("CC(=O)N(C)c1ccccc1")
    for arm in ("C", "CC"):
        assert not _step(("CC(=O)O" + arm, "CNc1ccccc1"), "ester aminolysis", target, "control")
    assert _step(("CC(=O)Cl", "CNc1ccccc1"), "acid chloride aminolysis", target, "control")
