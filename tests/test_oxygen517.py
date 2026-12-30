import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _oxygen517 as o, _partners468 as p


@pytest.mark.parametrize("name,tail", [(o._ALLYL, "CC=C"), (o._BENZYL, "Cc1ccccc1")])
def test_carboxylate_capture_with_unprotected_alcohol(name, tail):
    feed = "C[C@@H](O)C(=O)[18OH]"
    goal = Chem.CanonSmiles("C[C@@H](O)C(=O)[18O]" + tail)
    result = octk.reaction_outcomes(feed, name, "Br" + tail)
    assert result["outcomes"] == [tuple(sorted((goal, "Br")))]
    assert not result["major_outcomes"]
    assert any(row["forward_reaction"] == name and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (feed, "Br" + tail)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["NCC(=O)O", "O=C(O)CC(=O)O", "Oc1ccc(C(=O)O)cc1",
                                  "O=C(O)CCCBr", "CC(=O)CC(=O)O", "SCC(=O)O"])
def test_competing_sites(feed):
    for name, tail in ((o._ALLYL, "CC=C"), (o._BENZYL, "Cc1ccccc1")):
        assert not octk.reaction_outcomes(feed, name, "Br" + tail)["outcomes"]


@pytest.mark.parametrize("halide", ["C=CCCl", "CC=CCBr", "CC(Br)C=C", "BrCC#C", "BrCC=CBr"])
def test_only_unsubstituted_allyl_bromide(halide):
    assert not octk.reaction_outcomes("CC(=O)O", o._ALLYL, halide)["outcomes"]


@pytest.mark.parametrize("tag,inverse", [("@", "@@"), ("@@", "@"), ("", "")])
@pytest.mark.parametrize("name,template", [
    (o._CYCLIC, "C[C@H]1C[C{}H]({})CCC1"),
    (p._ETHER, "COC(=O)[C{}H]({})C1CC1"),
])
def test_spatial_inversion(name, template, tag, inverse):
    start = template.format(tag, "Br")
    target = Chem.CanonSmiles(template.format(inverse, "[18O]c2ccccc2"))
    for feed in (start, Chem.CanonSmiles(start)):
        result = octk.reaction_outcomes(feed, name, "[18OH]c1ccccc1")
        assert result["outcomes"] == [tuple(sorted((target, "Br")))]
        assert not result["major_outcomes"]
    assert any(row["forward_reaction"] == name and Chem.CanonSmiles(start) in row["precursors"]
               and row["forward_status"] == "exact_match"
               for row in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("feed", ["BrC1CC1", "BrC1CCC1", "BrC1CCCCC1C", "BrC1CC=CCC1",
                                  "BrC1CCC(O)CC1", "BrC1CC2CCC1C2", "BrC1CCCCC1Br"])
def test_cyclic_exclusions(feed):
    assert not octk.reaction_outcomes(feed, o._CYCLIC, "Oc1ccccc1")["outcomes"]
