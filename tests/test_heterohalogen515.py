import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _heterohalogen515 as h


@pytest.mark.parametrize("name,x", tuple(zip(h._STEPS, ("Cl", "Br", "I"))))
@pytest.mark.parametrize("feed,products", [
    ("Nc1ccccn1", ("Nc1c(X)cccn1", "Nc1ccc(X)cn1")),
    ("COc1ncccn1", ("COc1ncc(X)cn1",)),
    ("c1ccoc1", ("Xc1ccco1", "Xc1ccoc1")),
    ("Cn1ccccc1=O", ("Cn1cc(X)ccc1=O", "Cn1cccc(X)c1=O")),
])
def test_ring_sites(name, x, feed, products):
    donor = "O=C1CCC(=O)[15N]1" + x
    result = octk.reaction_outcomes(feed, name, donor)
    residue = Chem.CanonSmiles("O=C1CCC(=O)[15NH]1")
    assert set(result["outcomes"]) == {
        tuple(sorted((Chem.CanonSmiles(s.replace("X", x)), residue))) for s in products}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("feed", ["c1ccncc1", "Nc1cccnc1", "Nc1ccccc1", "c1ccsc1",
                                  "C=Cc1ccco1", "O=Cc1ccco1", "NCCc1ccco1"])
def test_exclusions(feed):
    assert not octk.reaction_outcomes(feed, h._STEPS[1], "O=C1CCC(=O)N1Br")["outcomes"]


def test_isotope_and_exact_donor():
    goal = Chem.CanonSmiles("Nc1ccc([81Br])cn1")
    donor = "O=C1CCC(=O)N1[81Br]"
    assert any(c["forward_reaction"] == h._STEPS[1] and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, ("Nc1ccccn1", donor)))
               for c in octk.retrosynthesis(goal, return_details=True))
    assert not octk.reaction_outcomes("Nc1ccccn1", h._STEPS[1], "BrBr")["outcomes"]
