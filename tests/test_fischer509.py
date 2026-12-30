import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk


def test_both_alpha_sites_and_both_ortho_sites_are_retained():
    aryl = "N[15NH]c1cccc(F)c1"
    ketone = "CC(=O)[13CH2][18O]c1ccccc1"
    products = {
        Chem.CanonSmiles(prefix + suffix)
        for prefix in ("Cc1[13c]([18O]c3ccccc3)", "c3ccccc3[18O][13CH2]c1c")
        for suffix in ("c2c(F)cccc2[15nH]1", "c2ccc(F)cc2[15nH]1")
    }
    report = octk.reaction_outcomes(aryl, "Fischer indole synthesis", ketone)
    assert not report["major_outcomes"] and len(products) == 4
    assert set(report["outcomes"]) == {tuple(sorted((s, "N", "O"))) for s in products}
    for product in products:
        assert any(c["forward_reaction"] == "Fischer indole synthesis"
                   and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == set(map(Chem.CanonSmiles, (aryl, ketone)))
                   for c in octk.retrosynthesis(product, return_details=True))


@pytest.mark.parametrize("side", ["O", "OC", "N", "Cl", "SC"])
def test_other_heteroatoms_are_not_aryloxy(side):
    assert not octk.reaction_outcomes("NNc1ccccc1", "Fischer indole synthesis",
                                      "O=C(c1ccccc1)C" + side)["outcomes"]
