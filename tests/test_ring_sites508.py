"""Keep remote centers; allow secondary alcohol capture without inverting its carbon."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _nitrogen469 as n, _site_closures as s


@pytest.mark.parametrize("tag", ["@", "@@", ""])
@pytest.mark.parametrize("name,leaving", tuple(zip(s._MORPHOLINONES, ("Cl", "Br", "I"))))
def test_secondary_alcohol_configuration_survives_closure(tag, name, leaving):
    # Keep neighbor order at the oxygen-bearing carbon (aryl, O, tether).
    feed = f"Fc1ccccc1[C{tag}H]([18OH])CN([C@H](C)CC)C(=O)C{leaving}"
    # The ring digit occupies the second neighbor slot, so close to O.
    target = Chem.CanonSmiles(f"Fc1ccccc1[C{tag}H]1CN([C@H](C)CC)C(=O)C[18O]1")
    mol = Chem.MolFromSmiles(feed)
    for partner in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        out = octk.reaction_outcomes(partner, name)
        assert out["outcomes"] == [tuple(sorted((target, leaving)))]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and c["precursors"] == (Chem.CanonSmiles(feed),)
               for c in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("side", ["C", "Nc1ccc(F)cc1-", "C[C@H](F)"])
def test_indoline_no_invented_face(side):
    source = side + "[13c]1cc2ccccc2[nH]1"
    product = Chem.CanonSmiles(side + "[13CH]1Cc2ccccc2N1")
    result = octk.reaction_outcomes(source, n._C2)
    assert result["outcomes"] == [(product,)]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("side", ["NCC", "O=C", "C=C", "NC(=O)OC(C)(C)CO", "N#CC"])
def test_reduction_scope(side):
    assert not octk.reaction_outcomes(side + "c1cc2ccccc2[nH]1", n._C2)["outcomes"]
