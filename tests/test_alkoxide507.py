import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._partners468 import _ALKOXIDE


@pytest.mark.parametrize("tag,opposite", [("@", "@@"), ("@@", "@"), ("", "")])
def test_inverted_alpha_site_and_unchanged_remote_site(tag, opposite):
    ester = f"C[C{tag}H](Br)C(=O)OCC"
    donor = "[18OH]C[C@H](F)C"
    expected = Chem.CanonSmiles(f"C[C{opposite}H]([18O]C[C@H](F)C)C(=O)OCC")
    mol = Chem.MolFromSmiles(ester)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        out = octk.reaction_outcomes(feed, _ALKOXIDE, donor)
        assert out["outcomes"] == [tuple(sorted((expected, "Br")))]
        assert not out["major_outcomes"]
    assert any(c["forward_reaction"] == _ALKOXIDE and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (ester, donor)))
               for c in octk.retrosynthesis(expected, return_details=True))


@pytest.mark.parametrize("donor", ["OC(C)C", "Oc1ccccc1", "OCCO", "NCCO", "ClCCO", "OCC=O"])
def test_alkoxide_scope(donor):
    assert not octk.reaction_outcomes("CC(Br)C(=O)OC", _ALKOXIDE, donor)["outcomes"]
