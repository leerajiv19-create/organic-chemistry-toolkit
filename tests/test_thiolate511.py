import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners511 as p


@pytest.mark.parametrize("tag,opposite", [("@", "@@"), ("@@", "@"), ("", "")])
@pytest.mark.parametrize("ring", ["c1ccccc1", "c1nc2ccccc2[nH]1"])
def test_secondary_inversion_and_remote_center(tag, opposite, ring):
    feed = f"C[C{tag}H](Br)C[C@H](F)C"
    donor = "[34SH]" + ring
    goal = Chem.CanonSmiles(f"C[C{opposite}H]([34S]{ring})C[C@H](F)C")
    mol = Chem.MolFromSmiles(feed)
    for order in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        result = octk.reaction_outcomes(order, p._SECONDARY, donor)
        assert result["outcomes"] == [tuple(sorted((goal, "Br")))]
        assert not result["major_outcomes"]
    assert any(c["forward_reaction"] == p._SECONDARY and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (feed, donor)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed,donor", [
    ("CC(C)(C)Br", "Sc1ccccc1"), ("CCCBr", "Sc1ccccc1"),
    ("CC(Br)C(C)(C)C", "Sc1ccccc1"), ("CC(Br)CC", "Nc1ccc(S)cc1"),
    ("CC(Br)CC", "Sc1ccc(S)cc1"), ("CC(Br)CC(=O)Cl", "Sc1ccccc1"),
    ("CC(Br)CC", "CCS"), ("CC(Br)CCBr", "Sc1ccccc1"),
])
def test_scope(feed, donor):
    assert not octk.reaction_outcomes(feed, p._SECONDARY, donor)["outcomes"]
