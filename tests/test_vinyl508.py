import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _vinyl508 as v, _sulfonyl491 as s


@pytest.mark.parametrize("rule,x", tuple(zip(v._STEPS, ("Br", "I"))))
@pytest.mark.parametrize("alkene", ["C/C=C/", "C/C=C\\", "CC=C", "C=C"])
def test_neighbor_replacement_in_both_directions(rule, x, alkene):
    feed = alkene + x
    donor = "[13CH]#C[C@H](F)C"
    target = Chem.CanonSmiles(alkene + "[13C]#C[C@H](F)C")
    mol = Chem.MolFromSmiles(feed)
    for partner in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        out = octk.reaction_outcomes(partner, rule, donor)
        assert out["outcomes"] == [tuple(sorted((target, x)))]
        assert not out["major_outcomes"]
    assert any(c["forward_reaction"] == rule and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (feed, donor)))
               for c in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("feed,donor", [
    ("BrC=CBr", "C#CC"), ("BrC=C", "CC#CC"), ("BrCC=C", "C#CC"),
    ("Brc1ccccc1", "C#CC"), ("BrC=C", "C#Cc1ccc(I)cc1"), ("BrC=C", "C#CC#C")])
def test_wrong_partner_or_competing_handle(feed, donor):
    assert not octk.reaction_outcomes(feed, v._STEPS[0], donor)["outcomes"]


@pytest.mark.parametrize("group,allowed", [
    ("S(=O)(=O)N(C)CC", True), ("S(=O)(=O)N1CCOCC1", True),
    ("S(=O)(=O)NC", False), ("N(C)C", False), ("S(=O)(=O)N1CCNCC1", False)])
def test_sulfonamide_spectator(group, allowed):
    feed = "Oc2ccc(" + group + ")cc2"
    assert Chem.MolFromSmiles(feed) is not None
    out = octk.reaction_outcomes(feed, s._TRIFLATE, s._ANHYDRIDE)
    assert bool(out["outcomes"]) == allowed


def test_sulfonyl_chloride_competes_even_with_an_implicit_reagent():
    feed = "Oc1ccc(S(=O)(=O)Cl)cc1"
    for name, partner in (("phenol triflation", None), (s._TRIFLATE, s._ANHYDRIDE)):
        assert not octk.reaction_outcomes(feed, name, partner)["outcomes"]
