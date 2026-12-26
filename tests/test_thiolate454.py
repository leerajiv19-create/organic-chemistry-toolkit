"""Charged sulfur stock, halide accounting and competing SNAr sites."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aryl_thiol453, _thiolate454 as routes


def _group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def _products(aryl, donor):
    groups = set()
    for name in routes._STEPS:
        result = octk.reaction_outcomes(aryl, name, donor, explain=True)
        assert not result["major_outcomes"]
        groups.update(result["outcomes"])
    return groups


@pytest.mark.parametrize("ring", ["c1ccccc1C#N", "c1ccc(C#N)cc1",
                                  "c1ccccc1[N+](=O)[O-]", "c1ccc([N+](=O)[O-])cc1"])
def test_aryl_thiolate_both_directions(ring):
    donor = "Cc1ccc([S-])cc1"
    product = "Cc2ccc(S" + ring + ")cc2"
    for x, (_, _, reverse, *_) in zip(("F", "Cl", "Br"), routes._families()):
        assert _products(x + ring, donor) == {_group(product, f"[{x}-]")}
        rule = ReactionFromSmarts(reverse)
        assert rule.Validate() == (0, 0)
        pair, = rule.RunReactants((Chem.MolFromSmiles(product),))
        for mol in pair:
            Chem.SanitizeMol(mol)
        assert tuple(map(Chem.MolToSmiles, pair)) == tuple(map(Chem.CanonSmiles, (x + ring, donor)))


def test_isotopic_leaving_group_and_donor():
    assert _products("[81Br][13c]1ccc(C#N)cc1", "C[C@H](F)[34S-]") == {
        _group("C[C@H](F)[34S][13c]1ccc(C#N)cc1", "[81Br-]")}


@pytest.mark.parametrize("x,index", [("F", 0), ("Cl", 1), ("Br", 2)])
def test_stock_identity(x, index):
    aryl = x + "c1ccc(C#N)cc1"
    for donor, family in (("CC[S-]", routes), ("CCS", _aryl_thiol453)):
        plan = octk.plan_retrosynthesis("CCSc1ccc(C#N)cc1", [aryl, donor], max_steps=1,
                                        stock_only=True, carbon_stock=True, first_match=True,
                                        review_competition=True, show=False)
        step, = plan["steps"].itertuples()
        assert step.reaction == family._STEPS[index]
        assert {ref[1] for ref in step.route_origins.values()} == set(_group(aryl, donor))


def test_unranked_sites_and_meta_spectator():
    assert _products("N#Cc1c(F)c(Br)c(F)cc1", "C[S-]") == {
        _group("N#Cc1c(SC)c(Br)c(F)cc1", "[F-]"),
        _group("N#Cc1c(F)c(Br)c(SC)cc1", "[F-]")}


@pytest.mark.parametrize("donor", ["CCS", "[SH-]", "CC(=O)[S-]", "C[S-].[Na+]", "C[S-].CC",
                                   "[S-]CC[S-]", "SCC[S-]", "NCC[S-]", "BrCC[S-]",
                                   "[O-]CC[S-]", "OC(=O)CC[S-]", "[S-]c1cc(F)ccc1C#N"])
def test_excluded_donor(donor):
    assert not _products("Fc1ccc(C#N)cc1", donor)


@pytest.mark.parametrize("aryl", ["Fc1ccccc1", "Fc1cc(C#N)ccc1", "Fc1ccc(CC#N)cc1",
                                  "Ic1ccc(C#N)cc1", "Clc1ccc(C#N)cc1.O", "N#Cc1c(Br)cc(F)cc1",
                                  "N#Cc1cc([S-])c(F)cc1", "N#Cc1cc(C(=O)Cl)c(F)cc1"])
def test_excluded_electrophile(aryl):
    assert not _products(aryl, "CC[S-]")
