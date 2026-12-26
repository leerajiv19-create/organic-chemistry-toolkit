"""Keep disulfide arms, alkene geometry and temporary acetal carbons distinct."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._sulfur_donors import _FAMSO, _METHYLTHIO


def atoms(*smiles):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in smiles
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def plan(target, stock, depth, **options):
    return octk.plan_retrosynthesis(target, stock, max_steps=depth, max_nodes=30,
                                    stock_only=True, carbon_stock=True, first_match=True,
                                    review_competition=True, show=False, **options)


@pytest.mark.parametrize("name,x", list(zip(_METHYLTHIO, ("Br", "I"))))
def test_disulfide_transfers_one_intact_arm(name, x):
    arene = x + "c1ccccc1"
    donor = "[13CH3][34S]SC"
    report = octk.reaction_outcomes(arene, name, donor)
    assert not report["major_outcomes"]
    salt = f"[{x}-].[K+]"
    assert set(report["outcomes"]) == {
        tuple(sorted(("CSO", "[13CH3][34S]c1ccccc1", salt))),
        tuple(sorted(("[13CH3][34S]O", "CSc1ccccc1", salt))),
    }
    for outcome in report["outcomes"]:
        assert atoms(*outcome) == atoms(arene, donor, "[K+].[OH-]")
        assert sum(Chem.GetFormalCharge(Chem.MolFromSmiles(s)) for s in outcome) == 0
    assert len(octk.reaction_outcomes(arene, name, "CSSC")["outcomes"]) == 1


@pytest.mark.parametrize("arene", [
    "Ic1ccccc1", "Clc1ccccc1", "BrCc1ccccc1", "Brc1ccc(I)cc1", "Brc1ccc(Br)cc1",
    "Brc1ccc(O)cc1", "Brc1ccc(C=O)cc1", "Brc1ccc(C(=O)OC)cc1", "Brc1ccncc1",
])
def test_coupling_requires_compatible_single_handle(arene):
    assert not octk.reaction_outcomes(arene, _METHYLTHIO[0], "CSSC")["outcomes"]


@pytest.mark.parametrize("wrong", ["CSC", "CSSCC", "CS", "CSSC.C", "CSCS(C)=O"])
def test_methyl_sulfur_sources_are_not_interchangeable(wrong):
    assert not octk.reaction_outcomes("Brc1ccccc1", _METHYLTHIO[0], wrong)["outcomes"]


@pytest.mark.parametrize("name,x", list(zip(_METHYLTHIO, ("Br", "I"))))
@pytest.mark.parametrize("order", ["guided", "hybrid"])
def test_mask_before_hot_base_then_recover_aldehyde(name, x, order):
    feed = Chem.CanonSmiles(x + "c1ccc(C=O)cc1")
    target = "CSc1ccc(C=O)cc1"
    stock = [feed, "CSSC"]
    first, middle, last = plan(target, stock, 3, search=order)["steps"].itertuples()
    assert [first.reaction, middle.reaction, last.reaction] == [
        "cyclic acetal protection", name, "cyclic acetal deprotection"]
    assert middle.inputs == (first.product, "CSSC")
    assert middle.coproducts == ("CSO", f"[{x}-].[K+]")
    assert last.inputs == (middle.product,)
    assert Counter(v[1] for v in last.route_origins.values()) == {feed: 7, "CSSC": 1}
    assert not plan(target, stock, 1, protection=False, search=order)["found"]


def test_mask_selection_obeys_exclusions_for_the_entire_block():
    target = "CSc1ccc(C=O)cc1"
    stock = ["Brc1ccc(C=O)cc1", "CSSC"]
    alternate = plan(target, stock, 3, exclude=["cyclic acetal protection"])
    assert alternate["steps"].reaction.tolist() == [
        "six-membered acetal protection", _METHYLTHIO[0], "six-membered acetal deprotection"]
    assert not plan(target, stock, 3, protection=False)["found"]
    assert not plan(target, stock, 3, exclude=[_METHYLTHIO[0]])["found"]
    assert not plan(target, stock, 3, exclude=[
        "cyclic acetal deprotection", "six-membered acetal deprotection"])["found"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_condensation_keeps_sulfur_configuration_and_forms_two_geometries(tag):
    aldehyde = "[18O]=Cc1ccccc1"
    donor = f"CS[13CH2][S{tag}](C)=O"
    report = octk.reaction_outcomes(aldehyde, _FAMSO, donor)
    expected = {(f"CS/[13C](=C{direction}c1ccccc1)[S{tag}](C)=O", "[18OH2]")
                for direction in ("/", "\\")}
    assert set(report["product_outcomes"]) == expected
    assert not report["major_outcomes"]
    assert sum(r["replay_only"] for r in report["ranked_outcomes"]) == 1
    for group in expected:
        assert atoms(*group) == atoms(aldehyde, donor)
    mol = Chem.MolFromSmiles(donor)
    reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    assert set(octk.reaction_outcomes(aldehyde, _FAMSO, reversed_mol)["product_outcomes"]) == expected


@pytest.mark.parametrize("aldehyde,donor", [
    ("CCC=O", "CSCS(C)=O"), ("CC(=O)c1ccccc1", "CSCS(C)=O"),
    ("O=Cc1ccc(C=O)cc1", "CSCS(C)=O"), ("O=Cc1ccc(O)cc1", "CSCS(C)=O"),
    ("O=Cc1ccccc1", "CSSC"), ("O=Cc1ccccc1", "CSCS(C)(=O)=O"),
    ("O=Cc1ccccc1", "CSCS(C)=O.O"),
])
def test_condensation_scope(aldehyde, donor):
    assert not octk.reaction_outcomes(aldehyde, _FAMSO, donor)["outcomes"]


@pytest.mark.parametrize("target,count", [
    ("CSC(=Cc1ccccc1)S(C)=O", 2), ("CS/C(=C/c1ccccc1)S(C)=O", 1),
    (r"CS/C(=C\c1ccccc1)S(C)=O", 1),
])
def test_condensation_reverse_and_complete_groups(target, count):
    feeds = ["O=Cc1ccccc1", "CSCS(C)=O"]
    assert any(c["forward_reaction"] == _FAMSO and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(feeds)
               for c in octk.retrosynthesis(target, return_details=True))
    step, = plan(target, feeds, 1)["steps"].itertuples()
    assert step.selectivity == "unranked" and step.alternatives == count
    assert step.coproducts == ("O",) and all("O" in g for g in step.other_products)
    assert Counter(v[1] for v in step.route_origins.values()) == {feeds[0]: 7, feeds[1]: 3}
