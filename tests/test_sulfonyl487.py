"""Both aryl nitrogen cuts share the same explicit sulfonyl chloride."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _sulfonyl487 as rules


def _plan(target, stock, depth=1):
    return octk.plan_retrosynthesis(
        target, stock, stock_only=True, carbon_stock=True, strict_stereo=True,
        first_match=True, forward_depth=0, max_steps=depth, max_nodes=30, show=False,
    )


@pytest.mark.parametrize("substituent", ["c2ccccc2", "C[C@H](F)C"])
def test_same_stock_gives_two_unranked_cuts(substituent):
    donor = "Cc1ccc([34S](=O)(=O)Cl)cc1"
    diamine = f"[15NH2]c1ccc(N{substituent})cc1"
    group = "[34S](=O)(=O)c2ccc(C)cc2"
    targets = tuple(map(Chem.CanonSmiles, (
        f"[15NH]({group})c1ccc(N{substituent})cc1",
        f"[15NH2]c1ccc(N({group}){substituent})cc1",
    )))
    for name, target, other in zip(rules._STEPS, targets, reversed(targets)):
        report = octk.reaction_outcomes(donor, name, diamine, explain=True)
        row, = report["ranked_outcomes"]
        assert set(row["products"]) == {target, "Cl"}
        origins = row["why"]["changes"]["product_origins"]
        assert Counter(ref for product in origins for ref in product) == Counter(
            (slot, atom.GetIdx()) for slot, smiles in enumerate((donor, diamine))
            for atom in Chem.MolFromSmiles(smiles).GetAtoms())
        step, = _plan(target, [donor, diamine])["steps"].itertuples()
        assert step.reaction == name and step.check == "exact_match"
        assert step.selectivity == "unranked"
        rival, = step.other_products
        assert set(rival) == {other, "Cl"}
        assert not _plan(target, [donor.replace("[34S]", "S"), diamine])["found"]


def test_activation_requires_explicit_thionyl_chloride():
    acid = "CS(=O)(=O)O"
    diamine = "Nc1ccc(Nc2ccccc2)cc1"
    target = "CS(=O)(=O)Nc1ccc(Nc2ccccc2)cc1"
    first, second = _plan(target, [acid, "O=S(Cl)Cl", diamine], 2)["steps"].itertuples()
    assert first.reaction == "sulfonic acid activation with thionyl chloride"
    assert second.reaction == rules._STEPS[0] and second.depends_on == (1,)
    assert not _plan(target, [acid, diamine], 2)["found"]


@pytest.mark.parametrize("donor,amine", [
    ("CS(=O)(=O)Cl", "Nc1ccc(N(C)C)cc1"),
    ("CS(=O)(=O)Cl", "Nc1ccc(NC(C)=O)cc1"),
    ("CS(=O)(=O)Cl", "Nc1ccc(NC)c(N)c1"),
    ("CS(=O)(=O)Cl", "Nc1ccc(NC)c(O)c1"),
    ("CS(=O)(=O)Cl", "Nc1ccc(NC)c(CN)c1"),
    ("NCCS(=O)(=O)Cl", "Nc1ccc(NC)cc1"),
    ("ClS(=O)(=O)CS(=O)(=O)Cl", "Nc1ccc(NC)cc1"),
    ("CS(=O)(=O)O", "Nc1ccc(NC)cc1"),
])
def test_outside_scope(donor, amine):
    for name in rules._STEPS:
        assert not octk.reaction_outcomes(donor, name, amine)["outcomes"]
