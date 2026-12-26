"""Explicit oxygen inventory, acyl cleavage, and exact two-input replay."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit import _hydrolysis445 as hydrolysis
from organic_chemistry_toolkit.route_planner import _step, reaction_outcomes


def _canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


@pytest.mark.parametrize("group,arm", [("methyl", "[13CH3]"), ("ethyl", "[13CH2]C")])
@pytest.mark.parametrize("medium,donor,wrong", [
    ("hydroxide then acid workup", "[18OH-]", "[18OH2]"),
    ("water", "[18OH2]", "[18OH-]"),
])
def test_exact_oxygen_sources_and_alcohol(group, arm, medium, donor, wrong):
    name = f"{group} ester hydrolysis with {medium}"
    ester = "C[C@H](F)C[13C](=[17O])[16O]" + arm
    acid = "C[C@H](F)C[13C](=[17O])[18OH]"
    pair = ester, donor
    step = _step(pair, name, acid, "explicit hydrolysis")
    assert origins.verify(step, pair, acid)
    assert step["coproducts"] == (_canonical("[16OH]" + arm),)
    assert not _step(pair, name, "C[C@H](F)C[13C](=[17O])[16OH]", "wrong oxygen")
    assert not reaction_outcomes(ester, name, wrong)["outcomes"]
    with pytest.raises(ValueError, match="needs two reactant inputs"):
        reaction_outcomes(ester, name)


def test_reverse_preserves_acid_label_on_required_donor():
    families = tuple(hydrolysis._families())
    assert tuple(row[0] for row in families) == hydrolysis._STEPS
    for name, forward, reverse, _, inputs, products in families:
        assert ReactionFromSmarts(forward).Validate() == (0, 0)
        rx = ReactionFromSmarts(reverse)
        assert rx.Validate() == (0, 0)
        acid = "CCC(=O)[18OH]"
        (row,) = rx.RunReactants((Chem.MolFromSmiles(acid),))
        for mol in row:
            Chem.SanitizeMol(mol)
        pair = tuple(map(Chem.MolToSmiles, row))
        assert pair == (_canonical(inputs[0]), "[18OH-]" if inputs[1] == "[OH-]" else "[18OH2]")
        step = _step(pair, name, acid, "reverse proposal")
        assert origins.verify(step, pair, acid)
        assert step["coproducts"] == (products[1],)


@pytest.mark.parametrize("ester", [
    "CC(=O)OCCC", "CC(=O)OC(C)C", "O=C1OCCC1", "COC(=O)OC", "NC(=O)OCC",
    "COC(=O)CC(=O)OCC", "COC(=O)CC(=O)Cl", "CCOC(=O)CC1CO1",
    "COC(=O)C[C@H]1CO1", "CCOC(=O)[C@H](F)C", "COC(=O)CC(=O)C",
])
def test_competition_and_scope(ester):
    for name, _, _, _, (_, donor), _ in hydrolysis._families():
        assert not reaction_outcomes(ester, name, donor)["outcomes"]


def test_no_hidden_donor_or_salt_stripping():
    for name, _, _, _, (ester, donor), _ in hydrolysis._families():
        for wrong in ("CO", "[O-]", "[OH]", "[OH3+]", donor + ".[Na+]", "[2H]O"):
            assert not reaction_outcomes(ester, name, wrong)["outcomes"]
