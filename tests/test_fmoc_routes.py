"""Retain a supplied Fmoc group until the orthogonal acid protection is complete."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._site_competition import _conflict


MASK = "C(=O)OCC1c2ccccc2-c2ccccc21"
ACID = "O=C(O)CC[C@H](F)CN" + MASK
TARGET = "CC(C)(C)OC(=O)CC[C@H](F)CN"


def plan(target, stock, **opts):
    return octk.plan_retrosynthesis(
        target, stock, max_nodes=30, max_steps=2, first_match=True,
        stock_only=True, carbon_stock=True, review_competition=True, show=False, **opts)


def test_orthogonal_release_and_retained_carbons():
    steps = plan(TARGET, [ACID, "C=C(C)C"])["steps"]
    assert list(steps.reaction) == ["tert-butyl ester formation with isobutene", "Fmoc deprotection"]
    assert steps.iloc[0]["product"] == Chem.CanonSmiles(TARGET + MASK)
    assert steps.iloc[1]["product"] == Chem.CanonSmiles(TARGET)
    assert Counter(v[1] for v in steps.iloc[1]["route_origins"].values()) == {
        Chem.CanonSmiles(ACID): 5, "C=C(C)C": 4}


@pytest.mark.parametrize("acid,donor,exclude", [
    (ACID.replace("@", "@@"), "C=C(C)C", ()),
    (ACID, "CC=C(C)C", ()),
    (ACID, "C=C(C)C", ("Fmoc deprotection",)),
])
def test_release_requires_matching_stock_and_allowed_step(acid, donor, exclude):
    assert not plan(TARGET, [acid, donor], exclude=exclude)["found"]


@pytest.mark.parametrize("atom", ["N", "O"])
def test_do_not_assume_selective_fluorenylmethyl_removal(atom):
    target = "NCCC" + atom + MASK
    precursor = "N(" + MASK + ")CCC" + atom + MASK
    assert not plan(target, [precursor])["found"]


def test_coupling_requires_control_of_second_amine():
    reaction = "aryl halide amination"
    assert _conflict(Chem.MolFromSmiles("NCCNC"), reaction, "NCCN(C)c1ccccc1")
    assert not _conflict(Chem.MolFromSmiles("CC(=O)NCCNC"), reaction, "CC(=O)NCCN(C)c1ccccc1")


@pytest.mark.parametrize("target,condition", [
    ("O=C(O)CCCC(=O)OC(C)(C)C", "mild saponification"),
    ("COC(=O)CCCC(=O)O", "short acid exposure"),
])
def test_mixed_ester_workup_follows_retained_arm(target, condition):
    steps = plan(target, ["COC(=O)CCCC(=O)OC(C)(C)C"])["steps"]
    assert list(steps.reaction) == ["ester hydrolysis"]
    assert condition in str(steps.iloc[0]["cautions"])
