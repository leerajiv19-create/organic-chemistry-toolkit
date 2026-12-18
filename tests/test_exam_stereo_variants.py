"""Check mapped stereo independently of pathway ranking and dashboard text."""

from itertools import product

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._exam_stereo import _exam_variants
from organic_chemistry_toolkit.planning import _reaction_outcomes

_RADICAL = "anti-Markovnikov HBr addition"
_E2 = "dehydrohalogenation"


@pytest.mark.parametrize("substrate,allowed,forbidden", [
    ("C[C@H](Br)[C@H](C)CC", "C/C=C(/C)CC", r"C/C=C(\C)CC"),
    ("C[C@H](Br)[C@@H](C)CC", r"C/C=C(\C)CC", "C/C=C(/C)CC"),
    ("C[C@H]1[C@H](Br)CCCC1", "C[C@H]1C=CCCC1", "CC1=CCCCC1"),
])
def test_anti_constraint_survives_exact_route_search(substrate, allowed, forbidden):
    template = kit.reaction_outcomes(substrate, _E2)
    forward = kit.predict_reaction(substrate, "NaOEt", temperature=80)
    assert set(template["outcomes"]) == set(forward["candidates"].query("mechanism == 'E2'").products)
    for target, possible in [(allowed, True), (forbidden, False)]:
        plan = kit.plan_retrosynthesis(target, [substrate], stock_only=True, max_steps=1,
                                       max_nodes=30, forward_depth=1, show=False)
        assert bool(plan["found"]) == possible
    if "1" not in substrate:
        assert "anti alignment" in template["stereochemistry"]
        solvolysis = kit.predict_reaction(substrate, "MeOH")
        assert ("CC=C(C)CC",) in set(solvolysis["candidates"].query("mechanism == 'E1'").products)


def _variants(smiles, key="KOtBu", rx=_E2):
    mol = Chem.MolFromSmiles(smiles)
    rows = _reaction_outcomes(mol, rx, explain=True, apply_anti=False)["ranked_outcomes"]
    assert rows
    variants = []
    for row in rows:
        variants.extend(_exam_variants(mol, key, rx, row["products"], row["why"]["changes"]))
    return variants


def test_stepwise_addition_includes_both_mirror_pairs():
    expected = {Chem.CanonSmiles(f"C[C{a}H]1[C{b}H](Br)CCCC1") for a, b in product(("@", "@@"), repeat=2)}
    actual = _variants("CC1=CCCCC1", "HBr/ROOR", _RADICAL)
    assert len(actual) == len(expected) == 4
    assert set(actual) == expected


def test_only_alkene_centers_vary():
    actual = _variants("CC1=CC[C@H](C)CC1", "HBr/ROOR", _RADICAL)
    fixed = {Chem.CanonSmiles(f"C[C{a}H]1[C{b}H](Br)C[C@H](C)CC1")
             for a, b in product(("@", "@@"), repeat=2)}
    assert len(actual) == 4
    assert set(actual) == fixed
    unknown = _variants("CC1=CCC(C)CC1", "HBr/ROOR", _RADICAL)
    assert len(unknown) == 4
    assert all(s.count("[C@") == 2 for s in unknown)


@pytest.mark.parametrize("smiles", ["C1=CCCCC1", "CC=CCC", "CC1=CCOCC1", "CC1=CCC=C1"])
def test_no_new_center_or_outside_simple_cycloalkene_scope(smiles):
    assert _variants(smiles, "HBr/ROOR", _RADICAL) == []


@pytest.mark.parametrize("beta,alpha,geometry", [
    ("@@", "@@", "E"), ("@", "@", "E"), ("@", "@@", "Z"), ("@@", "@", "Z"),
])
def test_anti_e2_mirror_and_single_epimers(beta, alpha, geometry):
    smiles = f"C[C{beta}H](F)[C{alpha}H](Br)c1ccccc1"
    expected = "F/C(C)=C/c1ccccc1" if geometry == "E" else "F/C(C)=C\\c1ccccc1"
    for root in (0, 2, 4, 5):
        reordered = Chem.MolToSmiles(Chem.MolFromSmiles(smiles), rootedAtAtom=root, canonical=False)
        assert _variants(reordered) == [Chem.CanonSmiles(expected)]


def test_anti_e2_tracks_neighbors_not_cip_or_halogen_identity():
    # The group in the old F position is now methyl; ethyl outranks it.
    assert _variants("CC[C@@H](C)[C@@H](Cl)c1ccccc1", "NaOEt") == [
        Chem.CanonSmiles("C/C(CC)=C/c1ccccc1")
    ]
    assert _variants("C[C@@H](F)[C@@H](OS(=O)(=O)C)c1ccccc1", "NaOtBu", "sulfonate elimination") == [
        Chem.CanonSmiles("F/C(C)=C/c1ccccc1")
    ]


@pytest.mark.parametrize("smiles,key", [
    ("CC(F)[C@@H](Br)c1ccccc1", "KOtBu"),
    ("C[C@@H](F)C(Br)c1ccccc1", "KOtBu"),
    ("CC[C@@H](Br)c1ccccc1", "KOtBu"),
    ("C[C@@H](F)[C@@H](Br)c1ccccc1", "MeOH"),
    ("C[C@@H]1[C@@H](Br)CCCC1", "KOtBu"),
])
def test_no_anti_transfer_for_ambiguous_or_non_acyclic_e2(smiles, key):
    assert _variants(smiles, key) == []
