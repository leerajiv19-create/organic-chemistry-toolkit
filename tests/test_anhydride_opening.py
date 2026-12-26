"""Cyclic anhydrides: exact partners, site alternatives and mono-opening limits."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _anhydride_opening as routes
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


S1, S2, SO, G1, G2, GO, P1, P2, PO = routes._STEPS
SUCCINIC = "O=C1CCC(=O)O1"
GLUTARIC = "O=C1CCCC(=O)O1"
PHTHALIC = "O=C1OC(=O)c2ccccc21"


@pytest.mark.parametrize("name,left,right,target", [
    (S1, SUCCINIC, "Nc1ccccc1", "O=C(O)CCC(=O)Nc1ccccc1"),
    (G2, GLUTARIC, "N1CCOCC1", "O=C(O)CCCC(=O)N1CCOCC1"),
    (PO, PHTHALIC, "C[C@H]([18OH])CC", "C[C@H]([18O]C(=O)c1ccccc1C(=O)O)CC"),
    (S2, "O=C1CCC(=O)[18O]1", "C[15NH]CC", "C[15N](CC)C(=O)CCC(=O)[18OH]"),
])
def test_exact_stock_opening(name, left, right, target):
    plan = plan_retrosynthesis(target, [left, right], max_steps=1, forward_depth=0,
                               stock_only=True, carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == name
    assert {origin[1] for origin in step.route_origins.values()} == {
        Chem.CanonSmiles(left), Chem.CanonSmiles(right)}


@pytest.mark.parametrize("name,left,right,products", [
    (SO, "[17O]=[13C]1CCC(=O)[18O]1", "C[16OH]",
     ("C[16O][13C](=[17O])CCC(=O)[18OH]", "C[16O]C(=O)CC[13C](=[17O])[18OH]")),
    (G1, "O=C1[C@H](C)CCC(=O)O1", "C[15NH2]",
     ("C[15NH]C(=O)[C@H](C)CCC(=O)O", "O=C(O)[C@H](C)CCC(=O)[15NH]C")),
    (P2, "O=C1c2cc(F)ccc2C(=O)O1", "CNC",
     ("CN(C)C(=O)c1cc(F)ccc1C(=O)O", "O=C(O)c1cc(F)ccc1C(=O)N(C)C")),
    (GO, GLUTARIC, "CO", ("COC(=O)CCCC(=O)O",)),
    (P1, PHTHALIC, "CN", ("CNC(=O)c1ccccc1C(=O)O",)),
])
def test_all_distinct_acyl_sites_unranked(name, left, right, products):
    result = reaction_outcomes(left, name, right)
    assert sorted(result["outcomes"]) == sorted((Chem.CanonSmiles(p),) for p in products)
    assert not result["major_outcomes"]


@pytest.mark.parametrize("name,left,right", [
    (S1, "O=C1C=CC(=O)O1", "CN"),
    (SO, "CC(=O)OC(=O)C", "CO"),
    (GO, "O=C1CCCCC(=O)O1", "CO"),
    (P1, "O=C1OC(=O)c2cc(N)ccc21", "CN"),
    (SO, "O=C1C(O)CC(=O)O1", "CO"),
    (P2, "O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc21", "CNC"),
    (S1, SUCCINIC, "NCCN"),
    (S1, SUCCINIC, "CC(N)=O"),
    (S2, SUCCINIC, "CN(C)C"),
    (G1, GLUTARIC, "NCCO"),
    (GO, GLUTARIC, "NCCO"),
    (PO, PHTHALIC, "OCCO"),
    (PO, PHTHALIC, "OCCS"),
    (PO, PHTHALIC, "Oc1ccccc1"),
])
def test_outside_scope_or_competing_sites(name, left, right):
    assert not reaction_outcomes(left, name, right)["outcomes"]
