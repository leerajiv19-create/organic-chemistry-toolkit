"""A promising acyl disconnection may change queue order, never the stock gate."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._frontier import _ACYL_DONOR, _acyl_meeting, _acyl_splits, _priority_function


def meeting(donor, product, partner):
    arms = {arm for arm, _ in _acyl_splits(donor, _ACYL_DONOR)}
    return _acyl_meeting(product, arms, {Chem.CanonSmiles(partner)})


@pytest.mark.parametrize("donor,product,partner", [
    ("CC(=O)Cl", "CC(=O)Nc1ccccc1", "Nc1ccccc1"),
    ("CC(=O)Br", "CC(=O)n1cccc1", "c1cc[nH]c1"),
    ("CC(=O)OC", "CC(=O)Sc1ccccc1", "Sc1ccccc1"),
    ("CCC(=O)OC(C)=O", "CC(=O)Oc1ccccc1", "Oc1ccccc1"),
    ("CCC(=O)OC(C)=O", "CCC(=O)Oc1ccccc1", "Oc1ccccc1"),
    ("O=C(Cl)c1ccc(F)cc1", "O=C(c1ccccc1)c1ccc(F)cc1", "c1ccccc1"),
    ("O=C(Cl)c1ccccc1", "O=C(c1ccccc1)c1ccc(F)cc1", "Fc1ccccc1"),
    ("C[C@H](F)C(=O)Cl", "C[C@H](F)C(=O)OC", "CO"),
    ("CC(=O)Cl", "CC(=O)OC[C@H](F)C", "OC[C@H](F)C"),
    ("C/C=C/C(=O)Cl", "C/C=C/C(=O)OC", "CO"),
    ("C[13C](=O)Cl", "C[13C](=O)OCC", "CCO"),
])
def test_match_is_independent_of_atom_order(donor, product, partner):
    assert meeting(donor, product, partner)
    mol = Chem.MolFromSmiles(product)
    for index in range(mol.GetNumAtoms()):
        assert meeting(donor, Chem.MolToSmiles(mol, rootedAtAtom=index, canonical=False), partner)


@pytest.mark.parametrize("donor,product,partner", [
    ("CC(=O)O", "CC(=O)OC", "CO"),
    ("CC(=O)OO", "CC(=O)OC", "CO"),
    ("CC(=O)O[Si](C)(C)C", "CC(=O)OC", "CO"),
    ("CC(=O)[O-]", "CC(=O)OC", "CO"),
    ("CC(=O)Cl.O", "CC(=O)OC", "CO"),
    ("O=C1OCCC1", "OCCCC(=O)OC", "CO"),
    ("CCC(=O)Cl", "CC(=O)OC", "CO"),
    ("CC(=O)Cl", "CC(=O)OC.C", "CO"),
    ("CC(=O)Cl", "CC(=O)Oc1ccc(F)cc1", "Oc1ccccc1"),
    ("CC(=O)Cl", "CC(=O)OC[C@H](F)C", "OC[C@@H](F)C"),
    ("CC(=O)Cl", "CC(=O)OC[C@H](F)C", "OCC(F)C"),
    ("C[C@H](F)C(=O)Cl", "C[C@@H](F)C(=O)OC", "CO"),
    ("C/C=C/C(=O)Cl", r"C/C=C\C(=O)OC", "CO"),
    ("C[13C](=O)Cl", "CC(=O)OCC", "CCO"),
    ("CC(=O)Cl", "CC(=O)O[13CH3]", "CO"),
    ("CC(=O)Cl", "CC(=O)OC", "C[O-]"),
])
def test_wrong_arm_or_partner_does_not_qualify(donor, product, partner):
    assert not meeting(donor, product, partner)


def test_two_operations_must_fit_alongside_the_other_pending_leaf():
    stock = {"CC(=O)Cl", "CC#N"}
    ready = {"CCN": [(("CC#N",), "LiAlH4 nitrile reduction")]}
    pending = {"CCNC(C)=O", "CCCl"}
    def rank(steps, incoming):
        return _priority_function("guided", stock, incoming, max_steps=steps)([], pending)
    assert rank(3, ready) < rank(2, ready)
    for other in ("C#N", "CCBr"):
        # A feed outside stock must not qualify even if its carbon count fits.
        assert rank(3, {"CCN": [((other,), "proposal")]}) == rank(2, ready)
    stock.add("C#N")
    deficit = {"CCN": [(("C#N",), "proposal with an implicit carbon")]}
    assert rank(3, deficit) == rank(2, deficit)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_first_structural_route_uses_explicit_carbon_without_requiring_it(mode):
    indole = Chem.CanonSmiles("[nH]1ccc2ccccc21")
    donor = "O=C(OC(=O)C(F)(F)F)C(F)(F)F"
    target = "CCCn1cc(C(=O)NN)c2ccccc21"
    feeds = [indole, "CCCBr", "NN"]

    def run(stock, trace=False):
        return octk.plan_retrosynthesis(
            target, stock, first_match=True, max_steps=4, max_nodes=30, search=mode,
            forward_depth=1, stock_only=True, carbon_stock=trace, review_competition=True, show=False)

    complete = run(feeds + [donor])
    first, transfer, cleavage, last = complete["steps"].itertuples()
    assert set(transfer.inputs) == {first.product, donor}
    assert cleavage.inputs == (transfer.product,) and cleavage.coproducts == ("FC(F)F",)
    assert Counter(v[1] for v in last.route_origins.values()) == {indole: 8, "CCCBr": 3, donor: 1}
    assert complete["routes"].iloc[0].outside_stock == 0
    assert run(feeds)["routes"].iloc[0].outside_stock == 1
    assert not run(feeds, trace=True)["found"]
