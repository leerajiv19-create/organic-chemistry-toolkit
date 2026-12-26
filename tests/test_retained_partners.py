"""Stock similarity may reorder proposals; it cannot complete a route."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._frontier import _priority_function, _retained_partner


@pytest.mark.parametrize("product,feed,retained", [
    ("CCN(C)C", "CNC", True),
    ("CCN(C)C", "CCN", False),  # two new bonds
    ("CCOC", "CO", True),
    ("CCOC", "[13CH3]O", False),
    ("CC[18O]C", "CO", False),
    ("CCSCC", "CCS", True),
    ("CCSCC", "CC[S-]", False),
    ("CC(C)CO", "CCO", False),  # C substitution, not O
    ("CCN1CCCC1", "NCCCC", False),  # ring closure plus substitution
    ("CCO[C@H](F)C", "O[C@H](F)C", True),
    ("CCO[C@H](F)C", "O[C@@H](F)C", False),
    ("CCn1cncn1", "c1nc[nH]n1", True),
])
def test_single_attachment_preserves_stock_identity(product, feed, retained):
    mol = Chem.MolFromSmiles(product)
    for candidate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert _retained_partner(candidate, Chem.MolFromSmiles(feed)) is retained


def test_matching_fragments_need_an_actual_one_step_stock_edge():
    stock = {"CNC", "CCCBr"}
    pending = {"CCCN(C)C"}
    def score(feed, remaining=2):
        incoming = {"CCCO": [((feed,), "halide to alcohol")]}
        return _priority_function("guided", stock, incoming, max_steps=remaining)([], pending)
    assert score("CCCBr") < score("CCCCl")
    assert score("CCCBr", 1) == score("CCCCl", 1)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_stock_imide_route_releases_temporary_carbons(mode):
    stock = ["Cc1ccccn1", "O=C1NC(=O)c2ccccc21", "O=Cc1cccc(F)c1"]
    result = octk.plan_retrosynthesis(
        "NC(Cc1ccccn1)c1cccc(F)c1", stock, search=mode, max_steps=4, max_nodes=30,
        first_match=True, forward_depth=1, carbon_stock=True, review_competition=True, show=False)
    first, middle, final = result["steps"].itertuples()
    assert set(first.inputs) == {stock[0], stock[2]}
    assert set(middle.inputs) == {first.product, stock[1]}
    assert final.inputs == (middle.product,)
    assert final.reaction == "phthalimide hydrazinolysis"
    assert {v[1] for v in final.route_origins.values()} == {stock[0], stock[2]}


@pytest.mark.parametrize("before,after", [("@", "@@"), ("@@", "@")])
def test_specified_amine_requires_the_opposite_alcohol_arrangement(before, after):
    # The heteroatom comes first in each drawing and the C neighbors
    # retain their order. Compare spatial arrangement rather than CIP.
    tail = "(Cc1ccccn1)c1cccc(F)c1"
    target = f"N[C{after}H]" + tail
    for tag in (before, after, ""):
        alcohol = f"O[C{tag}H]" + tail
        result = octk.plan_retrosynthesis(
            target, [alcohol, "O=C1NC(=O)c2ccccc21"], search="hybrid", max_steps=2,
            max_nodes=30, first_match=True, carbon_stock=True, show=False)
        assert bool(result["found"]) == (tag == before)
        if result["found"]:
            assert result["steps"].iloc[-1]["forward_product"] == Chem.CanonSmiles(target)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_more_depth_keeps_the_epoxide_path_available(mode):
    stock = ["CCC(=O)c1ccc(F)cc1", "c1nc[nH]n1", "CI", "[CH2-][S+](C)C"]
    for depth in (3, 4):
        result = octk.plan_retrosynthesis(
            "CCC(OC)(Cn1cncn1)c1ccc(F)cc1", stock, search=mode, max_steps=depth, max_nodes=30,
            first_match=True, forward_depth=1, carbon_stock=True, review_competition=True, show=False)
        first, middle, final = result["steps"].itertuples()
        assert stock[-1] in first.inputs
        assert first.product in middle.inputs and middle.product in final.inputs
        assert middle.alternatives and middle.selectivity == "unranked"
        assert {v[1] for v in final.route_origins.values()} == set(stock)
