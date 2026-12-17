import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import reaction_outcomes
from organic_chemistry_toolkit._bromoether_stereo import _variants


FIVE = "5-membered bromoetherification"
SIX = "6-membered bromoetherification"


def _from_template(substrate, rx):
    row, = reaction_outcomes(substrate, rx, explain=True)["ranked_outcomes"]
    return _variants(rx, row["products"], row["why"]["changes"])


@pytest.mark.parametrize("substrate,rx,expected,formula", [
    ("C=CCCCO", FIVE, {"BrC[C@H]1CCCO1", "BrC[C@@H]1CCCO1"}, "C5H9BrO"),
    ("OCCCCC=C", SIX, {"BrC[C@H]1CCCCO1", "BrC[C@@H]1CCCCO1"}, "C6H11BrO"),
])
def test_terminal_closure(substrate, rx, expected, formula):
    products = _from_template(substrate, rx)
    assert products == sorted(expected)
    mols = [Chem.MolFromSmiles(s) for s in products]
    assert {CalcMolFormula(m) for m in mols} == {formula}
    assert {tuple(c for _, c in Chem.FindMolChiralCenters(m)) for m in mols} == {("R",), ("S",)}


def test_internal_alkene_and_external_capture_are_outside_scope():
    assert _from_template("OCCC=C(C)C", "5-membered endo bromoetherification") == []
    assert _variants("bromination", ("OCCCC(Br)CBr",), {}) == []


def _trace(order=range(6)):
    # Product order Br-C-C1-C-C-C-O1; map through the substrate, not SMILES positions.
    return {"template_sites": {1: (0, 5), 2: (0, 1), 7: (0, 0)},
            "product_origins": [[None, *((0, i) for i in order)]]}


def test_only_mapped_center_changes():
    # Synthetic substituted tether: real templates require unsubstituted methylenes.
    suffix = "1C[C@H](C)C(C)O1"
    trace = _trace([0, 1, 2, 3, 6, 4, 7, 5])
    products = _variants(FIVE, ("BrCC" + suffix,), trace)
    assert products == sorted(Chem.CanonSmiles(s + suffix) for s in ("BrC[C@H]", "BrC[C@@H]"))


@pytest.mark.parametrize("product", [
    "BrC[C@H]1CCCO1", "BrC[C@@H]1CCCO1", "BrC(C)C1CCCO1", "BrCC1CCCCO1", "ClCC1CCCO1",
])
def test_no_overwrite_or_unsupported_closure(product):
    trace = _trace(range(Chem.MolFromSmiles(product).GetNumAtoms() - 1))
    assert _variants(FIVE, (product,), trace) == []


def test_mismatched_atom_origins():
    trace = _trace()
    trace["template_sites"][2] = (0, 3)
    assert _variants(FIVE, ("BrCC1CCCO1",), trace) == []
