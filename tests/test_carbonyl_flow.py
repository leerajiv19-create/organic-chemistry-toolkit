"""Direct carbonyl replay checks against the supplied practice structures."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._carbonyl_flow import _carbonyl_path
from organic_chemistry_toolkit.electron_flow import _inventory, _transfer
from organic_chemistry_toolkit.prediction import predict_reaction


def _rows(s, key, second=None):
    return list(predict_reaction(s, key, second=second)["candidates"].itertuples())


def _run(s, key, row, second=None):
    steps = _carbonyl_path(Chem.MolFromSmiles(s), key, row,
                           Chem.MolFromSmiles(second) if second else None)
    initial = _inventory(steps[0][1])
    previous = steps[0][1]
    for title, before, moves, after in steps:
        assert title and before is previous
        assert _inventory(after) == initial
        replayed = _transfer(before, moves)
        # Geometry is supplied at bond formation; arrows alone must give the graph.
        assert Chem.MolToSmiles(replayed, False) == Chem.MolToSmiles(after, False)
        previous = after
    return steps


def _fragments(state):
    return sorted(Chem.MolToSmiles(Chem.RemoveHs(state)).split("."))


@pytest.mark.parametrize("s,second,expected", [
    ("O=C1CCC1", "C=C[Mg]Br", "C=CC1(O)CCC1"),
    ("O=C(c1ccccc1)c1ccccc1", "Br[Mg]C#Cc1ccccc1", "OC(C#Cc1ccccc1)(c1ccccc1)c1ccccc1"),
])
def test_grignard_carbon_transfer(s, second, expected):
    row, = _rows(s, "Grignard", second)
    addition, workup = _run(s, "Grignard", row, second)
    source, destination, _ = addition[2][0]
    assert [addition[1].GetAtomWithIdx(i).GetSymbol() for i in source] == ["C", "Mg"]
    assert destination == (source[0], 1)
    assert addition[-1].GetAtomWithIdx(0).GetFormalCharge() == -1
    assert _fragments(workup[-1]) == sorted([expected, "O", "[Mg+][Br]"])


def test_lactone_two_methyl_transfers_before_workup():
    s, key, second = "O=C1OCCCC1", "Grignard", "C[Mg]I"
    row, = _rows(s, key, second)
    first, collapse, second_add, quench, final = _run(s, key, row, second)
    assert first[-1].GetBondBetweenAtoms(1, 2)
    assert not collapse[-1].GetBondBetweenAtoms(1, 2)
    assert collapse[-1].GetBondBetweenAtoms(1, 0).GetBondTypeAsDouble() == 2
    assert all(second_add[-1].GetBondBetweenAtoms(1, i) for i in (7, 10))
    assert [second_add[-1].GetAtomWithIdx(i).GetFormalCharge() for i in (0, 2)] == [-1, -1]
    assert [quench[2][0][0], final[2][0][0]] == [0, 2]
    assert _fragments(final[-1]) == sorted(["CC(C)(O)CCCCO", "O", "O", "[Mg+][I]", "[Mg+][I]"])


def test_glycol_oxygen_origins():
    s, key = "O=C1CC(Br)CCC1", "ethylene glycol/H+"
    row, = _rows(s, key)
    steps = _run(s, key, row)
    assert len(steps) == 7
    product = steps[-1][-1]
    assert all(product.GetBondBetweenAtoms(i, 1) for i in (8, 11))
    assert product.GetAtomWithIdx(0).GetTotalNumHs(includeNeighbors=True) == 2
    assert _fragments(product) == ["BrC1CCCC2(C1)OCCO2", "O", "[OH3+]"]


@pytest.mark.parametrize("s", ["CCCC=O", "O=CCCC"])
def test_enamine_iminium_and_both_geometries(s):
    key, second = "secondary amine/H+", "CNC"
    products = set()
    for row in _rows(s, key, second):
        steps = _run(s, key, row, second)
        assert len(steps) == 6
        _, iminium, moves, final = steps[-1]
        assert iminium.GetAtomWithIdx(6).GetFormalCharge() == 1
        assert len(moves) == 3 and moves[-1][1] == 6
        product, water, acid = _fragments(final)
        assert (water, acid) == ("O", "[OH3+]")
        products.add(product)
    assert products == {"CC/C=C/N(C)C", r"CC/C=C\N(C)C"}


def test_hemiacetal_only_new_stereocenter_varies():
    s, key = "C[C@@H](O)CCCC=O", "TsOH (cat)"
    products = set()
    for row in _rows(s, key):
        activate, closure, final = _run(s, key, row)
        assert closure[-1].GetBondBetweenAtoms(6, 2)
        assert closure[-1].GetAtomWithIdx(6).GetChiralTag() == final[-1].GetAtomWithIdx(6).GetChiralTag()
        assert activate[1].GetAtomWithIdx(1).GetChiralTag() == final[-1].GetAtomWithIdx(1).GetChiralTag()
        product, acid = _fragments(final[-1])
        assert acid == "[OH3+]"
        products.add(product)
    assert products == {"C[C@@H]1CCC[C@H](O)O1", "C[C@@H]1CCC[C@@H](O)O1"}
    with pytest.raises(ValueError, match="stereoisomer"):
        _run(s, key, row._replace(products=("C[C@H]1CCC[C@H](O)O1",)))


@pytest.mark.parametrize("s,second", [
    ("O=C1CCC1", None), ("O=C1CCC1", "C=C[Mg]Br.O"), ("O=C1CCC1", "C=CBr"),
    ("O=C1CC(O)C1", "C=C[Mg]Br"), ("O=C1CC(=O)C1", "C=C[Mg]Br"),
    ("O=C1CCC1", "C#CC[Mg]Br"), ("O=C1CCC1", "[13CH2]=C[Mg]Br"),
])
def test_incompatible_grignard(s, second):
    row, = _rows("O=C1CCC1", "Grignard", "C=C[Mg]Br")
    with pytest.raises(ValueError):
        _run(s, "Grignard", row, second)


def test_reject_wrong_site_or_unspecified_enamine():
    s, key, second = "CCCC=O", "secondary amine/H+", "CNC"
    row = _rows(s, key, second)[0]
    with pytest.raises(ValueError, match="sites"):
        _run(s, key, row._replace(sites={**row.sites, 1: (0, 0)}), second)
    with pytest.raises(ValueError, match="explicit"):
        _run(s, key, row._replace(products=("CCC=CN(C)C",)), second)
