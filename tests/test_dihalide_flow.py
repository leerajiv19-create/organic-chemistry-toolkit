"""Direct checks of halonium formation and stereospecific opening."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._dihalide_flow import _dihalide_path
from organic_chemistry_toolkit._practice_reactions import _reaction_library
from organic_chemistry_toolkit.electron_flow import _inventory
from organic_chemistry_toolkit.prediction import predict_reaction


def _rows(substrate, key="Br2", solvent=""):
    return list(predict_reaction(substrate, key, solvent)["candidates"].itertuples())


def test_five_practice_dibrominations():
    questions = [q for q in _reaction_library() if q.reagent == "Br2" and q.solvent != "MeOH"]
    assert len(questions) == 5
    for q in questions:
        m = Chem.MolFromSmiles(q.substrate)
        x = m.GetNumAtoms()
        products = []
        for row in _rows(q.substrate, q.reagent, q.solvent):
            first, second = _dihalide_path(m, q.reagent, row)
            _, start, close, bridge = first
            _, intermediate, opening, product = second
            assert intermediate is bridge
            assert (len(close), len(opening)) == (3, 2)
            assert _inventory(start) == _inventory(bridge) == _inventory(product)
            assert Chem.GetFormalCharge(bridge) == 0
            assert bridge.GetAtomWithIdx(x).GetFormalCharge() == 1
            assert bridge.GetAtomWithIdx(x + 1).GetFormalCharge() == -1
            a, b = row.sites[1][1], row.sites[2][1]
            assert {n.GetIdx() for n in bridge.GetAtomWithIdx(x).GetNeighbors()} == {a, b}
            assert bridge.GetBondBetweenAtoms(a, b).GetBondType() == Chem.BondType.SINGLE
            assert product.GetBondBetweenAtoms(a, x + 1) and product.GetBondBetweenAtoms(b, x)
            assert all(not atom.GetFormalCharge() for atom in product.GetAtoms())
            products.append(Chem.MolToSmiles(product))
        assert sorted(products) == sorted(map(Chem.CanonSmiles, q.answers))


@pytest.mark.parametrize("key", ["Br2", "Cl2"])
def test_trans_butene_meso_and_cis_enantiomers(key):
    for substrate, expected in [("C/C=C/C", {("R", "S")}),
                                (r"C/C=C\C", {("R", "R"), ("S", "S")})]:
        configurations = set()
        for row in _rows(substrate, key):
            steps = _dihalide_path(Chem.MolFromSmiles(substrate), key, row)
            product = steps[-1][-1]
            assert [a.GetSymbol() for a in product.GetAtoms()][-2:] == [key[:-1]] * 2
            configurations.add(tuple(sorted(label for _, label in Chem.FindMolChiralCenters(product))))
        assert configurations == expected


def test_wrong_geometry_or_missing_geometry_cannot_authorize_stereo():
    row = _rows("C/C=C/C")[0]
    for substrate in (r"C/C=C\C", "CC=CC"):
        with pytest.raises(ValueError, match="Anti opening"):
            _dihalide_path(Chem.MolFromSmiles(substrate), "Br2", row)
    unspecified = _rows("CC=CC")[0]
    product = _dihalide_path(Chem.MolFromSmiles("CC=CC"), "Br2", unspecified)[-1][-1]
    assert Chem.FindMolChiralCenters(product, includeUnassigned=True) == [(1, "?"), (2, "?")]


def test_remote_stereo_cannot_be_replaced_with_candidate_tags():
    row = _rows("F[C@H](Cl)CC=C")[0]
    with pytest.raises(ValueError, match="Anti opening"):
        _dihalide_path(Chem.MolFromSmiles("F[C@@H](Cl)CC=C"), "Br2", row)


def test_wrong_reagent_capture_and_nonalkene_sites():
    m = Chem.MolFromSmiles("C=CC")
    row = _rows("C=CC")[0]
    with pytest.raises(ValueError, match="addition"):
        _dihalide_path(m, "Cl2", row)
    with pytest.raises(ValueError, match="addition"):
        _dihalide_path(m, "Br2", _rows("C=CC", solvent="water")[0])
    with pytest.raises(ValueError, match="C=C"):
        _dihalide_path(m, "Br2", row._replace(sites={1: (0, 1), 2: (0, 2)}))
