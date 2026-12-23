"""Direct checks of net surface paths against the practice references."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import reaction_outcomes
from organic_chemistry_toolkit._practice_reactions import _reaction_library
from organic_chemistry_toolkit._surface_flow import _surface_path
from organic_chemistry_toolkit.prediction import predict_reaction


@pytest.mark.parametrize("start,expected", [
    (r"CC/C([2H])=C([2H])\C", {"[2H][C@H](CC)[C@@H]([2H])C", "[2H][C@@H](CC)[C@H]([2H])C"}),
    ("CC/C([2H])=C([2H])/C", {"[2H][C@H](CC)[C@H]([2H])C", "[2H][C@@H](CC)[C@@H]([2H])C"}),
    (r"C/C([2H])=C([2H])\C", {"[2H][C@H](C)[C@@H]([2H])C"}),
])
def test_syn_addition_to_deuterated_alkenes(start, expected):
    expected = {(Chem.CanonSmiles(s),) for s in expected}
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 5, randomSeed=82):
        guided = reaction_outcomes(drawing, "alkene hydrogenation", enumerate_faces=True)
        assert set(guided["outcomes"]) == expected
        result = predict_reaction(drawing, "H2 / Pt", enumerate_faces=True)
        assert set(result["candidates"].products) == expected
        assert len(result["surface_paths"]) == len(expected)
        assert all(a["isotopes"] == "pass" for a in result["audit"]["independent"])
        assert not result["favored_groups"]


def test_unspecified_deuterated_alkene_does_not_fix_syn_pair():
    start = "CCC([2H])=C([2H])C"
    assert not predict_reaction(start, "H2, Pt")["surface_paths"]
    assert reaction_outcomes(start, "alkene hydrogenation", enumerate_faces=True)["outcomes"] == [
        ("[2H]C(C)C([2H])CC",)]


def test_practice_hydrogenations():
    questions = [q for q in _reaction_library() if q.reagent in {"H2/Pd-C", "H2/Pt-C"}]
    assert len(questions) == 4
    for q in questions:
        m = Chem.MolFromSmiles(q.substrate)
        rows = predict_reaction(q.substrate, q.reagent)["candidates"]
        assert {p for products in rows.products for p in products} == set(map(Chem.CanonSmiles, q.answers))
        for row in rows.itertuples():
            steps = _surface_path(m, row)
            assert 3 <= len(steps) <= 4
            text = " ".join(steps)
            assert "surface" in text and "syn" in text and "H2" in text
            assert all(f"C[{i}]" in text for _, i in row.sites.values())
        assert Chem.MolToSmiles(m) == Chem.CanonSmiles(q.substrate)


def _row(smiles):
    return next(predict_reaction(smiles, "H2/Pd-C")["candidates"].itertuples())


def test_syn_depends_on_starting_geometry():
    e = "CC/C(C)=C(C)/CC"
    z = "CC/C(C)=C(C)\\CC"
    row = _row(e)
    meso = row._replace(products=("CC[C@H](C)[C@H](C)CC",))
    assert _surface_path(Chem.MolFromSmiles(z), meso)
    with pytest.raises(ValueError, match="syn"):
        _surface_path(Chem.MolFromSmiles(e), meso)
    with pytest.raises(ValueError, match="syn"):
        _surface_path(Chem.MolFromSmiles(z), row)
    unknown = row._replace(products=("CCC(C)C(C)CC",))
    with pytest.raises(ValueError, match="geometry"):
        _surface_path(Chem.MolFromSmiles("CCC(C)=C(C)CC"), unknown)


def test_remote_stereo_and_balance():
    smiles = "C=C[C@H](F)Cl"
    m = Chem.MolFromSmiles(smiles)
    row = _row(smiles)
    assert _surface_path(m, row)
    for wrong in ("CC[C@@H](F)Cl", "CCC(F)Cl", smiles, "[2H]CC[C@H](F)Cl", "C("):
        with pytest.raises(ValueError):
            _surface_path(m, row._replace(products=(wrong,)))


@pytest.mark.parametrize("sites", [
    {}, {1: (0, 0), 2: (1, 1)}, {1: (0, 1), 2: (0, 2)}, {1: (0, 0), 2: (0, 8)},
])
def test_reject_wrong_map(sites):
    with pytest.raises(ValueError):
        _surface_path(Chem.MolFromSmiles("C=CC"), _row("C=CC")._replace(sites=sites))
