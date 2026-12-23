import json

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._overlay import _positions
from organic_chemistry_toolkit._shift_v2 import _contexts, _exchange_keys, _neighborhoods


def test_solvent_estimates_are_site_specific():
    smiles = "Oc1ccc(O)c(C=O)c1"
    cd = octk.predict_h_nmr(smiles, solvent="CDCl3").set_index("atoms")
    dm = octk.predict_h_nmr(smiles, solvent="(CD3)2SO").set_index("atoms")
    assert dm.at[(0,), "ppm"] > cd.at[(0,), "ppm"]
    # One OH can form a six-membered internal hydrogen bond.
    assert dm.at[(5,), "method"] == cd.at[(5,), "method"] == "rule"
    assert dm.at[(7,), "ppm"] == cd.at[(7,), "ppm"]
    assert dm.solvent.unique().tolist() == ["DMSO-d6"]
    assert octk.predict_h_nmr(smiles, solvent="DMSO‑d₆").set_index("atoms").equals(dm)
    with pytest.raises(ValueError, match="solvent"):
        octk.predict_h_nmr(smiles, solvent="CDCl3 + D2O")


@pytest.mark.parametrize("medium", ["D2O", "CD3OD"])
def test_exchange_risk_preserves_structural_counts(medium):
    table = octk.predict_h_nmr("NCCO", solvent=medium)
    assert table.H.sum() == 7
    assert table[table.exchange_risk].H.sum() == 3
    assert table[~table.exchange_risk].H.sum() == 4


def test_local_proton_model_and_fallback(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    key = _exchange_keys(mol, "CDCl3")[2][0]
    first = _contexts(mol)[1][0]
    path = tmp_path / "local.json"
    path.write_text(json.dumps(dict(format="octk-morgan-2", estimates={
        "H": {"1:" + first: [3.6, 57]}, "P": {}, "exchange": {key: [1.75, 11]}})))
    table = octk.predict_h_nmr(mol, solvent="CDCl3", shift_model=path,
                               couplings=[(0, 1, 7), (1, 2, 5)])
    assert table.ppm.tolist() == pytest.approx([3.6, 1.75, 1.3])
    assert table.support.tolist() == [57, 11, 0]
    assert table.splitting.tolist() == ["qd", "t", "t"]
    other = octk.predict_h_nmr(mol, solvent="DMSO-d6", shift_model=path)
    assert other.method.iloc[0] == "rule + DMSO-d6"
    assert _positions(mol, "1H", path, solvent="CDCl3").position.tolist() == table.ppm.tolist()
    assert _positions(mol, "1H", solvent="DMSO-d6").position.iloc[0] == other.ppm.iloc[0]


def test_neighbor_adjustment_moves_both_faces_and_survives_renumbering(tmp_path):
    mol = Chem.MolFromSmiles("C[C@H](O)CCO")
    first = _contexts(mol)[3][0]
    keys = dict(_neighborhoods(mol, "D2O"))[3]
    key = next(k for k in keys if k.startswith("D2O"))
    path = tmp_path / "neighbors.json"
    model = {"H": {"1:" + first: [1.6, 39]}, "P": {"chain:" + first: [0.2, 20]},
             "neighborhoods": {key: [0.15, 16]}}
    path.write_text(json.dumps(dict(format="octk-morgan-2", estimates=model)))
    for structure, site in [(mol, 3), (Chem.RenumberAtoms(mol, [3, 4, 5, 2, 1, 0]), 0)]:
        table = octk.predict_h_nmr(structure, solvent="D2O", shift_model=path)
        rows = [r for r in table.itertuples() if site in r.atoms]
        assert sum(r.H for r in rows) == 2
        assert all(r.ppm == pytest.approx(1.75) and r.support == 16 for r in rows)
        overlay = _positions(structure, "1H", path, solvent="D2O")
        assert [r.position for r in overlay.itertuples() if site in r.atoms] == pytest.approx([1.85, 1.65])
