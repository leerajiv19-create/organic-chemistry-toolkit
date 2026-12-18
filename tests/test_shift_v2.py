"""Small synthetic coefficients test inference without distributing measurements."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_c_nmr, predict_h_nmr
from organic_chemistry_toolkit._shift_v2 import _contexts, _pair_sites, _refine_v2


def _write(tmp_path, **estimates):
    path = tmp_path / "model.json"
    data = dict(format="octk-morgan-2", estimates={"H": {}, "C": {}, "P": {}, **estimates})
    path.write_text(json.dumps(data), encoding="utf8")
    return path


def test_solvent_residual_applies_only_when_supported(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    table = predict_c_nmr(mol)
    first, _, _, _, second, *_ = _contexts(mol)[1]
    path = _write(tmp_path, C={"1:" + first: [60, 100], "2:" + second: [-2, 25],
                               "DMSO-d6:" + first: [1, 8]})
    for text in ("", "D2O", "Unknown", "DMSO-D6 + CDCl3"):
        pooled = _refine_v2(mol, table, path, text)
        assert pooled.ppm.tolist() == [58, 30]
        assert pooled.support.tolist() == [25, 0]
    adjusted = _refine_v2(mol, table, path, "DMSO-D6, C2D6SO\\")
    assert adjusted.ppm.tolist() == [59, 30]
    assert adjusted.support.tolist() == [8, 0]
    assert "DMSO-d6" in adjusted.method.iloc[0]
    assert table.ppm.tolist() == [70, 30]


@pytest.mark.parametrize("smiles,sites", [
    ("C=C", []), ("C=C(C)C", []), ("C=CC", [0]),
    ("CCC", []), ("CC(O)CCO", []), ("C[C@H](O)CCO", [3, 4]),
    ("C[C@@H]1CCCO1", [2, 3, 4]),
])
def test_pair_screen(smiles, sites):
    assert list(_pair_sites(Chem.MolFromSmiles(smiles))) == sites


@pytest.mark.parametrize("site", [3, 4])
def test_pair_preserves_integral_and_center_without_assigning_couplings(tmp_path, site):
    mol = Chem.MolFromSmiles("C[C@H](O)CCO")
    table = predict_h_nmr(mol)
    first = _contexts(mol)[site][0]
    path = _write(tmp_path, H={"1:" + first: [3.7, 30]}, P={"chain:" + first: [.2, 9]})
    result = _refine_v2(mol, table, path)
    pair = result[result.atoms.map(lambda ids: site in ids)]
    assert pair.ppm.tolist() == pytest.approx([3.8, 3.6])
    assert pair.H.tolist() == [1, 1]
    assert pair.splitting.tolist() == ["m", "m"]
    assert result.H.sum() == table.H.sum()
    assert result[result.splitting == "exchange"].method.tolist() == ["rule", "rule"]


def test_wrong_model_version(tmp_path):
    path = tmp_path / "old.json"
    path.write_text('{"format":"octk-morgan-1"}', encoding="utf8")
    mol = Chem.MolFromSmiles("CO")
    with pytest.raises(ValueError, match="v190"):
        _refine_v2(mol, predict_h_nmr(mol), path)
