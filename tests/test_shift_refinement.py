"""Synthetic V2 backoff coefficients; no measured shifts or fitted files."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_c_nmr, predict_h_nmr
from organic_chemistry_toolkit._shift_v2 import _backoff_keys, _contexts, _refine_v2


def _model(tmp_path, kind, terms, *, primary=None, pairs=None):
    estimates = {"H": {}, "C": {}, "P": pairs or {}, "backoff": {kind: terms}}
    estimates[kind] = primary or {}
    path = tmp_path / "synthetic.json"
    path.write_text(json.dumps(dict(format="octk-morgan-2", estimates=estimates)), encoding="utf8")
    return path


def test_path_multiplicity_and_support(tmp_path):
    from organic_chemistry_toolkit._shift_v2 import _path_features
    mol = Chem.MolFromSmiles("CC(C)C")
    contexts = _contexts(mol)
    keys = dict(_path_features(mol, contexts))[0]
    assert len(keys) == 2 and keys[0] == keys[1]
    path = _model(tmp_path, "C", {}, primary={"1:" + contexts[0][0]: [20, 40]})
    data = json.loads(path.read_text())
    data["estimates"]["paths"] = {"C": {keys[0]: [.5, 18]}}
    path.write_text(json.dumps(data))
    frame = _refine_v2(mol, predict_c_nmr(mol), path)
    row = frame[frame.method.str.endswith("+ paths")].iloc[0]
    assert row.ppm == 21 and row.support == 18


def test_pooled_shell_specificity_and_precedence(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    detailed, simple = _backoff_keys(mol.GetAtomWithIdx(1))
    first = _contexts(mol)[0][0]
    methyl = next(_backoff_keys(mol.GetAtomWithIdx(0)))
    path = _model(tmp_path, "C", {simple: [61, 40], detailed: [58, 12], methyl: [22, 80]},
                  primary={"1:" + first: [18, 10], "D2O:" + first: [1, 8]})
    table = predict_c_nmr(mol)
    adjusted = _refine_v2(mol, table, path, "D2O")
    assert adjusted.ppm.tolist() == [58, 19]
    assert adjusted.support.tolist() == [12, 8]
    assert adjusted.method.tolist() == ["local v2 pooled shell", "local v2 r1 + D2O"]
    assert _refine_v2(mol, table, path).ppm.tolist() == [58, 18]


def test_coarse_ch2_preserves_integrals_exchange_and_fallback(tmp_path):
    mol = Chem.MolFromSmiles("C[C@H](O)CCO")
    _, simple = _backoff_keys(mol.GetAtomWithIdx(4))
    path = _model(tmp_path, "H", {simple: [3.5, 15]}, pairs={"chain:*": [.2, 11]})
    table = predict_h_nmr(mol)
    result = _refine_v2(mol, table, path, "CDCl3")
    pair = result[result.atoms.map(lambda ids: 4 in ids)]
    assert pair.ppm.tolist() == pytest.approx([3.6, 3.4])
    assert pair.support.tolist() == [11, 11]
    assert result.H.sum() == table.H.sum()
    assert result[result.method == "rule"].ppm.tolist() == table[
        table.atoms.map(lambda ids: 4 not in ids)].ppm.tolist()
