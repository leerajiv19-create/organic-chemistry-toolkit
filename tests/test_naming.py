import pytest
import requests
from rdkit import Chem

from organic_chemistry_toolkit import structure_name


def test_drawing_stereo_and_atom_order():
    mol = Chem.MolFromSmiles("CC[C@H](C)O")
    block = Chem.MolToMolBlock(mol)
    assert structure_name(block) == structure_name(mol)
    assert structure_name(block)["name"] == "(2S)-butan-2-ol"
    assert structure_name("CC[C@@H](C)O")["name"] == "(2R)-butan-2-ol"
    assert structure_name("CCC(C)O")["name"] == "butan-2-ol"
    assert structure_name("C/C=C/C")["name"] == "(2E)-but-2-ene"
    assert structure_name("C/C=C\\C")["name"] == "(2Z)-but-2-ene"
    assert structure_name("O[CH2:4]C")["name"] == "ethanol"


def test_online_requires_exact_structure(monkeypatch):
    records = [{"IUPACName": "opposite", "SMILES": "C[C@H](O)C(=O)O"}]

    class Response:
        status_code = 200

        def raise_for_status(self):
            pass

        def json(self):
            return {"PropertyTable": {"Properties": records}}

    def fetch(url, timeout):
        assert "/inchikey/" in url and timeout > 0
        return Response()

    monkeypatch.setattr(requests, "get", fetch)
    s = "C[C@@H](O)C(=O)O"
    assert structure_name(s, online=True)["name"] is None
    records.append({"IUPACName": "(2R)-2-hydroxypropanoic acid", "SMILES": s, "CID": 61503})
    assert structure_name(s)["name"] is None
    assert structure_name(s, online=True)["cid"] == 61503


def test_unavailable_service_keeps_structure(monkeypatch):
    def unavailable(*args, **kwargs):
        raise requests.Timeout()

    monkeypatch.setattr(requests, "get", unavailable)
    assert structure_name("c1ccncc1", online=True)["name"] == "pyridine"
    info = structure_name("c1cnccn1", online=True)
    assert info["status"] == "PubChem unavailable"
    assert info["formula"] == "C4H4N2" and info["name"] is None
    with pytest.raises(ValueError):
        structure_name("C*")
