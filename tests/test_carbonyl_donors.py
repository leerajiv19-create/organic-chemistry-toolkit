from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _carbonyl_donors as donors
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory


def _case(start, partner, faces=True):
    m = Chem.MolFromSmiles(start)
    p = Chem.MolFromSmiles(partner) if partner else None
    key = donors._ACETYLIDE if partner else donors._HCN
    rows = donors._predict(m, p, key, "", None, [], faces)
    return m, p, key, rows


@pytest.mark.parametrize("start,partner,products", [
    ("CC=O", "[C-]#Cc1ccccc1", ["C[C@H](O)C#Cc1ccccc1", "C[C@@H](O)C#Cc1ccccc1"]),
    ("O=CC", "c1ccccc1C#[C-]", ["C[C@H](O)C#Cc1ccccc1", "C[C@@H](O)C#Cc1ccccc1"]),
    ("C=O", "[C-]#C", ["OCC#C"]),
    ("CC(C)=O", "CC#[C-]", ["CC(C)(O)C#CC"]),
    ("O=C1CCCCC1", None, ["OC1(C#N)CCCCC1"]),
    ("CC(=O)CC", None, ["C[C@](O)(C#N)CC", "C[C@@](O)(C#N)CC"]),
    ("CC=O", None, ["C[C@H](O)C#N", "C[C@@H](O)C#N"]),
    ("CC[C@H](C)CC=O", None, ["CC[C@H](C)C[C@H](O)C#N", "CC[C@H](C)C[C@@H](O)C#N"]),
    ("CC[C@@H](C)CC=O", "[C-]#C", ["CC[C@@H](C)C[C@H](O)C#C", "CC[C@@H](C)C[C@@H](O)C#C"]),
    ("CC=O", "[C-]#C[C@H](C)CC", ["C[C@H](O)C#C[C@H](C)CC", "C[C@@H](O)C#C[C@H](C)CC"]),
])
def test_exact_faces_and_balanced_replay(start, partner, products):
    m, p, key, rows = _case(start, partner)
    assert sorted(r["products"][0] for r in rows) == sorted(map(Chem.CanonSmiles, products))
    for data in rows:
        row = SimpleNamespace(**data)
        target, kind, _ = donors._endpoint(m, p, row, key)
        assert (Chem.MolToSmiles(target),) == row.products
        assert kind == row.mechanism
        feed = Chem.MolFromSmiles(row.changes["net_inputs"])
        extras = list(map(Chem.MolFromSmiles, row.changes["coproducts"]))
        assert _inventory([m, feed] + ([p] if partner else [])) == _inventory([target, *extras])
        attack, proton = donors._path(m, p, row, key)
        assert attack[3] is proton[1]
        assert attack[3].GetAtomWithIdx(row.sites[2][1]).GetFormalCharge() == -1
        assert [_electron_check(*step[1:]) for step in (attack, proton)] == ["pass", "pass"]
        residue = "O" if partner else "[C-]#N"
        assert Chem.MolToSmiles(Chem.RemoveHs(proton[3])).split(".").count(residue) == 1
    if partner and len(rows) == 2 and start in {"CC=O", "O=CC"} and "@" not in partner:
        assert "mirror-related" in donors._preference(m, p, key, rows, "", None)
    elif not partner or len(rows) > 1:
        assert donors._preference(m, p, key, rows, "", None) is None


def test_unspecified_face_preserves_remote_center_and_limits_preference():
    m, p, key, rows = _case("CC[C@H](C)CC=O", "CC#[C-]", False)
    assert [r["products"] for r in rows] == [(Chem.CanonSmiles("CC[C@H](C)CC(O)C#CC"),)]
    assert len(donors._path(m, p, SimpleNamespace(**rows[0]), key)) == 2
    assert donors._preference(m, p, key, rows, "", None)
    assert donors._preference(m, p, key, rows, "water", None) is None
    assert donors._predict(m, p, key, "water", None, [], False) == []
    assert donors._predict(m, p, key, "thf", 100, [], False) == []
    assert donors._predict(m, p, donors._HCN, "", None, [], False) == []
    assert donors._predict(m, None, key, "", None, [], False) == []


@pytest.mark.parametrize("start", ["CC(=O)O", "CC(=O)OC", "CC=CC=O", "O=CC=O",
                                   "OC(C)C=O", "O=Cc1ccccc1", "CC=O.O", "[13CH3]C=O",
                                   "CC1CCC(=O)CC1"])
def test_reject_other_electrophiles(start):
    assert not _case(start, None)[3]
    assert not _case(start, "[C-]#C")[3]


@pytest.mark.parametrize("donor", ["C#C", "CC#CC", "[C-]#CO", "[C-]#N", "[C-]#CC#C",
                                   "[C-]#C.[Na+]", "[C-]#C[CH2]", "[C-]#C[CH2-]"])
def test_reject_other_donors(donor):
    assert not _case("CC=O", donor)[3]


@pytest.mark.parametrize("error", ["site", "charge", "face"])
def test_tampered_replay(error):
    m, p, key, rows = _case("CC=O", "[C-]#CC")
    row = SimpleNamespace(**rows[0])
    if error == "site":
        row.sites[3] = (1, 1)
    elif error == "charge":
        row.changes["coproducts"] = ("[OH-]",)
    else:
        row.products = rows[1]["products"]
    with pytest.raises(ValueError, match="endpoint"):
        donors._path(m, p, row, key)
