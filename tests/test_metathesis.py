from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from organic_chemistry_toolkit import _metathesis as rcm


def _checked(smiles, key=rcm._RCM):
    m = Chem.MolFromSmiles(smiles)
    before = Chem.MolToSmiles(m)
    rows = rcm._predict(m, key, "toluene", 80, [])
    assert Chem.MolToSmiles(m) == before
    products = set()
    for data in rows:
        row = SimpleNamespace(**data)
        expected, mechanism, note = rcm._endpoint(row, m, key)
        assert expected is not None, note
        assert mechanism == row.mechanism
        assert row.products == (Chem.MolToSmiles(expected),)
        assert row.changes["net_inputs"] == ""
        assert row.changes["coproducts"] == ("C=C",) * len(row.changes["metathesis"])
        net = Chem.MolFromSmiles(".".join(row.products + row.changes["coproducts"]))
        assert rdMolDescriptors.CalcMolFormula(net) == rdMolDescriptors.CalcMolFormula(m)
        products.add(row.products[0])
    assert len(products) == len(rows)
    return products


@pytest.mark.parametrize("substrate, product", [
    ("C=CCCCC=C", "C1=CCCC1"),
    ("C=CCCOCC=C", "C1=CCOCC1"),
    ("C=CCCCCCC=C", "C1=CCCCCC1"),
    ("C=CC[C@H](O)CCC=C", "O[C@H]1CC=CCC1"),
    ("C=CCC(CC=C)CCC(CC=C)CC=C", "C1=CCC(CCC2CC=CC2)C1"),
    ("C=CCC(CC=C)(CC=C)CC=C", "C1=CCC2(C1)CC=CC2"),
    ("C=CCCCC(C=C)(C=C)N(CCC=C)C(=O)C(F)(F)F", "O=C(C(F)(F)F)N1CCC=CC12C=CCCC2"),
])
def test_net_closures(substrate, product):
    key = rcm._DOUBLE if substrate.count("=") >= 4 else rcm._RCM
    assert _checked(substrate, key) == {Chem.CanonSmiles(product)}


def test_multiple_distinct_pairings_and_partial_closures():
    substrate = "C=CCC(CC=C)(CCC=C)CCC=C"
    full = _checked(substrate, rcm._DOUBLE)
    assert full == {Chem.CanonSmiles(s) for s in ("C1=CCCC2(CC=CC2)CC1", "C1=CCC2(CC=CCC2)CC1")}
    partial = _checked(substrate) - full
    assert len(partial) == 3
    assert all(rdMolDescriptors.CalcNumRings(Chem.MolFromSmiles(s)) == 1 for s in partial)


def test_public_profile_distinguishes_extent():
    from organic_chemistry_toolkit import predict_reaction

    for label, count in (("Grubbs II", 5), ("Grubbs II double RCM (2.5 mol%)", 2)):
        result = predict_reaction("C=CCC(CC=C)(CCC=C)CCC=C", label, solvent="toluene", temperature=70)
        assert len(result["candidates"]) == count and not result["favored_groups"]
        assert all(a["net_balance"] == a["mechanism"] == "pass" for a in result["audit"]["independent"])


@pytest.mark.parametrize("substrate", [
    "C=CCCC=C", "C=CCCCCCCC=C", "C=CC.CCC=C", "CC=CCCCC=C", "C=CCCC#CCCC=C",
    "C=CCNCC=C", "C=CC[O+]([H])CC=C", "[13CH2]=CCCCC=C", "C=CC1CCC1CC=C",
    "C=CCC(CC=C)CC=C", "C=CC=C", "C=CC(=O)CCC=C",
])
def test_outside_scope(substrate):
    assert not _checked(substrate)


def test_conditions_extent_and_false_site():
    m = Chem.MolFromSmiles("C=CCCCC=C")
    assert not rcm._predict(m, rcm._DOUBLE, "", None, [])
    assert not rcm._predict(m, rcm._RCM, "water", 25, [])
    assert not rcm._predict(m, rcm._RCM, "toluene", -78, [])
    row = SimpleNamespace(**rcm._predict(m, rcm._RCM, "", None, [])[0])
    assert rcm._endpoint(row, m, rcm._DOUBLE)[0] is None
    row.changes["coproducts"] = ()
    assert rcm._endpoint(row, m, rcm._RCM)[0] is None
    row.changes.update(coproducts=("C=C",), metathesis=((0, 2, 6, 5),))
    row.sites[2] = (0, 2)
    assert rcm._endpoint(row, m, rcm._RCM)[0] is None


def test_profiles_and_loading():
    registered = {}
    rcm._register(lambda label, *args: registered.update({label.split("|")[0]: args[3]}))
    assert registered.keys() == rcm._KEYS
    for key, example in registered.items():
        assert _checked(example, key)
    assert rcm._loading_key("Grubbs II double ring-closing metathesis (2.5 mol%)") == rcm._DOUBLE
    assert rcm._loading_key("Grubbs II (.25 mol %)") == rcm._RCM
    assert rcm._loading_key("GRUBBS II DOUBLE RCM (10 MOL%)") == rcm._DOUBLE
    for value in ("-1 mol%", "0 mol%", "100 mol%", "NaOH", "1 mol%) then H2 (1 mol%"):
        assert rcm._loading_key(f"Grubbs II ({value})") is None
    assert rcm._loading_key("HCl (2 mol%)") is None
