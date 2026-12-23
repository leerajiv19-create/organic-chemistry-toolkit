from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _exhaustive_hydride as lah
from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _inventory

_MIXED = "COC(=O)CCC(=O)CCC(=O)N(C)C"


def test_order_and_explicit_excess():
    for label in ("1. excess LiAlH4 2. H3O+", "LAH (excess) then water"):
        r = predict_reaction(_MIXED, label)
        assert r["favored_groups"] == [("CN(C)CCCC(O)CCCO", "CO")]
        check, = r["audit"]["independent"]
        assert check["net_balance"] == check["mechanism"] == "pass"
        assert check["unassigned"] == 1
    assert predict_reaction(_MIXED, "LiAlH4 then water")["reagent"] != lah._KEY


def _canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


@pytest.mark.parametrize("source, expected", [
    (_MIXED, "OCCCC(O)CCCN(C)C.CO"),
    ("COC(=O)CCC(=O)OC", "OCCCCO.CO.CO"),
    ("CC(=O)OCCOC(=O)C", "CCO.OCCO.CCO"),
    ("CCOC(=O)CCC(=O)CCC#N", "OCCCC(O)CCCN.CCO"),
    ("O=CCCC(=O)CCC#N", "OCCCC(O)CCCN"),
    ("NC(=O)CCC(=O)NC", "NCCCCNC"),
    ("N#CCCCC#N", "NCCCCCN"),
    ("CC(=O)CCC(=O)CC", "CC(O)CCC(O)CC"),
    ("CC(=O)O[C@@H](C)CC", "CCO.O[C@@H](C)CC"),
    ("CC[C@H](C)CCC=O", "CC[C@H](C)CCCO"),
    ("O=C1CCC(CCC#N)CC1", "OC1CCC(CCCN)CC1"),
    ("COC=O", "CO.CO"),
    ("CC(=O)OCCCC=O", "CCO.OCCCCO"),
    ("O=CCCC(=O)CCC(CCC#N)(CCC(=O)OC)CCC(=O)N", "OCCCC(O)CCC(CCCN)(CCCO)CCCN.CO"),
])
def test_all_fragments_and_balance(source, expected):
    m = Chem.MolFromSmiles(source)
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        before = Chem.MolToSmiles(mol)
        row, = lah._predict(mol, "thf", 25, [])
        assert Chem.MolToSmiles(mol) == before
        assert _canonical(".".join(row["products"])) == _canonical(expected)
        assert len(row["products"]) == len(expected.split("."))
        assert row["hydride_face"] is None
        graph, mechanism, _ = lah._endpoint(mol, SimpleNamespace(**row), lah._KEY)
        assert mechanism == row["mechanism"]
        assert Chem.MolToSmiles(graph) == _canonical(expected)
        changes = row["changes"]
        parser = Chem.SmilesParserParams()
        parser.removeHs = False
        assert _inventory([mol, Chem.MolFromSmiles(changes["net_inputs"], parser)]) == _inventory(
            [Chem.MolFromSmiles(s) for s in row["products"] + changes["coproducts"]])


@pytest.mark.parametrize("source", [
    "CC(=O)O", "CC(=O)OC(C)=O", "CC(=O)NC(C)=O", "COC(=O)N", "COC(=O)OC",
    "O=C1OCCC1", "O=C1NCCC1", "CC(=O)C(=O)OC", "CC(=O)CC#N", "CC(=O)C=C",
    "CC(=O)CCCl", "CC(=O)CCO", "CC(=O)CCC1CO1", "CC(=O)C.CC=O", "CCC",
    "CC(=O)[13CH3]", "CC(=O)[CH3:3]", "CC(=O)CC[NH3+]", "CC(=O)C1CC1",
])
def test_abstain_outside_isolated_scope(source):
    notes = []
    assert not lah._predict(Chem.MolFromSmiles(source), "", None, notes)
    assert notes


@pytest.mark.parametrize("medium, temp", [("water", None), ("meoh", 25), ("thf", -78), ("", 120)])
def test_conditions(medium, temp):
    assert not lah._predict(Chem.MolFromSmiles(_MIXED), medium, temp, [])


def test_only_explicit_excess_and_complete_inventory():
    profiles = []
    lah._register(lambda *p: profiles.append(p))
    profile, = profiles
    assert all("excess" in alias for alias in profile[0].split("|"))
    assert lah._predict(Chem.MolFromSmiles(profile[4]), "", None, [])
    m = Chem.MolFromSmiles(_MIXED)
    row, = lah._predict(m, "ether", None, [])
    assert row["products"] == (_canonical("OCCCC(O)CCCN(C)C"), "CO")
    assert not lah._endpoint(m, SimpleNamespace(**row), "LiAlH4")[0]
    for field, replacement in [("net_inputs", ""), ("coproducts", ()), ("exhaustive_hydride", ())]:
        bad = dict(row, changes=dict(row["changes"], **{field: replacement}))
        assert not lah._endpoint(m, SimpleNamespace(**bad), lah._KEY)[0]
    row["sites"][1] = (0, 0)
    assert not lah._endpoint(m, SimpleNamespace(**row), lah._KEY)[0]
