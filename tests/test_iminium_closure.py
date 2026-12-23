"""Net iminium closures, independent of the shared reagent dispatch."""

from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import _iminium_closure as closure

M = "H2C=O, H+"
R = "H3O+ then NaBH3CN, H+"


def test_registration_preserves_order():
    aliases = {}
    closure._register(lambda label, *_: aliases.update(
        {alias: label.split("|")[0] for alias in label.split("|")}))
    assert aliases["formaldehyde, H+"] == M
    assert aliases["1. H3O+ 2. NaBH3CN, H+"] == R
    assert set(aliases.values()) == closure._KEYS
    assert "NaBH3CN, H+ then H3O+" not in aliases


@pytest.mark.parametrize("key, source, expected", [
    (M, "CNCCC(C)=O", ["CN1CCC(=O)CC1"]),
    (M, "CCNCC(=O)CC", ["CCN1CC(=O)C(C)C1"]),
    (M, "CNCCC(=O)[C@H](C)CC", ["CN1CCC(=O)C(C)(CC)C1"]),
    (M, "CNCCCC(C)=O", ["CN1CCC(C(C)=O)C1", "CN1CCCC(=O)CC1"]),
    (R, "CC1(OCCO1)CCCCNC", ["CN1C(C)CCCC1"]),
    (R, "CCNCCCC1(CC)OCCO1", ["CCN1CCCC1CC"]),
    (R, "CC[C@H](C)NCCCCC1(C)OCCO1", ["CC[C@H](C)N1CCCCC1C"]),
])
def test_exact_candidates_and_independent_graph(key, source, expected):
    m = Chem.MolFromSmiles(source)
    notes = []
    rows = [SimpleNamespace(**r) for r in closure._predict(m, key, "water", 25, notes)]
    assert sorted(r.products[0] for r in rows) == sorted(map(Chem.CanonSmiles, expected))
    assert "omitted" in " ".join(notes)
    for row in rows:
        assert row.priority == row.within == 0
        graph, kind, _ = closure._endpoint(m, row, key)
        assert kind == row.mechanism and (Chem.MolToSmiles(graph),) == row.products
        edits = row.changes
        assert edits["coproducts"] == (("O",) if key == M else ("OCCO", "O"))
        before = Chem.MolFromSmiles(source + "." + edits["net_inputs"])
        after = Chem.MolFromSmiles(".".join(row.products + edits["coproducts"]))
        assert CalcMolFormula(before) == CalcMolFormula(after)
        assert Chem.GetFormalCharge(before) == Chem.GetFormalCharge(after) == 0
        for field in ("coproducts", "net_inputs", "formed_bonds", "broken_bonds", "iminium_closure"):
            bad = SimpleNamespace(**vars(row))
            bad.changes = dict(edits, **{field: None})
            assert closure._endpoint(m, bad, key)[0] is None
        row.sites[1] = (1, row.sites[1][1])
        assert closure._endpoint(m, row, key)[0] is None


@pytest.mark.parametrize("key, source", [
    (M, "NCCC(C)=O"), (M, "CN(C)CCC(C)=O"), (M, "CNCCC=O"),
    (M, "CNCCC(=O)C(C)(C)C"), (M, "CNCCC(=O)CC(=O)C"),
    (M, "CNCCC(C)=O.C=O"), (M, "C[NH2+]CCC(C)=O"),
    (M, "C[NH]CC[13C](C)=O"), (M, "CC1(OCCO1)CCCCNC"),
    (R, "CNCCCCC(C)=O"), (R, "C1(OCCO1)CCCCNC"),
    (R, "CC1(OCCO1)CCNC"), (R, "CC1(OCCO1)CCCCN(C)C"),
    (R, "CC1(OCCO1)CCCCN"), (R, "CC1(OCCO1)CCCCNCC=O"),
    ("NaBH3CN, H+ then H3O+", "CC1(OCCO1)CCCCNC"),
])
def test_out_of_scope_or_competing_functionality(key, source):
    notes = []
    assert not closure._predict(Chem.MolFromSmiles(source), key, "", None, notes)
    assert notes


@pytest.mark.parametrize("key, source", [(M, "CNCCC(C)=O"), (R, "CC1(OCCO1)CCCCNC")])
def test_incompatible_medium(key, source):
    assert not closure._predict(Chem.MolFromSmiles(source), key, "dryether", None, [])
