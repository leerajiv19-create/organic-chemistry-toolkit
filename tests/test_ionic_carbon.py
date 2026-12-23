"""Direct experimental profile checks; independent of shared reagent dispatch."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _ionic_carbon as ionic
from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("key, substrate, products, extras", [
    ("CO2", "C[Mg]Cl", ["CC(=O)[O-]"], ["[Mg+]Cl"]),
    ("CO2", "Br[Mg]c1ccccc1", ["O=C([O-])c1ccccc1"], ["[Mg+]Br"]),
    ("CO2", "CC[C@H](C)C[Mg]I", ["CC[C@H](C)CC(=O)[O-]"], ["[Mg+]I"]),
    ("NaH (sulfonium)", "[I-].C[S+](C)C", ["[CH2-][S+](C)C"], ["[Na+]", "[I-]", "[H][H]"]),
    ("NaH (sulfonium)", "CC[S+](CC)CC", ["C[CH-][S+](CC)CC"], ["[Na+]", "[I-]", "[H][H]"]),
    ("NaH (sulfonium)", "CC[S+](C)C.[I-]", ["C[CH-][S+](C)C", "[CH2-][S+](C)CC"],
     ["[Na+]", "[I-]", "[H][H]"]),
])
def test_exact_endpoints_and_replay(key, substrate, products, extras):
    label = "NaH" if key == ionic._YLIDE else "CO2"
    result = predict_reaction(substrate, label)
    assert set(result["candidates"].products) == {(Chem.CanonSmiles(s),) for s in products}
    assert all(a["mechanism"] == a["net_balance"] == "pass" for a in result["audit"]["independent"])
    frames = generate_mechanism(substrate, label, show=False)["steps"]
    assert len(frames) == len(products) and set(frames.independent_electrons) == {"pass"}
    m = Chem.MolFromSmiles(substrate)
    notes = []
    rows = [SimpleNamespace(**r) for r in ionic._predict(m, key, "thf", 0, notes)]
    assert sorted(r.products[0] for r in rows) == sorted(map(Chem.CanonSmiles, products))
    for row in rows:
        assert row.within == row.priority == 0
        assert sorted(row.changes["coproducts"]) == sorted(map(Chem.CanonSmiles, extras))
        if key == "NaH (sulfonium)":
            assert (substrate + row.changes["net_inputs"]).count("[I-]") == 1
            assert any("omitted sulfonium" in n for n in notes) == ("[I-]" not in substrate)
        graph, kind, _ = ionic._endpoint(m, row, key)
        assert Chem.MolToSmiles(graph) == row.products[0] and row.mechanism == kind
        (_, before, arrows, after), = ionic._path(m, row, key)
        assert len(arrows) == 2
        assert Chem.GetFormalCharge(before) == Chem.GetFormalCharge(after) == 0
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(after)).split(".")) == sorted(
            [row.products[0], *map(Chem.CanonSmiles, extras)])
        row.changes["coproducts"] = ()
        assert ionic._endpoint(m, row, key)[0] is None
        with pytest.raises(ValueError):
            ionic._path(m, row, key)


def test_acid_requires_workup():
    assert "CO2/H3O+" not in ionic._KEYS and "NaH" not in ionic._KEYS
    m = Chem.MolFromSmiles("CC[Mg]Br")
    row = SimpleNamespace(**ionic._predict(m, "CO2", "", None, [])[0])
    row.products = ("CCC(=O)O",)
    with pytest.raises(ValueError):
        ionic._path(m, row, "CO2")


@pytest.mark.parametrize("key, substrate, medium", [
    ("CO2", "CC[Mg]Br", "water"),
    ("CO2", "OCC[Mg]Br", ""),
    ("CO2", "CC[Mg]Cl.C[Mg]Cl", ""),
    ("CO2", "CC[C@H](C)[Mg]Br", ""),
    ("NaH (sulfonium)", "C[S+](C)C.[I-]", "methanol"),
    ("NaH (sulfonium)", "C[S+](C)C.[Cl-]", ""),
    ("NaH (sulfonium)", "C[S+](C)C.[I-].[I-]", ""),
    ("NaH (sulfonium)", "CS(C)=O", ""),
    ("NaH (sulfonium)", "C[S+](C)CC=O", ""),
    ("NaH (sulfonium)", "C[S+](C)c1ccccc1", ""),
])
def test_out_of_scope(key, substrate, medium):
    assert not ionic._predict(Chem.MolFromSmiles(substrate), key, medium, None, [])
