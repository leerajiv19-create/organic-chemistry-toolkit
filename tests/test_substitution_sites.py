"""Transfer across competing leaving groups, starting configurations and solvents."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _expect


@pytest.mark.parametrize("start,label,products,steps", [
    ("CC[C@H](C)[OH+]P(Br)Br", "[Br-]", ["CC[C@@H](C)Br"], 1),
    ("CC[C@@H](C)[OH+]P(Br)Br", "Br⁻", ["CC[C@H](C)Br"], 1),
    ("CCC[C@@H](Br)CC(C)(C)OS(=O)(=O)C(F)(F)F", "KCN, DMF",
     ["CCC[C@H](C#N)CC(C)(C)OS(=O)(=O)C(F)(F)F"], 1),
    ("FC1(CBr)CCCCC1", "acetone, NaI, heat", ["FC1(CI)CCCCC1"], 1),
    ("CC[C@H](C)CCI", "methanol", ["CC[C@H](C)CCOC"], 2),
    ("Br[C@H]1CCCO1", "heat, MeOH", ["CO[C@H]1CCCO1", "CO[C@@H]1CCCO1"], 3),
    ("C/C(Cl)=C/CCC(Br)CC", "H2O, Δ", ["C/C(Cl)=C/CCC(O)CC"], 3),
    ("C/C(Cl)=C\\CCC(Br)CC", "H2O, Δ", ["C/C(Cl)=C\\CCC(O)CC"], 3),
    ("CCC[C@H](Br)C", "heat, water", ["CCC[C@H](O)C", "CCC[C@@H](O)C"], 3),
])
def test_supported_substitution(start, label, products, steps):
    expected = {(Chem.CanonSmiles(s),) for s in products}
    for text in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=102):
        result = predict_reaction(text, label, enumerate_faces=True)
        assert set(result["candidates"].products) == expected and not result["excluded"]
        assert all(r["mechanism"] == r["net_balance"] == "pass" for r in result["audit"]["independent"])
        if label == "methanol":
            assert set(result["favored_groups"]) == expected
        else:
            assert not result["favored_groups"]
        flow = generate_mechanism(text, label, enumerate_faces=True, show=False)["steps"]
        assert flow.independent_electrons.tolist() == ["pass"] * (steps * len(products))
        for row in result["candidates"].itertuples():
            for corrupt in (row._replace(products=("CC",)), row._replace(sites={}),
                            row._replace(changes={**row.changes, "coproducts": ()})):
                assert _expect(corrupt, [Chem.MolFromSmiles(text)], result["reagent"])[0] is None


@pytest.mark.parametrize("hand,opposite", [("@", "@@"), ("@@", "@")])
def test_open_supplied_bridge(hand, opposite):
    start = f"CC[C{hand}H]1C[Br+]1"
    result = predict_reaction(start, "water")
    expected = Chem.CanonSmiles(f"CC[C{opposite}H]([OH2+])CBr")
    assert result["favored_groups"] == [(expected,)]
    assert set(result["candidates"].products) == {(expected,), (Chem.CanonSmiles(f"CC[C{hand}H](Br)C[OH2+]"),)}
    assert generate_mechanism(start, "water", show=False)["steps"].independent_electrons.tolist() == ["pass"] * 2


def test_no_site_preference_for_equally_substituted_bridge():
    result = predict_reaction("C[C@@H]1[Br+][C@@H]1CC", "ethanol")
    assert len(result["candidates"]) == 2 and not result["favored_groups"]


def test_independent_ring_face_check_rejects_syn_and_remote_mirror():
    start = "C[C@H]1CC(C)=CCC1"
    r = predict_reaction(start, "Br2 in water")
    for row in r["candidates"].itertuples():
        for pattern in ("C-Br", "[CH]-[CH3]"):
            g = Chem.MolFromSmiles(row.products[0])
            center = g.GetAtomWithIdx(g.GetSubstructMatch(Chem.MolFromSmarts(pattern))[0])
            center.InvertChirality()
            bad = row._replace(products=(Chem.MolToSmiles(g),))
            assert _expect(bad, [Chem.MolFromSmiles(start)], "Br2", "water")[0] is None


@pytest.mark.parametrize("start,label", [
    ("CC(C)(C)CI", "EtOH"), ("CC(C)(C)CCl", "NaI/acetone/heat"),
    ("CCF", "NaI/acetone/heat"), ("CCC(Cl)CBr", "NaI/acetone/heat"),
    ("CC(C)(C)[OH+]P(Br)Br", "Br⁻"), ("CC[OH+]P(Cl)Cl", "Br⁻"),
    ("CC(Cl)=CC", "heat, water"), ("ClC1CCCCC1", "heat, MeOH"),
])
def test_no_simple_displacement(start, label):
    assert predict_reaction(start, label)["candidates"].empty


def test_conflicting_medium():
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCCl", "NaI, acetone, heat", solvent="water")
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCCBr", "K⁺ −OtBu, tBuOH", solvent="ethanol")
