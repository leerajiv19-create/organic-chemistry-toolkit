import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


PAIR = {("C/C=C/C",), ("C/C=C\\C",)}


def test_rank_site_before_geometry_and_formula():
    result = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80,
                                   enumerate_faces=True, product_formula="C4H8")
    assert result["favored"] is None and set(result["favored_groups"]) == PAIR
    assert set(result["candidates"].products) == PAIR | {("C=CCC",)}
    assert all(not r.geometry_options for r in result["candidates"].itertuples())
    assert octk.predict_reaction("CC(Br)CC", "KOtBu", enumerate_faces=True)["favored"] == ("C=CCC",)


@pytest.mark.parametrize("base", ["NaOH", "[13CH3][O-]"])
def test_within_elimination_is_not_overall(base):
    result = octk.predict_reaction("CCC(Cl)C", base, enumerate_faces=True)
    assert set(result["preferred_elimination"]) == PAIR
    assert not result["favored_groups"] and result["status"] == "unranked"


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_configuration_with_renumbering_and_replay(tag):
    substrate = Chem.MolFromSmiles(f"C[C@@H](I)CC[C{tag}H](C)CC")
    expected = {Chem.CanonSmiles(f"C/C=C{direction}C[C{tag}H](C)CC") for direction in ("/", "\\")}
    for text in Chem.MolToRandomSmilesVect(substrate, 4, randomSeed=558):
        result = octk.generate_mechanism(text, "NaOEt", "EtOH", enumerate_faces=True, show=False)
        paths = {r.Index + 1: r.products[0] for r in result["candidates"].itertuples()
                 if r.mechanism == "E2" and "/" in r.products[0]}
        assert set(paths.values()) == expected
        for number, smiles in paths.items():
            step, = result["steps"].query("path == @number").itertuples()
            assert step.verified and step.independent_electrons == "pass"
            assert Chem.CanonSmiles(step.after) == Chem.CanonSmiles(f"{smiles}.CCO.[I-]")


def test_two_methylenes_and_symmetric_control():
    flow = octk.generate_mechanism("CCC(Br)(C)CCC", "NaOEt", enumerate_faces=True, show=False)
    assert len(flow["steps"]) == 5 and flow["steps"].verified.all()
    assert set(flow["candidates"].products) == {
        ("C=C(CC)CCC",), ("C/C=C(/C)CCC",), ("C/C=C(\\C)CCC",),
        ("CC/C=C(/C)CC",), ("CC/C=C(\\C)CC",)}
    symmetric = octk.predict_reaction("CCC(Br)(C)C", "NaOMe", enumerate_faces=True)
    assert symmetric["candidates"].products.tolist().count(("CC=C(C)C",)) == 1


@pytest.mark.parametrize("s", ["C[C@H](Br)[C@@H](C)CC", "BrC1CCCCC1"])
def test_anti_and_ring_constraints_preserved(s):
    default = octk.predict_reaction(s, "NaOEt")["candidates"]
    expanded = octk.predict_reaction(s, "NaOEt", enumerate_faces=True)["candidates"]
    assert not default.empty and expanded.products.tolist() == default.products.tolist()
