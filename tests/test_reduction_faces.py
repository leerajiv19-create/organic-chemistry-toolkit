import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


@pytest.mark.parametrize("reagent", ["NaBH4", "LiAlH4"])
def test_hydride_faces_are_optional_for_butanone(reagent):
    assert k.predict_reaction("CCC(C)=O", reagent)["candidates"].products.tolist() == [("CCC(C)O",)]
    result = k.generate_mechanism("CCC(C)=O", reagent, show=False, enumerate_faces=True)
    assert result["status"] == "unranked"
    paths = result["steps"].groupby("path")
    assert len(paths) == len(result["candidates"]) == 2
    for path, steps in paths:
        row = result["candidates"].iloc[path - 1]
        product, = row.products
        assert Chem.FindMolChiralCenters(Chem.MolFromSmiles(product)) == [
            (2, {"Re": "S", "Si": "R"}[row.hydride_face])
        ]
        assert row.hydride_face in steps.iloc[0].action
        assert steps.verified.all() and steps.electrons.nunique() == 1
        assert steps.charge.tolist() == [-1, -1]
        assert steps.iloc[0].after == steps.iloc[1].before
        assert product in Chem.CanonSmiles(steps.iloc[1].after).split(".")


def test_aldehyde_path_survives_alongside_two_ketone_faces():
    result = k.generate_mechanism("CC(=O)CCC=O", "NaBH4", show=False, enumerate_faces=True)
    assert result["status"] == "ranked"
    assert result["candidates"].iloc[0].products == ("CC(=O)CCCO",)
    assert result["steps"].groupby("path").size().tolist() == [2, 2, 2]
    assert result["steps"]["rank"].tolist() == ["favored"] * 2 + ["alternative"] * 4


@pytest.mark.parametrize("substrate", ["CC(C)=O", "O=C1CCCCC1", "CCC=O"])
def test_equivalent_ligands_do_not_create_fake_faces(substrate):
    r = k.predict_reaction(substrate, "NaBH4", enumerate_faces=True)
    assert len(r["candidates"]) == 1 and r["candidates"].hydride_face.isna().all()
    assert "@" not in r["candidates"].iloc[0].products[0]


@pytest.mark.parametrize("start,face,target", [
    ("CCCCC(=O)[C@@H](Cl)CC", "Re", "CCCC[C@H](O)[C@@H](Cl)CC"),
    ("CCCCC(=O)[C@H](Cl)CC", "Si", "CCCC[C@@H](O)[C@H](Cl)CC"),
    ("O=C1[C@H](C)[C@@H](CC)[C@H](CO)C1", "Si", "O[C@H]1[C@H](C)[C@@H](CC)[C@H](CO)C1"),
    ("O=C1[C@H](C)[C@@H](CC)[C@@H](CO)C1", "Re", "O[C@@H]1[C@H](C)[C@@H](CC)[C@@H](CO)C1"),
])
def test_directed_attack_independent_of_atom_order(start, face, target):
    mol = Chem.MolFromSmiles(start)
    reordered = Chem.MolToSmiles(mol, rootedAtAtom=mol.GetNumAtoms() - 1, canonical=False)
    for substrate in (start, reordered):
        r = k.generate_mechanism(substrate, "NaBH4", show=False)
        assert r["status"] == "ranked"
        assert r["candidates"]["rank"].tolist() == ["favored", "alternative"]
        assert r["candidates"].iloc[0].hydride_face == face
        assert r["candidates"].iloc[0].products == (Chem.CanonSmiles(target),)
        assert r["steps"].path.tolist() == [1, 1, 2, 2]


@pytest.mark.parametrize("start", [
    "O=C1[C@H](C)[C@@H](CC)[C@H](COC)C1",  # masked alcohol
    "CCC(=O)[C@H](Br)CC", "CCC(=O)C(Cl)CC", "CCC(=O)[C@H](Cl)CO",
    "CC(=O)[C@H](O)CC", "CCC(=O)C[C@H](Cl)C",
])
def test_no_unjustified_direction(start):
    report = k.predict_reaction(start, "NaBH4", enumerate_faces=True)
    assert report["favored"] is None
    assert set(report["candidates"].hydride_face) == {"Re", "Si"}


def test_oxidation_then_reduction_preserves_spiro_center():
    ketone, = k.reaction_outcomes("O=C1NC(=O)c2cnccc2[C@]12CC[C@H](O)C2",
                                 "secondary alcohol to ketone")["outcomes"][0]
    result = k.reaction_outcomes(ketone, "NaBH4 ketone reduction", explain=True)
    assert not result["major_outcomes"]
    assert {g[0] for g in result["outcomes"]} == {
        Chem.CanonSmiles(f"O=C1NC(=O)c2cnccc2[C@]12CC{alcohol}C2")
        for alcohol in ("[C@@H](O)", "[C@H](O)", "C(O)")
    }
    for row in result["ranked_outcomes"]:
        trace = row["why"]["changes"]
        i = trace["product_origins"][0].index(trace["template_sites"][2])
        atom = Chem.MolFromSmiles(row["products"][0]).GetAtomWithIdx(i)
        assert atom.GetTotalNumHs() == 1 and any(n.GetSymbol() == "O" for n in atom.GetNeighbors())
