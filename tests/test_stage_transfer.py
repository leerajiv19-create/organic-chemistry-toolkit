import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def test_methanolic_chloride_ring_faces_and_elimination():
    m = Chem.MolFromSmiles("BrC1[C@H](CC)C[C@@H](C)CC1")
    expected = {(Chem.CanonSmiles(f"CC[C{hand}]1({group})CCC[C@H](C)C1"),)
                for group in ("OC", "Cl") for hand in ("@", "@@")}
    for s in Chem.MolToRandomSmilesVect(m, 5, randomSeed=86):
        r = predict_reaction(s, "NaCl/MeOH", enumerate_faces=True)
        shifted = r["candidates"].query("template == 'cyclic hydride shift capture'")
        assert set(shifted.products) == expected
        assert all(a["mechanism"] == "pass" for a in r["audit"]["independent"])
        steps = generate_mechanism(s, "NaCl/MeOH", enumerate_faces=True, show=False)["steps"]
        assert steps.path.nunique() == len(r["candidates"])
        assert set(steps.independent_electrons) == {"pass"}
        index = shifted.index[0]
        edits = r["candidates"].at[index, "changes"]
        edits["ring_face"] = 3 - edits["ring_face"]
        assert _verify(r, [Chem.MolFromSmiles(s)])[index]["stereo"] == "fail"
        edits["broken_bonds"].pop()
        assert _verify(r, [Chem.MolFromSmiles(s)])[index]["mechanism"] == "fail"


def test_nitrogen_stages_and_trapping():
    hofmann = "1. excess CH3I 2. Ag2O, H2O 3. heat"
    r = predict_reaction("CC(N(C)C)CC", hofmann)
    assert r["favored_groups"] == [("C=CCC", "CN(C)C")]
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in r["audit"]["independent"])
    acid = "CC[C@H](C)C(=O)Cl"
    plain = predict_reaction(acid, "NaN3 then H2O/heat")
    alcohol = predict_reaction(acid, "1) NaN3, ethanol 2) H2O, heat")
    assert plain["favored_groups"] == alcohol["candidates"].products.tolist() == [("CC[C@H](C)N",)]
    assert not alcohol["favored_groups"]
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction(acid, "1) H2O, heat 2) NaN3")


def test_primary_secondary_ether_and_extent():
    for s in ("CCCO[C@H](C)CC", "CC[C@@H](C)OCCC"):
        r = predict_reaction(s, "1 equivalent hydrogen iodide")
        assert {frozenset(g) for g in r["favored_groups"]} == {frozenset(("CCCI", "CC[C@@H](C)O"))}
    assert predict_reaction("CC(C)COC(C)CC", "HI")["candidates"].empty
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CCOC(C)CC", "HI (2 eq.)")
