"""Independent checks for one-site, remote and exhaustive diene outcomes."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("halogen", ["Br", "Cl"])
def test_internal_alkene_shift_competes_with_both_direct_capture_sites(halogen):
    key = "H" + halogen
    report = kit.predict_reaction("CC=CC(C)C", key)
    assert not report["favored_groups"]
    assert set(report["candidates"].products) == {
        (Chem.CanonSmiles(s.replace("X", halogen)),)
        for s in ("CC(X)CC(C)C", "CCC(X)C(C)C", "CCCC(X)(C)C")}
    assert all(p["mechanism"] == "pass" for p in report["audit"]["independent"])
    for start, paths in (("C/C=C/C(C)C", 5), ("C/C=C/[C@H](C)CC", 6)):
        for faces in (False, True):
            replay = kit.generate_mechanism(start, key, show=False, enumerate_faces=faces)
            assert replay["steps"].path.nunique() == (paths if faces else 3)
            assert set(replay["steps"].independent_electrons) == {"pass"}


@pytest.mark.parametrize("substrate,remote", [
    ("C1=CC=CCC1", "BrC1C=CC(Br)CC1"), ("C=CC=C", "BrCC=CCBr"), ("C=CC=CC", "BrCC=CC(Br)C"),
])
def test_local_and_remote_capture(substrate, remote):
    report = kit.predict_reaction(substrate, "Br2", "CH2Cl2")
    assert not report["favored_groups"]
    assert all(p["mechanism"] == "pass" for p in report["audit"]["independent"])
    assert {r.mechanism for r in report["candidates"].itertuples()} == {"halogenation", "1,4 addition"}
    path, = [i for i, group in enumerate(report["candidates"].products, 1)
             if group == (Chem.CanonSmiles(remote),)]
    audit = report["audit"]["independent"][path-1]
    assert audit["mechanism"] == audit["net_balance"] == "pass"
    replay = kit.generate_mechanism(substrate, "Br2", "CH2Cl2", path_number=path, show=False)
    assert replay["steps"].independent_electrons.tolist() == ["pass", "pass"]
    assert "1,4 addition" not in kit.predict_reaction(substrate, "Br2", "water")["candidates"].mechanism.tolist()


def test_exhaustive_and_single_addition_are_distinct():
    start = "C1=CC=CCC1"
    oz = kit.reaction_outcomes(start, "reductive ozonolysis", explain=True)
    assert oz["outcomes"] == [("O=CC=O", "O=CCCC=O")]
    assert "both" in oz["selectivity"]
    report = kit.reaction_outcomes(start, "dihydroxylation", explain=True)
    assert sorted(s.count("O") for s, in report["outcomes"]) == [2, 2, 4, 4, 4]
    assert "excess" in report["selectivity"] and not report["major_outcomes"]
    assert all(s.count("O") == 2 for s, in kit.predict_reaction(start, "OsO4")["candidates"].products)


@pytest.mark.parametrize("start,key,product", [
    ("C1=CC=CC1", "HCl", "ClC1C=CCC1"), ("C1CC=CC=C1", "HBr", "BrC1C=CCCC1"),
    ("C1=CC=CCCC1", "HCl", "ClC1C=CCCCC1"),
])
def test_cyclic_diene_two_paths_one_preferred_product(start, key, product):
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=80):
        report = kit.predict_reaction(drawing, key)
        assert report["favored_groups"] == [(product,)] and report["favored"] == (product,)
        assert sorted(report["candidates"]["rank"]) == ["alternative", "favored", "favored"]
    assert not kit.predict_reaction(start, key, "water")["favored_groups"]
    assert not kit.predict_reaction(start, key, temperature=80)["favored_groups"]


def test_diene_preference_needs_both_resonance_and_conjugation():
    for start in ("C=C/C=C/c1ccccc1", "c1ccccc1/C=C/C=C"):
        r = kit.predict_reaction(start, "HCl")
        assert len(r["candidates"]) == 6 and r["favored"] == (Chem.CanonSmiles("CC(Cl)/C=C/c1ccccc1"),)
        assert "benzylic" in r["candidates"].iloc[0].selectivity
        assert all(p["mechanism"] == "pass" for p in r["audit"]["independent"])
        assert not kit.predict_reaction(start, "HCl", "water")["favored_groups"]
    assert not kit.predict_reaction("C=CC=C", "HCl")["favored_groups"]


def test_acetate_substitution_or_ionization():
    r = kit.generate_mechanism("C=CC(Cl)C", "NaOAc", show=False)
    assert set(r["candidates"].products) == {("C=CC=C",), ("C=CC(C)OC(C)=O",)}
    assert set(r["steps"].independent_electrons) == {"pass"} and r["steps"].path.nunique() == 2
    assert not kit.predict_reaction("C=CC(Cl)C", "NaOAc")["favored_groups"]
    assert ("C=CC=C",) not in kit.predict_reaction("C=CC(Cl)C", "NaOAc", "DMSO")["candidates"].products.tolist()


@pytest.mark.parametrize("start,expected", [("CCC1(Br)CC1", "CC=C1CC1"), ("CC1(I)CC1", "C=C1CC1")])
def test_exocyclic_elimination(start, expected):
    r = kit.generate_mechanism(start, "NaOEt", "EtOH", show=False)
    assert r["candidates"].products.tolist() == [(expected,)]
    assert r["steps"].independent_electrons.tolist() == ["pass"]
    assert any("cyclopropene" in note for note in r["notes"])
