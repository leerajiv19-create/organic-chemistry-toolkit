"""Synthetic controls for competition and isolated operation order."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


ORDER = "LDA then alkyl halide then water then NaBH4"


def test_ordered_capture_and_reduction_ledgers():
    import organic_chemistry_toolkit as octk

    flow = octk.generate_mechanism("CCC(C)=O", ORDER, second="CCBr",
                                   solvent="THF", temperature=-78, show=False)
    steps = flow["steps"]
    assert steps.groupby("path").size().tolist() == [4, 4]
    assert steps.independent_electrons.eq("pass").all()
    isolated, endpoints = set(), set()
    for _, path in steps.groupby("path"):
        assert path.mapped_after.tolist()[:-1] == path.mapped_before.tolist()[1:]
        for stage, collected in [(1, isolated), (3, endpoints)]:
            collected.update(Chem.CanonSmiles(s) for s in path.iloc[stage].after.split(".")
                             if "C" in s and "O" in s)
    assert isolated == set(map(Chem.CanonSmiles, ["CCCC(=O)CC", "CCC(C)C(C)=O"]))
    assert endpoints == set(map(Chem.CanonSmiles, ["CCCC(O)CC", "CCC(C)C(O)C"]))


def _groups(*smiles):
    return {(Chem.CanonSmiles(s),) for s in smiles}


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_order_and_isotopes(tag):
    feed = f"C[13C](=[18O])CC[C{tag}H](OC)C"
    tail = f"C[C{tag}H](OC)C"
    expected = _groups(*(f"[13CH3]C[13C{a}H]([18OH])C{tail}" for a in ("@", "@@")),
                       *(f"C[13C{a}H]([18OH])[C{b}H]([13CH3]){tail}"
                         for a in ("@", "@@") for b in ("@", "@@")))
    for substrate, partner in [(feed, "Br[13CH3]"), (Chem.CanonSmiles(feed), "[13CH3]Br")]:
        result = predict_reaction(substrate, ORDER, second=partner, solvent="THF",
                                  temperature=-78, enumerate_faces=True)
        assert set(result["candidates"].products) == expected
        assert not result["favored_groups"] and not result["minor_groups"]
        assert all(c["mechanism"] == c["isotope_positions"] == "pass"
                   for c in result["audit"]["independent"])


def test_intermediate_is_checked_separately_from_endpoint():
    start = "CCC(C)=O"
    report = predict_reaction(start, ORDER, second="CCBr")
    rows = report["candidates"]
    assert set(rows.products) == _groups("CCCC(O)CC", "CCC(C)C(O)C")
    assert {c["isolated_ketone"] for c in rows.changes} == {
        Chem.CanonSmiles("CCCC(=O)CC"), Chem.CanonSmiles("CCC(C)C(=O)C")}
    inputs = list(map(Chem.MolFromSmiles, (start, "CCBr")))
    report["resolved_solvent"] = "water"
    assert _verify(report, inputs)[0]["status"] == "fail"
    report["resolved_solvent"] = "THF"
    rows.changes.iloc[0]["isolated_ketone"] = rows.changes.iloc[1]["isolated_ketone"]
    assert _verify(report, inputs)[0]["status"] == "fail"
    assert predict_reaction("CCC(C)O", ORDER, second="CCBr")["candidates"].empty
    with pytest.raises(ValueError):
        predict_reaction(start, "NaBH4 then LDA then alkyl halide then water", second="CCBr")


@pytest.mark.parametrize("substrate,partner,solvent", [
    ("CC(=O)CCO", "CBr", ""), ("CC(=O)CCC=O", "CI", ""), ("CCC(C)=O", "ICC(C)(C)C", ""),
    ("CCC(C)=O", "BrCCO", ""), ("CCC(C)=O", "CCBr", "water"), ("CCC(C)=O", "CC(Br)C", ""),
])
def test_order_exclusions(substrate, partner, solvent):
    assert predict_reaction(substrate, ORDER, solvent, second=partner)["candidates"].empty


@pytest.mark.parametrize("key", ["NaBH4", "NaBH4 (excess)"])
@pytest.mark.parametrize("tail", ["C#N", "C(=O)N(C)C", "C(=O)N"])
def test_mild_retention(key, tail):
    result = predict_reaction("C[13C](=[18O])C[C@H](C)" + tail, key, "MeOH")
    assert set(result["candidates"].products) == _groups(
        *(f"C[13C{tag}H]([18OH])C[C@H](C)" + tail for tag in ("@", "@@")))
    assert not result["favored_groups"] and len(result["carbonyl_selectivity"]["preferred_sites"]) == 1
    assert all(a["isotope_positions"] == "pass" for a in result["audit"]["independent"])
    simple = predict_reaction("O=CCC" + tail, key, "MeOH")
    assert set(simple["favored_groups"]) == _groups("OCCC" + tail)
    assert predict_reaction("CC(=O)C" + tail, "NaBH4 (excess)")["candidates"].empty


def test_extent_with_remote_nitrile():
    s = "N#CCCC(=O)CCC=O"
    first = predict_reaction(s, "NaBH4", "EtOH")
    assert len(first["candidates"]) == 2 and not first["favored_groups"]
    full = predict_reaction(s, "NaBH4 (excess)", "EtOH")
    assert set(full["candidates"].products) == _groups("N#CCCC(O)CCCO")
    assert full["audit"]["independent"][0]["mechanism"] == "pass"


@pytest.mark.parametrize("start,key,solvent", [
    ("CC(=O)CCC(=O)Cl", "NaBH4", "EtOH"), ("CCC=O", "NaBH4", "acetone"),
    ("CCC=O", "LiAlH4", "DMF"), ("CCC=O", "DIBAL-H", "MeCN"),
    ("CN(C)c1ccccc1", "CH3COCl/AlCl3", ""),
])
def test_reagent_interception(start, key, solvent):
    result = predict_reaction(start, key, solvent)
    assert result["candidates"].empty and result["reactivity"]["blocked"]


@pytest.mark.parametrize("key,group", [("Br2/FeBr3", "Br"), ("HNO3/H2SO4", "[N+](=O)[O-]"),
                                      ("Cl2/FeCl3", "Cl")])
@pytest.mark.parametrize("left,right", [("CO", "CCc2ccc(C#N)cc2"), ("CCO", "CCCc2ccc(C(F)(F)F)cc2")])
def test_inter_ring_donation(key, group, left, right):
    start = f"{left}c1ccc({right})cc1"
    mol = Chem.MolFromSmiles(start)
    for s in (start, Chem.MolToSmiles(mol, rootedAtAtom=mol.GetNumAtoms()-1, canonical=False)):
        result = predict_reaction(s, key)
        assert len(result["candidates"]) == 4
        assert set(result["favored_groups"]) == _groups(f"{start}{group}")
        assert any("saturated bridge" in note for note in result["notes"])
    assert not predict_reaction(start, key, temperature=55)["favored_groups"]


@pytest.mark.parametrize("s", ["C=Cc1ccccc1", "CC(=O)c1ccccc1", "O=CCc1ccccc1",
                               "COc1ccc(CCc2ccc(OCC)cc2)cc1", "COc1ccc(COCc2ccc(C#N)cc2)cc1"])
def test_other_reactive_sites(s):
    result = predict_reaction(s, "Br2/FeBr3")
    assert not result["candidates"].empty and not result["favored_groups"] and not result["minor_groups"]


def test_luche_unsupported_second_site():
    result = predict_reaction("C=CC(=O)CCC=O", "Luche")
    assert not result["favored_groups"] and not result["minor_groups"]
    assert any("Several groups" in note for note in result["notes"])
