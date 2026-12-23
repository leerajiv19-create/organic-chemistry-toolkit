"""Task extent, formal ionic inventories and alternative stereochemical paths."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._ionic_event import _endpoint
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._reaction_sites import _site_guide
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


@pytest.mark.parametrize("source,expected", [
    ("O=C1OCCC1", "[Li+].[AlH3-]OC1OCCC1"),
    ("COC(=O)CC", "[Li+].COC(O[AlH3-])CC"),
    ("O=C1[C@@H](C)CCO1", "[Li+].[AlH3-]OC1[C@@H](C)CCO1"),
])
def test_first_hydride_preserves_lithium_and_ester_bond(source, expected):
    _, data = _parse_problem(f"Substrate: {source}\nReagent: LAH\nRequest: first step")
    r, text, _ = _worked_reaction(data)
    assert "LAH" in text and r["displayed_groups"] == [tuple(Chem.CanonSmiles(expected).split("."))]
    assert r["steps"].independent_electrons.tolist() == ["pass"]
    assert r["audit"]["paths"][0]["unspecified"] == 1
    assert "Al[" not in text
    assert kit.predict_reaction(source, "LAH")["candidates"].products.tolist() != r["displayed_groups"]
    r = kit.predict_reaction(source, data["reagent"], enumerate_faces=True)
    a, b = r["candidates"].itertuples()
    assert a.products != b.products
    assert all(path["unspecified"] == 0 for path in r["audit"]["paths"])
    assert "unspecified" not in a.verification
    assert all(v["configuration"] != "?" for v in kit.assign_rs(a.products[0]).values())
    assert all(v["stereo"] == v["net_balance"] == "pass" for v in r["audit"]["independent"])
    for bad in (a.products[:1], b.products, (a.products[0], "[Na+]")):
        assert _endpoint(Chem.MolFromSmiles(source), a._replace(products=bad), r["reagent"])[0] is None


@pytest.mark.parametrize("substrate", ["CC(N)=O", "CC(=O)O", "COC(=O)CCO", "COC(=O)CC(=O)OC"])
def test_first_hydride_needs_one_compatible_ester(substrate):
    with pytest.raises(ValueError):
        _parse_problem(f"Substrate: {substrate}\nReagent: LiAlH4\nRequest: first intermediate")


@pytest.mark.parametrize("acid,x", [("HBr", "Br"), ("HCl", "Cl")])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_exocyclic_faces_are_set_at_the_bond_forming_step(acid, x, tag):
    start = f"C=C1CC[C{tag}H](CC)C1"
    expected = {Chem.CanonSmiles(f"C[C{face}]1({x})CC[C{tag}H](CC)C1") for face in ("@", "@@")}
    report = kit.predict_reaction(start, acid, enumerate_faces=True)
    assert {s for s, in report["favored_groups"]} == expected
    assert not report["minor_groups"]
    steps = kit.generate_mechanism(start, acid, show=False, enumerate_faces=True)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 8
    for _, path in steps.groupby("path"):
        assert path.iloc[0].mapped_after == path.iloc[1].mapped_before


@pytest.mark.parametrize("size", [5, 6])
def test_cyclic_epoxide_opening_is_trans(size):
    chain = "C" * (size - 2)
    start = Chem.MolFromSmiles(f"C1{chain[1:]}[C@H]2O[C@H]21")
    expected = {Chem.CanonSmiles(f"CCC[C{a}H]1{chain}[C{b}H]1O") for a, b in (("@", "@@"), ("@@", "@"))}
    for m in (start, Chem.RenumberAtoms(start, list(reversed(range(size + 1))))):
        r = kit.generate_mechanism(m, "n-PrMgBr then HCl/H2O (mild)", show=False)
        assert {p for p, in r["candidates"].products} == expected
        assert all("attacks ring" in _site_guide(row) for row in r["candidates"].itertuples())
        assert r["steps"].independent_electrons.tolist() == ["pass"] * 4


@pytest.mark.parametrize("s", ["C1CCC2OC2C1", "C1CC[C@H]2O[C@@H]2C1", "OC1CC[C@H]2O[C@H]2C1"])
def test_unspecified_impossible_and_protic_epoxides(s):
    assert kit.predict_reaction(s, "MeMgCl")["candidates"].empty


def test_semi_stabilized_ylide_both_orientations():
    aldehyde = "O=Cc1ccc(Cl)cc1"
    donor = "[CH-](c1c(OC)cccc1OC)[P+](c1ccccc1)(c1ccccc1)c1ccccc1"
    for s, label in ((aldehyde, "(2,6-dimethoxybenzylidene)triphenylphosphorane"),
                     (donor, "4-chlorobenzaldehyde")):
        r = kit.predict_reaction(s, label)
        assert not r["favored_groups"] and not r["minor_groups"]
        assert {p for p, in r["candidates"].products} == {
            Chem.CanonSmiles("Clc1ccc(/C=C" + direction + "c2c(OC)cccc2OC)cc1") for direction in ("/", "\\")}
        assert all(v["stereo"] == v["net_balance"] == "pass" for v in r["audit"]["independent"])
        replay = kit.generate_mechanism(s, label, show=False)
        assert replay["steps"].independent_electrons.tolist() == ["pass"] * 4
    for bad in ("1-methyl", "2,3-methoxy", "2,2-dimethyl", "7-ethoxy"):
        with pytest.raises(ValueError):
            kit.predict_reaction(aldehyde, f"({bad}benzylidene)triphenylphosphorane")
