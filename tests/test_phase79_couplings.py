"""Carbon transfer, workup and stereochemical controls for the new profiles."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("source,partner,key,product", [
    ("CC=O", "BrCC=C", "Zn", "C=CCC(C)O"),
    ("O=C1CCCCC1", "C=C(C)CI", "Zn", "C=C(C)CC1(O)CCCCC1"),
    (r"O=CCC/C=C\I", None, "CrCl2/NiCl2", "OC1C=CCC1"),
    (r"CC(=O)CCC/C=C(\Br)C/C=C\CC", None, "CrCl2, NiCl2", r"CC/C=C\CC1=CCCCC1(C)O"),
])
def test_metal_transfer_preserves_remote_geometry(source, partner, key, product):
    m = Chem.MolFromSmiles(source)
    for start in Chem.MolToRandomSmilesVect(m, 6, randomSeed=19):
        r = predict_reaction(start, key, second=partner)
        assert r["candidates"].products.tolist() == [(Chem.CanonSmiles(product),)]
        audit, = r["audit"]["independent"]
        assert audit["mechanism"] == audit["net_balance"] == "pass"
        assert audit["stereo"] != "fail" and not r["favored_groups"]
    sites = r["candidates"].iloc[0].sites
    sites[3], sites[4] = sites[4], sites[3]
    inputs = [Chem.MolFromSmiles(start)] + ([Chem.MolFromSmiles(partner)] if partner else [])
    assert _verify(r, inputs)[0]["mechanism"] == "fail"


@pytest.mark.parametrize("start,key,partner", [
    ("O=CCC/C=C/I", "CrCl2/NiCl2", None),
    (r"O=CC/C=C\Br", "CrCl2/NiCl2", None),
    ("CC(=O)OC", "Zn", "BrCC=C"),
    ("CC=O", "Zn", "BrCC=CC"),
    ("CC=O", "Zn", "BrCC=C.O"),
    ("C=CC=CC=C", "Diels-Alder", "C=C"),
    ("C=C1C=CCCC1", "Diels-Alder", "C=C"),
    ("C=CC=C", "Diels-Alder", "C=CC=C"),
])
def test_unsupported_couplings(start, key, partner):
    assert predict_reaction(start, key, second=partner)["candidates"].empty


def test_thermal_cycloaddition_preserves_alkene_geometry():
    sets = []
    for alkene, count in (("C/C=C/C", 2), (r"C/C=C\C", 1)):
        g = generate_mechanism("C=CC=C", "Diels-Alder", second=alkene, show=False)
        steps = g["steps"]
        assert len(steps) == count and steps.independent_electrons.eq("pass").all()
        sets.append(set(steps.after.map(Chem.CanonSmiles)))
    assert sets[0].isdisjoint(sets[1])


@pytest.mark.parametrize("ester,alcohols", [
    ("CC(=O)OCC", "CCO.CCO"),
    ("CC(=O)O[C@@H](C)CC", "CCO.O[C@@H](C)CC"),
    ("O=C1OCCC1", "OCCCCO"),
])
def test_two_hydrides_then_two_protons(ester, alcohols):
    steps = generate_mechanism(ester, "LiAlH4", show=False)["steps"]
    assert len(steps) == 5 and steps.independent_electrons.eq("pass").all()
    assert Chem.MolFromSmiles(steps.iloc[1].after).HasSubstructMatch(Chem.MolFromSmarts("[CH]=O"))
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(
        alcohols + ".[AlH3].[AlH3].[OH-].[OH-]")


def test_lithium_alkoxide_precedes_workup():
    steps = generate_mechanism("CC=O", "RLi", second="CC[Li]", show=False)["steps"]
    assert steps.independent_electrons.eq("pass").all()
    assert steps.after.map(Chem.CanonSmiles).tolist() == [
        Chem.CanonSmiles(s) for s in ("CCC(C)[O-].[Li+].[OH3+]", "CCC(C)O.[Li+].O")]


@pytest.mark.parametrize("start,key,partner,intermediate,final", [
    ("CCC(=O)Cl", "LiAlH4", None, "CCC=O", "CCCO.[Cl-].[OH-].[AlH3].[AlH3]"),
    ("CC(=O)Cl", "Grignard", "CC[Mg]Br", "CCC(C)=O",
     "CCC(C)(O)CC.[Cl-].O.[Mg+][Br].[Mg+][Br]"),
    ("CC(=O)O[C@H](C)CC", "Grignard", "CC[Mg]I", "CCC(C)=O",
     "CCC(C)(O)CC.O[C@H](C)CC.O.O.[Mg+][I].[Mg+][I]"),
])
def test_acyl_collapse_then_second_transfer(start, key, partner, intermediate, final):
    r = predict_reaction(start, key, second=partner)
    assert r["audit"]["independent"][0]["mechanism"] == "pass"
    steps = generate_mechanism(start, key, second=partner, show=False)["steps"]
    assert steps.independent_electrons.eq("pass").all()
    assert Chem.CanonSmiles(intermediate) in Chem.CanonSmiles(steps.iloc[1].after).split(".")
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(final)
    r["candidates"].at[0, "products"] = (intermediate,)
    inputs = [Chem.MolFromSmiles(start)] + ([Chem.MolFromSmiles(partner)] if partner else [])
    assert _verify(r, inputs)[0]["mechanism"] == "fail"


@pytest.mark.parametrize("start,amine", [
    ("CCC(=O)N", "CCCN"),
    ("CC(=O)N[C@H](C)CC", "CCN[C@H](C)CC"),
    ("O=C1NCCC1", "C1CCNC1"),
])
def test_amide_oxygen_leaves_without_breaking_carbon_nitrogen(start, amine):
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 3, randomSeed=79):
        report = predict_reaction(drawing, "LiAlH4")
        assert report["audit"]["independent"][0]["mechanism"] == "pass"
        steps = generate_mechanism(drawing, "LiAlH4", show=False)["steps"]
        assert len(steps) == 6 and steps.independent_electrons.eq("pass").all()
        assert "[H][H]" in steps.iloc[0].after.split(".")
        assert Chem.MolFromSmiles(steps.iloc[3].after).HasSubstructMatch(Chem.MolFromSmarts("[CH]=N"))
        assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(
            amine + ".[AlH3-]O[AlH3-].[AlH3].[H][H].[OH-]")


def test_no_nh_deprotonation_for_tertiary_amides_or_urea_reduction_by_analogy():
    report = generate_mechanism("CC(=O)N(C)C", "LiAlH4", show=False)
    assert report["candidates"].products.tolist() == [("CCN(C)C",)]
    assert report["steps"].empty
    assert predict_reaction("O=C(N)N", "LiAlH4")["candidates"].empty
