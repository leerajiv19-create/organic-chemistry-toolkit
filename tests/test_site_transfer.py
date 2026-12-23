import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit import _imine_ring
from organic_chemistry_toolkit._aromatic_preference import _aryl_ester_para
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("start,label,expected", [
    ("NC[C@H](C)CC=O", "cat. TsOH", "C[C@@H]1CC=NC1"),
    ("NCCCCC(=O)CC", "HCl (cat.)", "CCC1=NCCCC1"),
    ("NCCCC=O", "catalytic acid", "C1=NCCC1"),
])
def test_tethered_condensation(start, label, expected):
    mol = Chem.MolFromSmiles(start)
    for text in Chem.MolToRandomSmilesVect(mol, 4, randomSeed=35):
        result = kit.predict_reaction(text, label)
        assert result["favored_groups"] == [(Chem.CanonSmiles(expected),)]
        audit, = result["audit"]["independent"]
        assert audit["mechanism"] == audit["net_balance"] == "pass"
        steps = kit.generate_mechanism(text, label, show=False)["steps"]
        assert steps.independent_electrons.tolist() == ["pass"] * 6
        assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
        assert Chem.CanonSmiles(steps.after.iloc[-1]) == Chem.CanonSmiles(expected + ".O.[OH3+]")
        row, = result["candidates"].itertuples()
        wrong = row._replace(sites={**row.sites, 1: row.sites[2]})
        assert _imine_ring._endpoint(Chem.MolFromSmiles(text), wrong)[0] is None


@pytest.mark.parametrize("start", ["NCCC=O", "NCCCCCC=O", "CNCCCC=O", "NCCCC(=O)O", "NCCCC(=O)CC=O"])
def test_condensation_requires_one_compatible_pair(start):
    assert kit.predict_reaction(start, _imine_ring._KEY)["candidates"].empty


def test_bulk_water_blocks_condensation():
    assert kit.predict_reaction("NCCCC=O", "HCl (cat.)", solvent="water")["candidates"].empty


@pytest.mark.parametrize("start,label,top", [
    ("CC(C)=CCC#C", "1 equiv HBr", "C#CCCC(C)(C)Br"),
    ("C#CCCC=C(C)CC", "HBr", "C#CCCCC(Br)(C)CC"),
    ("O=C(Oc1c(C)cccc1C)c1ccccc1", "HNO3/H2SO4", "Cc1cc([N+](=O)[O-])cc(C)c1OC(=O)c1ccccc1"),
])
def test_compare_sites_before_ranking(start, label, top):
    for text in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 6, randomSeed=48):
        result = kit.predict_reaction(text, label)
        assert result["favored_groups"] == [(Chem.CanonSmiles(top),)]
        assert result["minor_groups"]
        assert set(result["minor_groups"]) == set(result["candidates"].products) - set(result["favored_groups"])


def test_withhold_site_preference_outside_scope():
    for text in ("C#CC=C(C)C", "C#CCCC=CC"):
        result = kit.predict_reaction(text, "HBr")
        assert not result["favored_groups"] and not result["minor_groups"]
    for text in ("O=C(Oc1ccccc1)c1ccccc1", "COc1ccc(C(=O)Oc2c(C)cccc2C)cc1"):
        assert _aryl_ester_para(Chem.MolFromSmiles(text)) is None


@pytest.mark.parametrize("start,label", [
    ("CC(C)=CCC#C", "HBr"), ("Cc1ccccc1", "SO3/H2SO4"), ("Cc1ccccc1", "HNO3/H2SO4"),
])
def test_site_review_rejects_wrong_isomer_even_at_same_formula(start, label):
    report = kit.predict_reaction(start, label)
    rows = report["candidates"]
    assert len(rows) > 1 and all(a["mechanism"] == "pass" for a in report["audit"]["independent"])
    rows.at[rows.index[0], "products"] = rows.products.iloc[-1]
    bad = _verify(report, [Chem.MolFromSmiles(start)])[0]
    assert bad["atoms"] == "pass" and bad["mechanism"] == "fail"


def test_locants_stay_with_partner():
    reports = [kit.predict_reaction("C=C/C(N)=C/C", label) for label in (
        "3,3,3-trifluoroprop-1-ene, heat", "heat, 3,3,3-trifluoro-1-propene", "CH2=CHCF3, heat")]
    for report in reports:
        assert len(report["reactivity"]["components"]) == 2
        assert report["candidates"].products.tolist() == reports[0]["candidates"].products.tolist()
        assert len(report["candidates"]) == 8 and not report["favored_groups"]


def test_acid_quench_does_not_decide_ketal_hydrolysis():
    result = kit.predict_reaction("CC(=O)CCC1(C)OCCO1", "1. EtMgBr 2. H3O+")
    assert not result["favored_groups"]
    assert {c["ketal_workup"] for c in result["candidates"].changes} == {"retained", "hydrolyzed"}
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in result["audit"]["independent"])


def test_anion_both_terminal_orientations():
    start = r"C/C=C/C=C(C(F)(F)F)\[CH-]C"
    report = kit.predict_reaction(start, "Δ")
    assert len(report["candidates"]) == 4 and not report["favored_groups"]
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in report["audit"]["independent"])
    assert kit.generate_mechanism(start, "Δ", show=False)["steps"].independent_electrons.tolist() == ["pass"] * 4
