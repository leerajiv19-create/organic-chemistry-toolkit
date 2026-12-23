"""Transfer checks for complete labels, competition, reaction extent and stereochemistry."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._reaction_sites import _site_guide


@pytest.mark.parametrize("start,label,expected", [
    ("CCCC#C", "disiamylborane then hydroxide, hydrogen peroxide", "CCCCC=O"),
    ("CCCC#C", "1) (sia)2BH 2) alkaline peroxide", "CCCCC=O"),
    ("CC#CCCC", "ammonia, sodium(0)", "C/C=C/CCC"),
    ("CCCC#C", "sodium amide then CH3CH2I", "CCCC#CCC"),
    ("CCC1CO1", "1) MeMgCl, THF 2) mild acidic workup", "CCC(O)CC"),
    ("OC(=O)CCC(C)O", "cat. sulfuric acid", "CC1CCC(=O)O1"),
    ("Clc1ccc([N+]#N)cc1", "water, heat", "Oc1ccc(Cl)cc1"),
])
def test_supported_endpoints(start, label, expected):
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 3, randomSeed=85):
        report = predict_reaction(s, label)
        assert report["favored_groups"] == [(Chem.CanonSmiles(expected),)]
        for row in report["candidates"].itertuples():
            _site_guide(row)


@pytest.mark.parametrize("bad", ["H2 / Pt(II)", "Br2 hν acid", "NBS heat peroxide",
                                 "alkaline peroxide then (sia)2BH", "NC⁻ Na⁺ K⁺"])
def test_incomplete_or_conflicting_condition_labels(bad):
    with pytest.raises(ValueError):
        predict_reaction("CCCC#C", bad)


def test_fused_junction_requires_opposite_faces():
    for a, b in [("@", "@@"), ("@@", "@")]:
        trans = f"Br[C{a}]12[C{b}H](CCCC1)CCC2"
        cis = f"Br[C{a}]12[C{a}H](CCCC1)CCC2"
        assert predict_reaction(trans, "NaOMe")["favored_groups"] == [("C1CCC2=C(C1)CCC2",)]
        assert not predict_reaction(cis, "NaOMe")["favored_groups"]


def test_catalytic_dehydration_convergence():
    start = "CCC(O)C(C)C"
    result = predict_reaction(start, "H2SO4 (catalytic amount)")
    assert result["favored_groups"] == [("CCC=C(C)C",)]
    rows = result["candidates"]
    assert {c["alcohol_shift"] for c in rows[rows["rank"] == "favored"].changes} == {False, True}
    assert all(sorted(c["coproducts"]) == ["O", "[OH3+]"] for c in rows.changes)
    assert not predict_reaction(start, "catalytic sulfuric acid", solvent="water")["favored_groups"]


@pytest.mark.parametrize("label", [
    "H2, Pt(II)", "Pt(0), H2, poison", "Na+, NH3", "CH3O- Na+ K+",
    "H2O2/NaOH then Sia2BH", "NaNH2 then ethyl bromide then HBr",
    "EtMgBr, ether, THF then mild acid", "H2SO4 catalytic then unknown",
])
def test_incomplete_or_inconsistent_labels(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CCC#C", label)


def test_grignard_order_and_partner_conflicts():
    t = "MeMgBr, ether then mild H3O+"
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("CCC1CO1", t, solvent="water")
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("CCC1CO1", t, second="EtMgBr")
    for label, second in [(t, None), ("RMgX then aqueous workup (epoxide)", "MeMgBr")]:
        r = generate_mechanism("CCC1CO1", label, second=second, show=False)
        assert r["steps"].independent_electrons.tolist() == ["pass", "pass"]
        report = predict_reaction("CCC1CO1", label, second=second)
        assert report["audit"]["independent"][0]["net_balance"] == "pass"


def test_water_context_and_temperature():
    diazo = "N#[N+]c1ccccc1"
    assert predict_reaction(diazo, "water", temperature=3)["candidates"].empty
    assert predict_reaction(diazo, "water", temperature=60)["favored_groups"] == [("Oc1ccccc1",)]
    assert not predict_reaction("CC(=O)O", "water")["favored_groups"]
    assert not predict_reaction("OC(=O)CCCO", "catalytic acid", solvent="water")["favored_groups"]


@pytest.mark.parametrize("label", ["water, heat", "heat, water", "H2O, Δ", "H2O/heat"])
def test_hot_water_depends_on_substrate(label):
    assert predict_reaction("N#[N+]c1ccccc1", label)["favored_groups"] == [("Oc1ccccc1",)]
    assert predict_reaction("CCC(Br)C", label)["candidates"].products.tolist() == [("CCC(C)O",)]
    assert predict_reaction("CC(=O)O", label)["candidates"].empty


@pytest.mark.parametrize("label", ["DMF, K⁺ −CN", "DMF, NC⁻ Na⁺", "N≡C⁻ K⁺ in DMF", "DMF/NaCN"])
def test_charged_cyanide_orientation_and_medium(label):
    r = predict_reaction("CC[C@H](Br)C", label)
    assert r["resolved_solvent"].lower() == "dmf"
    assert r["favored_groups"] == [(Chem.CanonSmiles("CC[C@@H](C#N)C"),)]
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCBr", label, solvent="water")
    assert not predict_reaction("CCC#CC=C", "9-BBN/H2O2")["favored_groups"]
    assert not predict_reaction("CCC#C", "NaNH2 then alkyl halide", second="CC(C)CBr")["favored_groups"]


def test_mirror_faces_and_competing_sites():
    pair = predict_reaction("CCC1=C(CC)CCCC1", "platinum(0), hydrogen", enumerate_faces=True)
    assert pair["candidates"].products.tolist() == [(Chem.CanonSmiles("CC[C@H]1CCCC[C@H]1CC"),)]
    ketone = predict_reaction("C=CCCC(=O)C", "NaBH4", enumerate_faces=True)
    assert set(ketone["favored_groups"]) == {(Chem.CanonSmiles(f"C=CCC[C{h}H](O)C"),) for h in ("@", "@@")}
    assert not predict_reaction("C=CC(=O)C", "NaBH4", enumerate_faces=True)["favored_groups"]


def test_alkoxide_competition_and_beta_branching():
    r = predict_reaction("CC(C)C(Br)CC", "Na+ CH3O-")
    assert r["favored_groups"] == [("CCC=C(C)C",)]
    assert r["minor_groups"] == [("CC=CC(C)C",)]
    assert "SN2" in set(r["candidates"].mechanism)
    assert not predict_reaction("CCC(Br)CC", "NaOMe")["favored_groups"]
    assert not predict_reaction("CC(C)C(Br)CC", "NaOMe", temperature=-10)["favored_groups"]


def test_direct_and_shifted_solvolysis_are_separate():
    for hand in ("@", "@@"):
        s = f"BrC1[C{hand}H](CC)CCCC1"
        r = predict_reaction(s, "ethanol", enumerate_faces=True)
        direct = r["candidates"].query("template == 'cyclic direct capture'")
        assert set(direct.products) == {(Chem.CanonSmiles(f"CCO[C{face}H]1[C{hand}H](CC)CCCC1"),)
                                        for face in ("@", "@@")}
        assert "cyclic hydride shift capture" in set(r["candidates"].template)
        assert not r["favored_groups"]
        assert all(a["mechanism"] == "pass" for a in r["audit"]["independent"])
        steps = generate_mechanism(s, "ethanol", enumerate_faces=True, show=False)["steps"]
        assert steps.path.nunique() == len(r["candidates"])
        assert steps.verified.all() and set(steps.independent_electrons) == {"pass"}


def test_hydration_assigns_only_new_centers_and_replays_both_steps():
    r = generate_mechanism("CCC(C)=CC", "catalytic sulfuric acid, water", enumerate_faces=True, show=False)
    assert r["candidates"].query("rank == 'favored'").products.tolist() == [("CCC(C)(O)CC",)]
    assert set(r["steps"].independent_electrons) == {"pass"}
    assert len(r["steps"]) == 3 * len(r["candidates"])
