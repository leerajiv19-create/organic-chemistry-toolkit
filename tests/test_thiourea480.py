"""Limiting heterocumulene capture and Hantzsch ring nitrogen assignments."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _thiourea480 as rules


def plan(target, feeds, depth=1):
    return octk.plan_retrosynthesis(
        target, feeds, stock_only=True, carbon_stock=True, strict_stereo=True,
        first_match=True, forward_depth=0, max_steps=depth, max_nodes=30, show=False,
    )


def atoms(group):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in group
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


@pytest.mark.parametrize("atom,element", [("S", "[34S]"), ("O", "[18O]")])
def test_limiting_capture_both_sites_and_exact_donor(atom, element):
    amine = "Nc1ccc(N)c(F)c1"
    donor = f"C[C@H](CC)[15N]=[13C]={element}"
    name = rules._CAPTURES[atom]
    group = f"C[C@H](CC)[15NH][13C](={element})N"
    targets = {Chem.CanonSmiles(group + ring) for ring in ("c1ccc(N)c(F)c1", "c1ccc(N)cc1F")}
    report = octk.reaction_outcomes(amine, name, donor)
    assert set(report["outcomes"]) == {(s,) for s in targets}
    assert not report["major_outcomes"]
    for target in targets:
        step, = plan(target, [donor, amine])["steps"].itertuples()
        assert step.reaction == name and step.selectivity == "unranked"
        assert step.check == "exact_match" and len(step.other_products) == 1
        assert not plan(target, [amine, donor.replace("@", "@@")])["found"]
        assert not plan(target, [amine, donor.replace("[13C]", "C")])["found"]


def test_isolate_mono_adduct_then_capture_remaining_amine():
    feeds = ["Nc1ccc(N)cc1", "S=C=Nc1ccc(Cl)cc1", "CCN=C=O"]
    first = octk.reaction_outcomes(feeds[0], rules._CAPTURES["S"], feeds[1])
    mono = Chem.CanonSmiles("Nc1ccc(NC(=S)Nc2ccc(Cl)cc2)cc1")
    assert first["outcomes"] == [(mono,)]
    target = Chem.CanonSmiles("CCNC(=O)Nc1ccc(NC(=S)Nc2ccc(Cl)cc2)cc1")
    second = octk.reaction_outcomes(mono, rules._CAPTURES["O"], feeds[2])
    assert second["outcomes"] == [(target,)] and not second["major_outcomes"]
    a, b = plan(target, feeds, 2)["steps"].itertuples()
    assert {a.reaction, b.reaction} == set(rules._CAPTURES.values())
    assert b.depends_on == (1,)
    assert Counter(v[1] for v in b.route_origins.values()) == dict(
        zip(map(Chem.CanonSmiles, feeds), (6, 7, 3)))
    assert not plan(target, feeds[:2], 2)["found"]


@pytest.mark.parametrize("atom,arm", [("S", "CC"), ("S", "c1ccccc1"), ("O", "c1ccccc1")])
def test_secondary_arylamine(atom, arm):
    amine, donor = "CNc1ccc(F)cc1", f"{atom}=C=N{arm}"
    target = Chem.CanonSmiles(f"CN(c1ccc(F)cc1)C(={atom})N{arm}")
    step, = plan(target, [amine, donor])["steps"].itertuples()
    assert step.reaction == rules._SECONDARY[atom]
    assert atoms(step.inputs) == atoms([target])


@pytest.mark.parametrize("amine,donor", [
    ("NC.NC", "CN=C=S"), ("Nc1ccc(N)cc1", "NCCN=C=S"),
    ("Nc1ccc(N)cc1", "O=C=NCCN=C=O"), ("NC(=S)NC", "CN=C=O"),
    ("Nc1ccc(N)cc1", "CCSC#N"), ("Nc1ccc(N)cc1", "CC(=O)N=C=S"),
    ("CN(C)c1ccccc1", "CN=C=S"), ("Nc1ccc([NH3+])cc1", "CCN=C=O"),
    ("Nc1ccc(N)cc1", "ClCCN=C=O"), ("Nc1ccc(N)cc1", "CCC#N"),
])
def test_nonpartners_and_competitors(amine, donor):
    for name in (*rules._CAPTURES.values(), *rules._SECONDARY.values()):
        assert not octk.reaction_outcomes(amine, name, donor)["outcomes"]


@pytest.mark.parametrize("x", ["Cl", "Br"])
def test_hantzsch_distinguishes_reversed_n_assignments(x):
    ketone = f"CCC(=O)[13CH2]{x}"
    donor = "C[15NH][13C](=[34S])Nc1ccccc1"
    name = rules._CLOSURES["2-organoiminothiazoline", x]
    targets = {Chem.CanonSmiles(s) for s in (
        "C[15N]=[13c]1[34s][13cH]c(CC)n1-c1ccccc1",
        "C[15n]1c(CC)[13cH][34s][13c]1=Nc1ccccc1",
    )}
    report = octk.reaction_outcomes(ketone, name, donor)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {tuple(sorted((s, "O", x))) for s in targets}
    for target in targets:
        step, = plan(target, [donor, ketone])["steps"].itertuples()
        assert step.reaction == name and step.selectivity == "unranked"
        assert atoms(step.inputs) == atoms([target, *step.coproducts])
        assert not plan(target, [ketone, donor.replace("[15NH]", "N")])["found"]


def test_amine_and_isothiocyanate_to_imino_ring():
    feeds = ["Nc1ccccc1", "CCN=[13C]=S", "CC(=O)CBr"]
    target = "CCN=[13c]1scc(C)n1-c1ccccc1"
    first, last = plan(target, feeds, 2)["steps"].itertuples()
    assert first.reaction == "aryl amine addition to alkyl isothiocyanate"
    assert last.reaction == rules._CLOSURES["2-organoiminothiazoline", "Br"]
    assert first.product in last.inputs and last.check == "exact_match"
    assert Counter(v[1] for v in last.route_origins.values()) == dict(
        zip(map(Chem.CanonSmiles, feeds), (6, 3, 3)))
    assert not plan(target, feeds[:1] + ["CCN=C=S", feeds[2]], 2)["found"]


def test_monoaryl_thiourea_both_connectivities_and_water():
    ketone, donor = "O=C(CBr)c1ccccc1", "NC(=S)Nc1ccc(F)cc1"
    for kind, target in (
        ("N-arylaminothiazole", "Fc1ccc(Nc2nc(-c3ccccc3)cs2)cc1"),
        ("3-substituted 2-iminothiazoline", "Fc1ccc(-n2c(-c3ccccc3)csc2=N)cc1"),
    ):
        name = rules._CLOSURES[kind, "Br"]
        report = octk.reaction_outcomes(ketone.replace("O", "[18O]"), name, donor)
        assert report["outcomes"] == [tuple(sorted((Chem.CanonSmiles(target), "[18OH2]", "Br")))]
        assert not report["major_outcomes"]
        step, = plan(target, [ketone, donor])["steps"].itertuples()
        assert step.reaction == name and "tautomer" in step.conditions
        assert step.selectivity == "unranked" and len(step.other_products) == 1
        assert Chem.CanonSmiles(target) not in step.other_products[0]


@pytest.mark.parametrize("ketone,donor", [
    ("CC(=O)CBr", "CNC(=O)NC"), ("CC(=O)CBr", "CN(C)C(=S)NC"),
    ("CC(=O)CBr", "CC(=S)N"), ("CC(=O)CBr", "NNC(=S)NC"),
    ("COC(=O)CCl", "CNC(=S)NC"), ("BrCC=O", "CNC(=S)NC"),
    ("CC(=O)CF", "NC(=S)Nc1ccccc1"),
])
def test_hantzsch_scope(ketone, donor):
    for name in rules._CLOSURES.values():
        assert not octk.reaction_outcomes(ketone, name, donor)["outcomes"]
