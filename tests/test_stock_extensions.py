"""Stock partner identity, isotope origin and stereo checks for the readiness batch."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._stock_extensions import (
    _DITHIANE, _FURAN, _HYDROXYMETHYL, _OXAZOLINE,
)


def plan(target, feeds, depth=1, **options):
    return octk.plan_retrosynthesis(
        target, feeds, max_steps=depth, max_nodes=30, first_match=True, stock_only=True,
        carbon_stock=True, strict_stereo=True, review_competition=True, show=False, **options)


def atoms(*group):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in group
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


@pytest.mark.parametrize("rule,first,second,expected", [
    (_DITHIANE, "CC=[18O]", "[34SH]C[13CH2]CS", ("CC1SC[13CH2]C[34S]1", "[18OH2]")),
    (_OXAZOLINE, "[15N]#[13C]c1ccccc1", "CC(C)(N)C[18OH]", ("CC1(C)C[18O][13C](c2ccccc2)=N1", "[15NH3]")),
    (_OXAZOLINE, "N#Cc1ccccc1", "CC(C)([15NH2])CO", ("CC1(C)COC(c2ccccc2)=[15N]1", "N")),
    (_HYDROXYMETHYL, "CC(C#N)c1ccccc1", "[13CH2]=[18O]", ("CC(C#N)([13CH2][18OH])c1ccccc1",)),
    (_FURAN, "Cc1ccco1", "CN(C)[13CH]=O", ("CNC", "Cc1ccc([13CH]=O)o1")),
])
def test_balanced_labelled_outcomes(rule, first, second, expected):
    expected = tuple(sorted(map(Chem.CanonSmiles, expected)))
    assert atoms(first, second) == atoms(*expected)
    mol = Chem.MolFromSmiles(second)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(first, rule, feed)
        assert report["outcomes"] == [expected] and not report["major_outcomes"]


@pytest.mark.parametrize("rule,first,second,target", [
    (_DITHIANE, "CC=O", "SCCCS", "CC1SCCCS1"),
    (_DITHIANE, "O=C1CCCCC1", "SC[13CH2]CS", "C1CCC2(CC1)SC[13CH2]CS2"),
    (_OXAZOLINE, "N#Cc1ccccc1", "NCCO", "c1ccc(C2=NCCO2)cc1"),
    (_OXAZOLINE, "N#Cc1ccccc1", "CC(C)(N)CO", "CC1(C)COC(c2ccccc2)=N1"),
    (_HYDROXYMETHYL, "CC(C)C#N", "[13CH2]=O", "CC(C)(C#N)[13CH2]O"),
    (_FURAN, "Cc1ccco1", "CN(C)[13CH]=O", "Cc1ccc([13CH]=O)o1"),
])
def test_exact_reverse_without_forward_queue(rule, first, second, target):
    step, = plan(target, [first, second], forward_depth=0)["steps"].itertuples()
    assert step.reaction == rule and step.check == "exact_match"
    assert Counter(step.inputs) == Counter(map(Chem.CanonSmiles, [first, second]))
    assert all(x[0] == "starting material" for x in step.route_origins.values())
    assert not plan(target, [first], forward_depth=0)["found"]


@pytest.mark.parametrize("carbonyl", ["CC(=O)O", "CC(=O)N", "CC(=O)Cl", "CC(=O)C=O", "C=CC=O"])
def test_no_acyl_substitution_or_competing_addition(carbonyl):
    assert not octk.reaction_outcomes(carbonyl, _DITHIANE, "SCCCS")["outcomes"]


@pytest.mark.parametrize("partner", ["SCCS", "SCCCCS", "SCCCO", "CSCCCS", "SCC(C)CS", "SCCCS.O"])
def test_dithiol_chain_must_be_complete(partner):
    assert not octk.reaction_outcomes("CC=O", _DITHIANE, partner)["outcomes"]


@pytest.mark.parametrize("nitrile,partner", [
    ("CC#N", "NCCO"), ("N#Cc1ccc(C#N)cc1", "NCCO"), ("N#Cc1ccccc1O", "NCCO"),
    *(("N#Cc1ccccc1", s) for s in ("NCCCO", "NCCOC", "CNCCO", "NCCN", "NCC(O)CO", "NCCO.O")),
])
def test_oxazoline_competitors_and_spacing(nitrile, partner):
    assert not octk.reaction_outcomes(nitrile, _OXAZOLINE, partner)["outcomes"]


@pytest.mark.parametrize("donor", ["CC#N", "CCC#N", "CC(C)(C)C#N", "CC(C#N)CO",
                                    "CC(C#N)CC=O", "CC(C#N)C#N", "CC(C#N)C#C"])
def test_methine_and_base_compatibility_required(donor):
    assert not octk.reaction_outcomes(donor, _HYDROXYMETHYL, "C=O")["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_labile_alpha_configuration_not_inherited(tag):
    feed = f"C[C{tag}H](C#N)C[C@H](F)C"
    target = "CC(C#N)(CO)C[C@H](F)C"
    assert octk.reaction_outcomes(feed, _HYDROXYMETHYL, "C=O")["outcomes"] == [(Chem.CanonSmiles(target),)]
    result = octk.reaction_outcomes(feed, _HYDROXYMETHYL, "C=O", enumerate_faces=True)
    assert set(result["product_outcomes"]) == {
        (Chem.CanonSmiles(f"C[C{face}](C#N)(CO)C[C@H](F)C"),) for face in ("@", "@@")}
    assert not result["major_outcomes"]


def test_furan_distinct_open_alpha_sites_without_preference():
    report = octk.reaction_outcomes("Cc1cocc1", _FURAN, "CN(C)C=O")
    assert set(report["outcomes"]) == {("CNC", Chem.CanonSmiles(s))
                                      for s in ("Cc1ccoc1C=O", "Cc1coc(C=O)c1")}
    assert not report["major_outcomes"]


@pytest.mark.parametrize("substrate,partner", [
    *(("Cc1ccco1", s) for s in ("CN(C)C=[18O]", "CN(C)C(C)=O", "CCN(CC)C=O", "CN(C)C(OC)OC")),
    *((s, "CN(C)C=O") for s in ("Cc1ccc(C)o1", "Oc1ccco1", "O=C(O)Cc1ccco1", "Cc1cccs1")),
])
def test_furan_scope_and_no_false_oxygen_provenance(substrate, partner):
    assert not octk.reaction_outcomes(substrate, _FURAN, partner)["outcomes"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_temporary_ester_does_not_create_free_material(mode):
    acid = "O=C(O)CCCc1ccco1"
    target = "O=Cc1ccc(CCCC(=O)O)o1"
    stock = [acid, "CCO", "CN(C)C=O"]
    route = plan(target, stock, 3, search=mode)
    protect, formyl, release = route["steps"].itertuples()
    assert [protect.reaction, formyl.reaction, release.reaction] == ["esterification", _FURAN, "ester hydrolysis"]
    assert release.coproducts == ("CCO",)
    assert Counter(x[1] for x in release.route_origins.values()) == {acid: 8, "CN(C)C=O": 1}
    assert not plan(target, stock, 2, search=mode)["found"]
    assert not plan(target, [acid, "CN(C)C=O"], 3, search=mode)["found"]
