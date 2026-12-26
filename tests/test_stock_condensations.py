from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


OXAZOLE = "Robinson-Gabriel oxazole cyclodehydration"
PICOLINE = "picoline addition to an aromatic aldehyde"
ISOBUTENE = "tert-butyl ester formation with isobutene"
DICARBONATE = "tert-butyl ester formation with di-tert-butyl dicarbonate"
BOC2O = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
ACID = "C[C@H](F)CC(=O)O"
ESTER = ACID + "C(C)(C)C"
PIC = "[13CH3]c1ccncc1"
ALDEHYDE = "[18O]=[13CH]c1ccc(F)cc1"
ALCOHOL = "[18OH][13CH]([13CH2]c1ccncc1)c1ccc(F)cc1"


def _plan(target, *stock):
    return octk.plan_retrosynthesis(target, list(stock), max_steps=1, forward_depth=0,
                                    stock_only=True, carbon_stock=True, show=False)


@pytest.mark.parametrize("reaction,stock,target,byproducts", [
    (OXAZOLE, ("CCC(=O)NC(C)C(=O)c1ccccc1",), "CCc1nc(C)c(-c2ccccc2)o1", ("O",)),
    (PICOLINE, (PIC, ALDEHYDE), ALCOHOL, ()),
    (ISOBUTENE, (ACID, "C=C(C)C"), ESTER, ()),
    (DICARBONATE, (ACID, BOC2O), ESTER, ("CC(C)(C)O", "O=C=O", "O=C=O")),
])
def test_one_step_exact_replay_and_carbon_sources(reaction, stock, target, byproducts):
    step, = _plan(target, *stock)["steps"].itertuples()
    assert step.reaction == reaction
    assert step.forward_product == Chem.CanonSmiles(target)
    assert Counter(step.coproducts) == Counter(byproducts)
    assert set(step.inputs) == {Chem.CanonSmiles(s) for s in stock}
    assert set(step.route_origins) == {
        a.GetIdx() for a in Chem.MolFromSmiles(step.forward_product).GetAtoms()
        if a.GetAtomicNum() == 6
    }
    sources = Counter(s for _, s, _ in step.route_origins.values())
    assert set(sources) == set(step.inputs)
    if reaction in (ISOBUTENE, DICARBONATE):
        assert sources[Chem.CanonSmiles(stock[1])] == 4


@pytest.mark.parametrize("target,stock", [
    (ESTER, (ACID,)),
    (ESTER, (ACID, "CC=CC")),
    (ESTER, ("C[C@@H](F)CC(=O)O", BOC2O)),
    (ESTER, ("CC(F)CC(=O)O", "C=C(C)C")),
    (ALCOHOL, ("Cc1ccncc1", ALDEHYDE)),
    (ALCOHOL, (PIC, "O=[13CH]c1ccc(F)cc1")),
    (ALCOHOL, ("[13CH3]c1ccccn1", ALDEHYDE)),
    (ALCOHOL.replace("[13CH]", "[13C@H]"), (PIC, ALDEHYDE)),
    ("CCc1ncc(C)o1", ("CC(=O)NCC(=O)CC",)),
])
def test_wrong_or_incomplete_stock_cannot_supply_exact_target(target, stock):
    assert not _plan(target, *stock)["found"]


@pytest.mark.parametrize("alpha,ring", [
    ("C", "c"), ("[13CH2]", "[13cH]"), ("C(C)", "c(C)"),
    ("[C@H](C)", "c(C)"), ("[C@@H](C)", "c(C)"),
])
def test_cyclization_erases_only_c4_configuration(alpha, ring):
    substrate = f"CC[C@H](F)C(=[18O])N{alpha}C(=[17O])c1ccccc1"
    product = f"CC[C@H](F)c1n{ring}c(-c2ccccc2)[18o]1"
    outcome, = octk.reaction_outcomes(substrate, OXAZOLE)["outcomes"]
    assert set(outcome) == {Chem.CanonSmiles(product), "[17OH2]"}


@pytest.mark.parametrize("ring", ["c1ccncc1", "c1ncccc1"])
def test_picolyl_addition_has_no_assigned_face_or_preference(ring):
    report = octk.reaction_outcomes("[13CH3]" + ring, PICOLINE, ALDEHYDE)
    assert report["outcomes"] == [(Chem.CanonSmiles(ALCOHOL.replace("c1ccncc1", ring)),)]
    assert not report["major_outcomes"]


def test_picoline_faces_do_not_assign_remote_hand():
    result = octk.reaction_outcomes("Cc1ccccn1", PICOLINE, "O=Cc1ccc(OC(F)CC)cc1",
                                    enumerate_faces=True)
    assert set(result["product_outcomes"]) == {
        (Chem.CanonSmiles(f"O[C{hand}H](Cc1ccccn1)c1ccc(OC(F)CC)cc1"),)
        for hand in ("@", "@@")}
    assert not result["major_outcomes"]


def test_isobutene_preserves_acid_oxygen_and_terminal_carbon():
    report = octk.reaction_outcomes("CC(=O)[18OH]", ISOBUTENE, "[13CH2]=C(C)C")
    assert report["outcomes"] == [(Chem.CanonSmiles("CC(=O)[18O]C(C)(C)[13CH3]"),)]


@pytest.mark.parametrize("substrate", [
    "CCC(=O)N(C)CC(=O)C", "CCC(=O)NC(C)(C)C(=O)C",
    "CCC(=O)NCCC(=O)C", "CCC(=O)NCC(=O)OC",
    "CCC(=O)NCC(=O)C(=O)C", "CCC(=O)NCC(=O)CC(=O)C",
    "CCC(=O)NCC(=O)CCC(=O)C",
])
def test_oxazole_requires_single_eligible_ketone_and_alpha_amide(substrate):
    assert not octk.reaction_outcomes(substrate, OXAZOLE)["outcomes"]


@pytest.mark.parametrize("donor,acceptor", [
    ("Cc1cccnc1", ALDEHYDE), ("Cc1ccccc1", ALDEHYDE),
    ("Cc1cc(C)ccn1", ALDEHYDE), ("CCc1ccncc1", ALDEHYDE),
    (PIC, "CCC=O"), (PIC, "CC(=O)c1ccccc1"), (PIC, "O=Cc1ccc(O)cc1"),
    (PIC, "O=Cc1ccc(C=O)cc1"), (PIC, "O=Cc1ccc(Br)cc1"),
])
def test_picoline_activation_and_competing_sites(donor, acceptor):
    assert not octk.reaction_outcomes(donor, PICOLINE, acceptor)["outcomes"]


@pytest.mark.parametrize("reaction,donor", [(ISOBUTENE, "C=C(C)C"), (DICARBONATE, BOC2O)])
@pytest.mark.parametrize("acid", [
    "O=C(O)CCC(=O)O", "C=CCC(=O)O", "NCCC(=O)O", "OCCC(=O)O", "CCC(=O)[O-]",
])
def test_protection_rejects_competing_or_charged_substrates(reaction, donor, acid):
    assert not octk.reaction_outcomes(acid, reaction, donor)["outcomes"]


@pytest.mark.parametrize("reaction,acid,donor", [
    (ISOBUTENE, ACID, "C=C(C)CC"), (ISOBUTENE, ACID, "C=C(C)C.C"),
    (DICARBONATE, ACID, "CC(C)(C)OC(=O)OC(C)(C)C"),
    (DICARBONATE, ACID, BOC2O + ".C"),
    (DICARBONATE, "CC(=O)[18OH]", BOC2O),
    (DICARBONATE, ACID, BOC2O.replace("=O", "=[18O]", 1)),
])
def test_exact_ester_donor_and_no_formal_boc_oxygen_isotope_claim(reaction, acid, donor):
    assert not octk.reaction_outcomes(acid, reaction, donor)["outcomes"]
