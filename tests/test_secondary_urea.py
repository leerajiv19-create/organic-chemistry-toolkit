"""Track both nitrogen identities and require actual masked intermediates."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._nitrogen_assembly import _SECONDARY_UREA


MASKED = "CC(C)(C)OC(=O)N1CCNC(=O)C1"
DONOR = "CCN=C=O"
FEEDS = [MASKED, "C=CCBr", DONOR]
TARGET = "C=CCN1CCN(C(=O)NCC)CC1=O"
STEPS = ("lactam N-alkylation", "Boc deprotection", _SECONDARY_UREA)


def plan(target=TARGET, stock=FEEDS, depth=3, **options):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=depth, max_nodes=30, first_match=True,
        stock_only=True, carbon_stock=True, strict_stereo=True,
        review_competition=True, show=False, **options)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_labelled_urea_in_both_directions(tag):
    amine = "C[15NH]CC"
    donor = f"C[C{tag}H](F)CN=[13C]=[18O]"
    target = Chem.CanonSmiles(f"C[C{tag}H](F)CN[13C](=[18O])[15N](C)CC")
    mol = Chem.MolFromSmiles(amine)
    for feed in (mol, Chem.RenumberAtoms(mol, [3, 2, 1, 0])):
        report = octk.reaction_outcomes(feed, _SECONDARY_UREA, donor)
        assert report["outcomes"] == [(target,)]
        assert not report["major_outcomes"]
    route = plan(target, [amine, donor], 1, forward_depth=0)
    step, = route["steps"].itertuples()
    assert step.reaction == _SECONDARY_UREA and step.check == "exact_match"
    assert step.inputs == tuple(map(Chem.CanonSmiles, (amine, donor)))
    opposite = donor.replace(tag, "@@" if tag == "@" else "@")
    assert not plan(target, [amine, opposite], 1)["found"]
    assert not plan(target, [amine, donor.replace("[13C]", "C")], 1)["found"]


@pytest.mark.parametrize("amine", [
    "CN", "CN(C)C", "C[NH2+]C", "CNc1ccccc1", "CC(=O)NC", "O=C1NCCC1",
    "CCOC(=O)NC", "CNS(=O)(=O)C", "CNCCO", "CNCCS", "NCCNC", "C1CNCCN1",
    "CNCCBr", "CNCC=O", "CNCC(=O)Cl", "CNC.O", MASKED,
])
def test_not_a_free_unique_dialkylamine(amine):
    assert not octk.reaction_outcomes(amine, _SECONDARY_UREA, DONOR)["outcomes"]


@pytest.mark.parametrize("donor", [
    "CCN=C=S", "CCOC#N", "CCNC=O", "CCN=C=O.O", "O=C=Nc1ccccc1",
    "O=C=NCCN=C=O", "O=C=NCCO", "O=C=NCCNC", "O=C=NCCN", "CC(=O)N=C=O",
])
def test_wrong_or_competing_donor(donor):
    assert not octk.reaction_outcomes("CNC", _SECONDARY_UREA, donor)["outcomes"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_alkylate_lactam_before_releasing_other_nitrogen(mode):
    route = plan(search=mode)
    first, second, last = route["steps"].itertuples()
    assert (first.reaction, second.reaction, last.reaction) == STEPS
    assert first.product == Chem.CanonSmiles("C=CCN1CCN(C(=O)OC(C)(C)C)CC1=O")
    assert second.inputs == (first.product,)
    assert "Remove the Boc group" in second.rationale
    assert last.inputs == ("C=CCN1CCNCC1=O", DONOR)
    assert last.product == Chem.CanonSmiles(TARGET) and not last.coproducts
    assert "free base" in str(last.cautions)
    assert Counter(x[1] for x in last.route_origins.values()) == {MASKED: 4, "C=CCBr": 3, DONOR: 3}


@pytest.mark.parametrize("options", [
    {"depth": 2}, {"stock": FEEDS[1:]}, {"stock": FEEDS[:2]},
    {"stock": [MASKED, "CCBr", DONOR]}, *({"exclude": [name]} for name in STEPS),
])
def test_no_free_mask_or_hidden_partner(options):
    assert not plan(**options)["found"]
