"""Ortho carbon transfer and reductive removal of the methylthio group."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


TRANSFER = "aniline ortho methylthiomethylation"
RELEASE = "benzyl methyl sulfide desulfurization"


def test_organic_syntheses_56_15_connectivity_and_carbon_sources():
    # Gassman and Gruetzmacher, DOI 10.15227/orgsyn.056.0015
    start = "CCOC(=O)c1ccc(N)cc1"
    middle = "CCOC(=O)c1ccc(N)c(CSC)c1"
    target = "CCOC(=O)c1ccc(N)c(C)c1"
    options = dict(carbon_stock=True, stock_only=True, max_steps=2, forward_depth=2,
                   max_nodes=60, top=1, show=False)
    plan = octk.plan_retrosynthesis(target, [start, "CSC"], **options)
    first, last = plan["steps"].itertuples()
    assert (first.reaction, first.product) == (TRANSFER, Chem.CanonSmiles(middle))
    assert (last.reaction, last.product) == (RELEASE, Chem.CanonSmiles(target))
    assert last.coproducts == ("C",)
    assert Counter(x[1] for x in last.route_origins.values()) == {Chem.CanonSmiles(start): 9, "CSC": 1}
    assert not octk.plan_retrosynthesis(target, [start, "CS(=O)C"], **options)["found"]


@pytest.mark.parametrize("donor", ["[13CH3]SC", "CS[13CH3]"])
def test_two_sites_and_two_donor_orientations(donor):
    mol = Chem.MolFromSmiles("Nc1cc(F)ccc1")
    rings = ("c1c(N)cccc1F", "c1ccc(F)cc1N")
    expected = {}
    for ring in rings:
        expected[Chem.CanonSmiles("CS[13CH2]" + ring)] = ("C", Chem.CanonSmiles("[13CH3]" + ring))
        expected[Chem.CanonSmiles("[13CH3]SC" + ring)] = (Chem.CanonSmiles("C" + ring), "[13CH4]")
    for source in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(source, TRANSFER, donor, explain=True)
        assert set(report["outcomes"]) == {(x,) for x in expected}
        assert not report["major_outcomes"]
        for row in report["ranked_outcomes"]:
            intermediate, = row["products"]
            refs, = row["why"]["changes"]["product_origins"]
            assert sorted(i for partner, i in refs if partner == 1) == [0, 1, 2]
            result = octk.reaction_outcomes(intermediate, RELEASE)
            assert result["outcomes"] == [tuple(sorted(expected[intermediate]))]
            assert any(cut["forward_reaction"] == TRANSFER and cut["forward_status"] == "exact_match"
                       and set(cut["precursors"]) == {Chem.MolToSmiles(mol), Chem.CanonSmiles(donor)}
                       for cut in octk.retrosynthesis(intermediate, return_details=True))


@pytest.mark.parametrize("donor", ["CS(=O)C", "CS", "CCSC", "CSC.O", "C[S+](C)C", "CSSC"])
def test_reject_substituted_oxidized_or_mixed_donor(donor):
    assert not octk.reaction_outcomes("Nc1ccccc1", TRANSFER, donor)["outcomes"]


@pytest.mark.parametrize("source", [
    "Nc1c(C)cccc1C", "CNc1ccccc1", "Nc1ccncc1", "CC(=O)Nc1ccccc1",
    "Nc1ccc(N)cc1", "Nc1ccc(OC)cc1", "Nc1ccc(SC)cc1", "Nc1ccc(O)cc1",
])
def test_unsupported_aniline_or_closed_ortho_sites(source):
    assert not octk.reaction_outcomes(source, TRANSFER, "CSC")["outcomes"]


@pytest.mark.parametrize("source", [
    "CSc1ccccc1", "CSCCc1ccccc1", "CS(=O)Cc1ccccc1", "CSCc1ccc(Br)cc1",
    "CSCc1ccc(C#N)cc1", "CSCc1ccc(C=C)cc1", "CSCc1ccc(CSC)cc1", "CSCc1ccccc1.C",
])
def test_desulfurization_requires_benzyl_sulfide_and_compatible_substrate(source):
    assert not octk.reaction_outcomes(source, RELEASE)["outcomes"]
