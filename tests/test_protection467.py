"""One free alkylamine, explicit dicarbonate and exact reverse replay."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._explicit_transfers import _BOC_TRANSFER


BOC = "CC(C)(C)OC(=O)"
DONOR = BOC + "OC(=O)OC(C)(C)C"


@pytest.mark.parametrize("feed,bound", [
    ("NCC#N", "NCC#N"),
    ("NCCN(C)C", "NCCN(C)C"),
    ("NCCNC(=O)OCc1ccccc1", "NCCNC(=O)OCc1ccccc1"),
    ("N1CCN(C(=O)OC(C)(C)C)CC1", "N1CCN(C(=O)OC(C)(C)C)CC1"),
    ("NCc1nccnc1", "NCc1nccnc1"),
    ("N[C@H](CC(=O)N)C(=O)O", "N[C@H](CC(=O)N)C(=O)O"),
    ("[15NH2][C@@H](C)C(=O)O", "[15NH][C@@H](C)C(=O)O"),
    ("[15NH2][C@H](C)C(=O)O", "[15NH][C@H](C)C(=O)O"),
    ("[15NH]1CCC[C@H]1C(=O)O", "[15N]1CCC[C@H]1C(=O)O"),
    ("CC(C)[15NH]C(C)C", "[15N](C(C)C)C(C)C"),
])
def test_single_free_amine_round_trip(feed, bound):
    goal = Chem.CanonSmiles(BOC + bound)
    expected = tuple(sorted((goal, "CC(C)(C)O", "O=C=O")))
    mol = Chem.MolFromSmiles(feed)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        result = octk.reaction_outcomes(substrate, _BOC_TRANSFER, DONOR)
        assert result["outcomes"] == [expected]
    assert any(c["forward_reaction"] == _BOC_TRANSFER
               and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (feed, DONOR)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", [
    "NCCNC", "NCCNc1ccccc1", "NCCc1cc[nH]c1", "NCCNN", "NCCN=C",
    "CN(C)C", "CCNC(=O)C", "NC(=O)OC(C)(C)C", "Nc1ccccc1", "[NH3+]CC#N",
    "N[C@H](CS)C(=O)O", "N[C@H](CCCCN)C(=O)O", "NCCC(=O)O",
    "NCC(=O)Cl", "NCCBr", "NCC1CO1", "NCC=O", "NCCOC(=O)C=C",
    "NCC(O)CO", "NCc1ccc(O)cc1", "[2H]NCC#N",
])
def test_no_unsupported_site_or_competition(feed):
    assert not octk.reaction_outcomes(feed, _BOC_TRANSFER, DONOR)["outcomes"]


def test_acyclic_secondary_forward_transfer_keeps_label():
    goal = Chem.CanonSmiles(BOC + "[15N](C)CC#N")
    assert octk.reaction_outcomes("C[15NH]CC#N", _BOC_TRANSFER, DONOR)["outcomes"] == [
        tuple(sorted((goal, "CC(C)(C)O", "O=C=O")))]


def test_inverse_cannot_validate_selective_diamine_protection():
    cuts = octk.retrosynthesis(BOC + "NCCN", compatible_only=True, return_details=True)
    assert not any(c["forward_reaction"] == _BOC_TRANSFER for c in cuts)


def test_labelled_half_requires_actual_donor():
    donor = DONOR.replace("OC(=O)", "O[13C](=O)", 1)
    goal = "CC(C)(C)O[13C](=O)[15NH]CC#N"

    def plan(stock):
        return octk.plan_retrosynthesis(goal, ["[15NH2]CC#N", stock], max_steps=1,
                                        max_nodes=10, forward_depth=0, carbon_stock=True,
                                        stock_only=True, first_match=True, show=False)

    step, = plan(donor)["steps"].itertuples()
    assert step.reaction == _BOC_TRANSFER
    assert sum(origin[1] == Chem.CanonSmiles(donor) for origin in step.route_origins.values()) == 5
    assert not plan(DONOR)["found"]
