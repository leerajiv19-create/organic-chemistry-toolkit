"""Isothiocyanates: explicit transfer, alternate labels and competing sites."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


CHLORIDE = "isothiocyanate formation with thiophosgene"
DISULFIDE = "isothiocyanate formation with carbon disulfide"
CAPTURE = "isothiocyanate capture by hydrazine"


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def test_both_chlorides_leave_and_stereo_is_remote():
    result = octk.reaction_outcomes("C[C@H]([15NH2])CC", CHLORIDE, "S=[13C](Cl)[37Cl]")
    assert result["outcomes"] == [group("C[C@H]([15N]=[13C]=S)CC", "Cl", "[37ClH]")]


def test_either_sulfur_can_leave_and_either_nitrogen_can_attack():
    result = octk.reaction_outcomes("CCN", DISULFIDE, "[34S]=C=S")
    assert set(result["outcomes"]) == {group("CCN=C=[34S]", "S"), group("CCN=C=S", "[34SH2]")}
    assert not result["major_outcomes"]
    result = octk.reaction_outcomes("CCN=C=S", CAPTURE, "[15NH2]N")
    assert set(result["outcomes"]) == {group("CCNC(=S)[15NH]N"), group("CCNC(=S)N[15NH2]")}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("bad", ["CNC", "CN(C)C", "NCCN", "NCCO", "NC(C)CCl", "NCCS",
                                 "NC(=O)C", "NN", "NCC=O", "CCN.C", "Nc1ccc(N=C=S)cc1"])
def test_formation_requires_one_available_primary_amine(bad):
    for name, donor in [(CHLORIDE, "S=C(Cl)Cl"), (DISULFIDE, "S=C=S")]:
        assert not octk.reaction_outcomes(bad, name, donor)["outcomes"]


@pytest.mark.parametrize("feed,partner", [
    ("CN=C=O", "NN"), ("CCN=C=S", "CNN"), ("CCN=C=S", "NN.C"),
    ("S=C=NCCN=C=S", "NN"), ("COC(=O)CCN=C=S", "NN"), ("N#CCCN=C=S", "NN")])
def test_unverified_capture(feed, partner):
    assert not octk.reaction_outcomes(feed, CAPTURE, partner)["outcomes"]


@pytest.mark.parametrize("donor,name", [("S=[13C](Cl)Cl", CHLORIDE), ("S=[13C]=S", DISULFIDE)])
def test_actual_thiocarbonyl_source_required(donor, name):
    target = "NN[13C](=S)Nc1ccc(F)cc1"
    stock = ["Nc1ccc(F)cc1", donor, "NN"]

    def plan(feeds, **opts):
        return octk.plan_retrosynthesis(target, feeds, max_steps=2, max_nodes=30,
            forward_depth=1, first_match=True, carbon_stock=True, show=False, **opts)

    first, last = plan(stock)["steps"].itertuples()
    assert [first.reaction, last.reaction] == [name, CAPTURE]
    assert first.product in last.inputs
    assert sum(v[1] == Chem.CanonSmiles(donor) for v in last.route_origins.values()) == 1
    assert not plan(stock, exclude=[name])["found"]
    assert not plan([stock[0], "S=C=S", "NN"])["found"]
