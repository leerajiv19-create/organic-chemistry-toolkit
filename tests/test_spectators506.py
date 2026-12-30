"""Remote protection is conditional on the site and neighboring groups."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._ordered_transfer455 import _ACTIVATE, _CAPTURE


CDI = "O=[13C](n1ccnc1)n1ccnc1"
BOC = "CC(C)(C)OC(=O)N"
RELEASE = "phthalimide hydrazinolysis"
IMIDE = "1C(=O)c2ccccc2C1=O"


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_carbamate_keeps_alcohol_configuration(tag):
    chain = BOC + f"CCC[C{tag}H](C)"
    stock = [chain + "[18OH]", CDI, "CCN"]
    target = chain + "[18O][13C](=O)NCC"
    plan = octk.plan_retrosynthesis(target, stock, max_steps=2, max_nodes=30,
                                   stock_only=True, carbon_stock=True, strict_stereo=True,
                                   review_competition=True, first_match=True, show=False)
    first, last = plan["steps"].itertuples()
    assert (first.reaction, last.reaction) == (_ACTIVATE, _CAPTURE)
    assert first.forward_product in last.inputs
    assert last.forward_product == Chem.CanonSmiles(target)
    assert {ref[1] for ref in last.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("chain", [BOC + "CC", BOC + "CCC", "NCCCC", "COC(=O)NCCCC"])
def test_free_nearby_or_other_nh_prevents_activation(chain):
    assert not octk.reaction_outcomes(chain + "O", _ACTIVATE, CDI)["outcomes"]


@pytest.mark.parametrize("chain", [BOC + "CC", BOC + "CCC", "COC(=O)NCCCC", "CC(=O)OCCCC"])
def test_preformed_carbonate_still_checks_competition(chain):
    assert not octk.reaction_outcomes(chain + "OC(=O)n1ccnc1", _CAPTURE, "CCN")["outcomes"]


def test_hindered_ester_and_labelled_nitrogen_survive_imide_release():
    chain = "CC(C)(C)O[13C](=O)[C@H](C)CC"
    group, = octk.reaction_outcomes(chain + "[15N]" + IMIDE, RELEASE)["outcomes"]
    assert set(group) == set(map(Chem.CanonSmiles, [chain + "[15NH2]", "O=C1NNC(=O)c2ccccc21"]))


@pytest.mark.parametrize("arm", ["CO", "CCO", "CC(C)O", "Cl", "CC(C)(C)OC(=O)O"])
def test_other_acyl_acceptors_remain_blocked(arm):
    assert not octk.reaction_outcomes(arm + "C(=O)CCN" + IMIDE, RELEASE)["outcomes"]
