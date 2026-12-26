"""Transfer checks for activated ester formation from explicit NHS."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit._nhs_activation import _ACTIVATE
from organic_chemistry_toolkit.route_planner import _step


NHS = "ON1C(=O)CCC1=O"


@pytest.mark.parametrize("group", ["CC", "Fc1ccccc1", "COC(=O)CCC", "CC(C)(C)OC(=O)NCCOC",
                                   "C[C@H](F)CC"])
def test_nhs_stock_replay(group):
    acid = group + "C(=O)O"
    target = Chem.CanonSmiles(group + "C(=O)" + NHS)
    report = octk.reaction_outcomes(acid, _ACTIVATE, NHS)
    assert report["outcomes"] == [tuple(sorted((target, "O")))]
    assert not report["major_outcomes"]
    plan = octk.plan_retrosynthesis(target, [acid, NHS], max_steps=1, forward_depth=0,
                                   stock_only=True, carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == _ACTIVATE
    assert {x[1] for x in step.route_origins.values()} == {Chem.CanonSmiles(s) for s in (acid, NHS)}


def test_nhs_bridge_and_imide_origins():
    pair = ("CCC(=[17O])[16OH]", "[18OH][15N]1C(=O)CCC1=O")
    target = Chem.CanonSmiles("CCC(=[17O])[18O][15N]1C(=O)CCC1=O")
    step = _step(pair[::-1], _ACTIVATE, target, "control")
    assert origins.verify(step, pair, target)
    assert step["coproducts"] == ("[16OH2]",)
    assert not _step(pair, _ACTIVATE, target.replace("18O", "16O"), "control")
    plan = octk.plan_retrosynthesis(target, [pair[0], NHS], max_steps=1, forward_depth=0,
                                   stock_only=True, carbon_stock=True, show=False)
    assert not plan["found"]


@pytest.mark.parametrize("acid", ["O=C(O)CCC(=O)O", "NC(C)C(=O)O", "OCCC(=O)O", "SCCC(=O)O",
                                  "CC(=O)NC(C)C(=O)O", "O=C(Cl)CCC(=O)O", "CC(=O)[O-]",
                                  "CCC(=O)OC", "CC(=O)O.O"])
def test_nhs_competition_and_wrong_acid(acid):
    assert not octk.reaction_outcomes(acid, _ACTIVATE, NHS)["outcomes"]


@pytest.mark.parametrize("partner", ["O", "O=C1CCC(=O)N1", "ON1C(=O)CCCC1=O", "ON1C(=O)C=CC1=O",
                                     "CON1C(=O)CCC1=O", NHS + ".O"])
def test_no_implicit_or_surrogate_nhs(partner):
    assert not octk.reaction_outcomes("CCC(=O)O", _ACTIVATE, partner)["outcomes"]
