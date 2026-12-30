import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._dealkylation524 import _TRANSFER


def group(*xs):
    return tuple(sorted(map(Chem.CanonSmiles, xs)))


@pytest.mark.parametrize("arm", ["C", "CC", "c1ccc(F)cc1", "c1ccccc1C"])
@pytest.mark.parametrize("ring", ["N1CC[C@H](C)C1", "N1CCC(C#N)CC1", "N1CCOCC1"])
def test_donor_and_reverse(ring, arm):
    amine = "c1ccccc1C" + ring
    donor = arm + "OC(=O)Cl"
    goal = Chem.CanonSmiles(arm + "OC(=O)" + ring)
    report = octk.reaction_outcomes(amine, _TRANSFER, donor)
    assert report["outcomes"] == [group(goal, "ClCc1ccccc1")]
    assert not report["major_outcomes"]
    assert any(row["forward_reaction"] == _TRANSFER and row["forward_status"] == "exact_match"
               and group(*row["precursors"]) == group(amine, donor)
               for row in octk.retrosynthesis(goal, return_details=True))


def test_two_distinct_benzyl_arms():
    result = octk.reaction_outcomes("Fc1ccc([13CH2][15N]2CCCCC2)cc1", _TRANSFER,
                                    "O=[13C]([37Cl])OCc1ccccc1")
    assert result["outcomes"] == [group("Fc1ccc([13CH2][37Cl])cc1", "O=[13C](OCc1ccccc1)[15N]1CCCCC1")]


@pytest.mark.parametrize("amine", [
    "CN1CCCCC1", "N1CCCCC1", "c1ccccc1CCN1CCCCC1", "c1ccccc1CN1CC1",
    "c1ccccc1CN1CCC1", "c1ccccc1CN1CCNCC1", "c1ccccc1CN1CCC(O)CC1",
    "c1ccccc1CN1CCCC1=O", "c1ccccc1C[NH+]1CCCCC1", "c1ccccc1CN(C)C",
])
def test_exclusions(amine):
    assert not octk.reaction_outcomes(amine, _TRANSFER, "CCOC(=O)Cl")["outcomes"]


@pytest.mark.parametrize("donor", ["CC(=O)Cl", "CCOC(=O)Br", "O=C(Cl)OCCCl", "O=C(Cl)OCCN"])
def test_wrong_or_competing_donor(donor):
    assert not octk.reaction_outcomes("c1ccccc1CN1CCCCC1", _TRANSFER, donor)["outcomes"]


def test_inventory_and_discarded_arm():
    amine = "Clc1ccc([13CH2]N2CCCCC2)cc1"
    donor = "CCO[13C](=O)Cl"
    goal = "CCO[13C](=O)N1CCCCC1"
    options = dict(stock_only=True, strict_stereo=True, carbon_stock=True,
                   review_competition=True, max_nodes=30, max_steps=1,
                   forward_depth=1, first_match=True, final_reaction=_TRANSFER, show=False)
    result = octk.plan_retrosynthesis(goal, [amine, donor], **options)
    assert result["found"]
    step, = result["steps"].itertuples()
    assert group(*step.inputs) == group(amine, donor)
    assert group(*step.coproducts) == group("Clc1ccc([13CH2]Cl)cc1")
    assert sum(v[1] == Chem.CanonSmiles(donor) for v in step.route_origins.values()) == 3
    assert sum(v[1] == Chem.CanonSmiles(amine) for v in step.route_origins.values()) == 5
    assert not octk.plan_retrosynthesis(goal, [amine, "CCOC(=O)Cl"], **options)["found"]
