"""Transfer controls for reaction roles, benzyl specificity and isomeric comparison."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit.reactions import _stereo_check
from organic_chemistry_toolkit.route_planner import _step

ACYL = "Friedel-Crafts acylation"
RELEASE = "aryl benzyl ether deprotection"


@pytest.mark.parametrize("donor", ["O=C(Cl)c1ccccc1", "O=C(Cl)c1cc(F)cc(F)c1"])
def test_aroyl_donor_is_not_the_acceptor(donor):
    expected = Chem.CanonSmiles(donor.replace("(Cl)", "(c2ccccc2)"))
    report = octk.compatibility_report("c1ccccc1", ACYL, donor)
    assert not report["blocked_reasons"] and report["outcomes"] == [(expected,)]
    step = _step((donor, "c1ccccc1"), ACYL, expected, "control")
    assert step["check"] == "exact_match" and len(step["carbon_origins"]) == 13


@pytest.mark.parametrize("arene,donor,slot", [
    ("Clc1cccc(Cl)c1", "O=C(Cl)c1ccccc1", 1),
    ("COC(=O)c1ccccc1", "O=C(Cl)c1ccccc1", 1),
    ("c1ccccc1", "O=C(Cl)c1cccnc1", 2),
    ("c1ccccc1", "O=C(Cl)c1ccc(C=O)cc1", 2),
    ("c1ccccc1", "O=C(Cl)CCC(=O)Cl", 2),
])
def test_role_specific_exclusions(arene, donor, slot):
    report = octk.compatibility_report(arene, ACYL, donor)
    assert report["blocked"] and not report["outcomes"]
    assert all(reason.startswith(f"Input {slot} ") for reason in report["blocked_reasons"])


def test_ester_is_not_a_second_benzyl_ether():
    source = "CCOC(=O)c1ccc([18O]Cc2ccccc2)cc1"
    phenol = Chem.CanonSmiles("CCOC(=O)c1ccc([18OH])cc1")
    assert octk.reaction_outcomes(source, RELEASE)["outcomes"] == [(phenol, "Cc1ccccc1")]
    for other in ("OCc2ccccc2", "OC(C)c2ccccc2", "C(=O)OCc2ccccc2"):
        blocked = octk.reaction_outcomes(f"c1cc({other})ccc1OCc2ccccc2", RELEASE, explain=True)
        assert blocked["blocked"] and not blocked["outcomes"]


def test_symmetric_ring_not_missing_stereo():
    target = "C[C@H]1CC[C@H](O)CC1"
    assert _stereo_check("C[C@@H]1CC[C@@H](O)CC1", target) == "exact_match"
    assert _stereo_check("C[C@@H]1CC[C@H](O)CC1", target) == "stereochemistry_mismatch"
    assert _stereo_check("CC1CCC(O)CC1", target) == "stereochemistry_unspecified"
    assert _stereo_check("[13CH3][C@H]1CC[C@H](O)CC1", target) == "connectivity_mismatch"
    assert _stereo_check("C/C=C/C", "C/C=C\\C") == "stereochemistry_mismatch"


def test_equivalent_target_preserves_forward_atom_indices():
    feeds = ("CC(=O)Cl", "C[C@H]1CC[C@H](N)CC1")
    target = "C[C@@H]1CC[C@@H](NC(C)=O)CC1"
    step = _step(feeds, "acid chloride aminolysis", target, "control")
    assert step["forward_product"] != target
    assert origins.verify(step, feeds, target)
    opposite = "C[C@@H]1CC[C@H](NC(C)=O)CC1"
    assert _step(feeds, "acid chloride aminolysis", opposite, "control") is None
