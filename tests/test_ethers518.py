import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _couplings445 as c, _ethers518 as e


def check(name, a, b, *products):
    goal = Chem.CanonSmiles(products[0])
    result = octk.reaction_outcomes(a, name, b)
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, products)))]
    assert not result["major_outcomes"]
    assert any(row["forward_reaction"] == name and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (a, b)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_epoxide_ring_oxygen_stays_on_substituted_carbon(tag):
    check(e._OPEN, f"CCOC[C{tag}H]1C[17O]1", "CC[18OH]",
          f"CCOC[C{tag}H]([17OH])C[18O]CC")


@pytest.mark.parametrize("feed", ["CC1OC1C", "ClCC1CO1", "OCC1CO1", "C1OC1CC2CO2",
                                  "COC(=O)CC1CO1", "NC1CO1", "C=CC1CO1"])
def test_epoxide_competition(feed):
    assert not octk.reaction_outcomes(feed, e._OPEN, "CCO")["outcomes"]


@pytest.mark.parametrize("partner", ["CC(O)C", "CC(=O)O", "OCCO", "NCCO", "Oc1ccccc1"])
def test_primary_alcohol_only(partner):
    assert not octk.reaction_outcomes("CC1CO1", e._OPEN, partner)["outcomes"]


def test_either_ether_arm_can_come_from_the_alcohol():
    goal = "CCOCC(O)COCCC"
    cuts = {tuple(sorted(row["precursors"])) for row in octk.retrosynthesis(goal, return_details=True)
            if row["forward_reaction"] == e._OPEN and row["forward_status"] == "exact_match"}
    assert cuts == {tuple(sorted(map(Chem.CanonSmiles, pair)))
                    for pair in (("CCO", "CCCOCC1CO1"), ("CCCO", "CCOCC1CO1"))}


@pytest.mark.parametrize("tag,inv", [("@", "@@"), ("@@", "@"), ("", "")])
def test_meta_hydroxypyridine(tag, inv):
    check(e._AZINE, "[18OH]c1cccnc1", f"C[C{tag}H](O)CC",
          f"C[C{inv}H]([18O]c1cccnc1)CC", "O")


@pytest.mark.parametrize("feed", ["Oc1ccccn1", "Oc1ccncc1", "Oc1ccccc1",
                                  "Oc1cncc(O)c1", "Oc1cncc(N)c1"])
def test_azine_scope(feed):
    assert not octk.reaction_outcomes(feed, e._AZINE, "CCO")["outcomes"]


def test_remote_spectators():
    check(c._ETHER, "CC(=O)NCCc1ccc(O)cc1", "CCO", "CC(=O)NCCc1ccc(OCC)cc1", "O")
    check(c._ETHER, "Oc1ccccc1", "COC(=O)NCCCCCCO", "COC(=O)NCCCCCCOc1ccccc1", "O")


@pytest.mark.parametrize("feed", ["NCCO", "CC(=O)NCCO", "COC(=O)NCCCCO",
                                  "CS(=O)(=O)NCCCCCCO", "NC(=O)CCCCCCO"])
def test_intramolecular_or_competing_nitrogen(feed):
    assert not octk.reaction_outcomes("Oc1ccccc1", c._ETHER, feed)["outcomes"]
