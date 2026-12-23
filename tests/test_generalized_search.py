import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("name,partner", [
    ("activated chloroazine substitution with a thiol", "CCS"),
    ("activated chloroazine substitution with ammonia", "N"),
    ("chloroazine substitution with a primary amine", "CCN"),
    ("chloroazine substitution with a secondary amine", "CNC"),
])
def test_activation_depends_on_conjugation_at_leaving_group(name, partner):
    def reacts(s):
        return octk.reaction_outcomes(s, name, partner)["outcomes"]
    assert reacts("Clc1cnccc1C#N") and reacts("Clc1cnc([N+](=O)[O-])cc1")
    for feed in ["Clc1cnccc1CC#N", "Clc1cncc(C#N)c1", "Clc1cnccc1"]:
        assert not reacts(feed)


def test_ammonia_identity_and_exclusion():
    name = "activated chloroazine substitution with ammonia"
    substrate = "Clc1ccccn1"
    r = octk.plan_retrosynthesis("[15NH2]c1ccccn1", [substrate, "[15NH3]"],
                                 max_steps=1, carbon_stock=True, show=False)
    assert r["steps"].reaction.tolist() == [name]
    assert not octk.reaction_outcomes(substrate, name, "[NH4+].[Cl-]")["outcomes"]
    assert not octk.plan_retrosynthesis("[15NH2]c1ccccn1", [substrate, "N"],
                                        max_steps=1, carbon_stock=True, show=False)["found"]


def test_reverse_oxime_removes_only_local_hydrogen_and_configuration():
    rows = octk.retrosynthesis("C[13C@H](N)C[C@@H](C)F", return_details=True)
    cut, = [r for r in rows if r["forward_reaction"] == "oxime reduction to primary amine"]
    assert cut["precursors"] == (Chem.CanonSmiles("C[13C](=NO)C[C@@H](C)F"),)
    assert cut["forward_status"] == "stereochemistry_unspecified"


def test_explicit_diol_stereo_and_provenance():
    name = "explicit vicinal diol ketone protection"
    feeds = ["CCC(C)=O", "OC[C@H](O)C"]
    report = octk.reaction_outcomes(feeds[0], name, feeds[1], enumerate_faces=True, explain=True)
    assert set(report["product_outcomes"]) == {
        (Chem.CanonSmiles(f"CC[{tag}]1(C)OC[C@@H](C)O1"), "O") for tag in ("C@", "C@@")}
    r = octk.plan_retrosynthesis("CCC1(C)OCCO1", [feeds[0], "OCCO"], max_steps=1,
                                 carbon_stock=True, show=False)
    step, = r["steps"].itertuples()
    assert step.reaction == name and len(step.route_origins) == 6
