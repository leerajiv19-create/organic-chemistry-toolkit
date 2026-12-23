"""Public entry points: test transfer across atom order, partners and competing sites."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("source, conditions, expected", [
    ("C=[N+](C)[O-]", "cis-2-butene, heat",
     ("CN1C[C@H](C)[C@H](C)O1", "CN1C[C@@H](C)[C@@H](C)O1")),
    ("C=[N+](CC)[O-]", "(E)-but-2-ene, heat",
     ("CCN1C[C@H](C)[C@@H](C)O1", "CCN1C[C@@H](C)[C@H](C)O1")),
    ("C/C=C(C)/[CH+]/C=C/C", "heat",
     ("C[C+]1C=C[C@H](C)[C@H]1C", "C[C+]1C=C[C@@H](C)[C@@H]1C")),
    ("[2H][C@H]1C=CC=C[C@H]1[2H]", "heat",
     (r"[2H]/C=C/C=C\C=C\[2H]", r"[2H]\C=C/C=C\C=C/[2H]")),
])
def test_thermal_replays(source, conditions, expected):
    m = Chem.MolFromSmiles(source)
    targets = {(Chem.CanonSmiles(s),) for s in expected}
    for text in {source, *Chem.MolToRandomSmilesVect(m, 4, randomSeed=98)}:
        result = predict_reaction(text, conditions)
        assert set(result["candidates"].products) == targets
        assert not result["favored_groups"]
        for audit in result["audit"]["independent"]:
            assert audit["net_balance"] == audit["mechanism"] == audit["stereo"] == "pass"
        frames = generate_mechanism(text, conditions, show=False)["steps"]
        assert frames.independent_electrons.tolist() == ["pass", "pass"]


@pytest.mark.parametrize("partner", ["CC=CC", "C=CC", "C/C=C/C=C", "C/C=C/C.O"])
def test_no_unjustified_geometry(partner):
    assert predict_reaction("C=[N+](C)[O-]", "nitrone [3+2]", second=partner)["candidates"].empty


@pytest.mark.parametrize("substrate, major, alternative", [
    ("IC1(C)CC(=O)CCC1", "CC1=CCCCC1", "C=C1CCCCC1"),
    ("O=C1CCC(C)(Br)C1", "CC1=CCCC1", "C=C1CCCC1"),
])
def test_hot_base_also_eliminates(substrate, major, alternative):
    m = Chem.MolFromSmiles(substrate)
    for text in Chem.MolToRandomSmilesVect(m, 6, randomSeed=98):
        result = predict_reaction(text, "N2H4, KOH/heat")
        assert result["favored_groups"] == [(major,)]
        assert set(result["candidates"].products) == {(major,), (alternative,)}
        for audit in result["audit"]["independent"]:
            assert audit["mechanism"] == audit["net_balance"] == "pass"


def test_mask_changes_site_and_alkyl_source():
    source = "CCC(=O)CCC=O"
    protected = predict_reaction(source, "ethylene glycol, H+; NaBH4; H3O+")
    assert protected["candidates"].products.tolist() == [("CCC(O)CCC=O",)]
    assert not protected["favored_groups"]
    addition = predict_reaction(source, "1. 1 equiv. MeMgBr 2. H3O+")
    assert addition["favored_groups"] == [(Chem.CanonSmiles("CCC(=O)CCC(O)C"),)]
    assert (Chem.CanonSmiles("CCC(O)(C)CCC=O"),) in set(addition["candidates"].products)
    for report in (protected, addition):
        for audit in report["audit"]["independent"]:
            assert audit["mechanism"] == audit["net_balance"] == "pass"
