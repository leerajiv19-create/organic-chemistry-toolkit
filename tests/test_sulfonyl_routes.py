"""Exact sulfur(VI) activation, nitrogen sources and coproduct mapping."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


ACTIVATE = "sulfonic acid activation with thionyl chloride"
AMMONIA = "sulfonyl chloride ammonolysis"
PRIMARY = "sulfonamide formation"
SECONDARY = "sulfonamide formation with a secondary amine"
REAGENT = "O=S(Cl)Cl"


def group(*smiles):
    return tuple(sorted(Chem.CanonSmiles(s) for s in smiles))


@pytest.mark.parametrize("side", ["C", "c1ccccc1", "C[C@H](F)C", "C[C@@H](F)C"])
def test_activation_maps_both_chlorines_and_distinguishes_sulfur_atoms(side):
    feeds = (side + "[34S](=O)(=O)[18OH]", "O=S([37Cl])Cl")
    expected = {
        group(side + "[34S](=O)(=O)Cl", "O=S=[18O]", "[37ClH]"),
        group(side + "[34S](=O)(=O)[37Cl]", "O=S=[18O]", "Cl"),
    }
    report = octk.reaction_outcomes(feeds[0], ACTIVATE, feeds[1], explain=True)
    assert set(report["outcomes"]) == expected
    assert not report["major_outcomes"]
    inventory = Counter((i, a.GetIdx()) for i, s in enumerate(feeds)
                        for a in Chem.MolFromSmiles(s).GetAtoms())
    for row in report["ranked_outcomes"]:
        refs = row["why"]["changes"]["product_origins"]
        assert Counter(ref for part in refs for ref in part) == inventory


@pytest.mark.parametrize("donor,link,rx", [
    ("[15NH3]", "[15NH2]", AMMONIA),
    ("CC[15NH2]", "[15NH]CC", PRIMARY),
    ("Nc1ccccc1", "Nc1ccccc1", PRIMARY),
    ("C[15NH]CC", "[15N](C)CC", SECONDARY),
    ("N1CCOCC1", "N1CCOCC1", SECONDARY),
])
def test_exact_donor_and_reverse_plan(donor, link, rx):
    side = "C[C@H](F)CS(=O)(=O)"
    target = Chem.CanonSmiles(side + link)
    stock = [side + "O", REAGENT, donor]
    options = dict(stock_only=True, carbon_stock=True, max_steps=2, forward_depth=0, show=False)
    result = octk.plan_retrosynthesis(target, stock, **options)
    first, second = result["steps"].itertuples()
    assert first.reaction == ACTIVATE and first.coproducts == group("Cl", "O=S=O")
    assert second.reaction == rx and second.forward_product == target
    assert second.coproducts == (("Cl",) if rx == AMMONIA else ())
    assert Counter(ref[1] for ref in second.route_origins.values()) == Counter(
        Chem.CanonSmiles(s) for s in stock for a in Chem.MolFromSmiles(s).GetAtoms()
        if a.GetAtomicNum() == 6)
    assert not octk.plan_retrosynthesis(target, [stock[0], donor], **options)["found"]
    assert not octk.plan_retrosynthesis(target, [stock[0], REAGENT], **options)["found"]


@pytest.mark.parametrize("feed", [
    "CC(N)=O", "CNC(=O)C", "NCCN", "CN(C)C", "[NH4+]", "CN.C", "N.N", "N#C",
])
def test_amides_mixtures_and_wrong_nitrogen_sources(feed):
    for rx in (AMMONIA, PRIMARY, SECONDARY):
        assert not octk.reaction_outcomes("CS(=O)(=O)Cl", rx, feed)["outcomes"]


@pytest.mark.parametrize("acid,chlorinating_agent", [
    ("CCS(=O)(=O)[O-].[Na+]", REAGENT), ("CCOS(=O)(=O)O", REAGENT),
    ("OCCS(=O)(=O)O", REAGENT), ("NCCS(=O)(=O)O", REAGENT),
    ("OS(=O)(=O)CCS(=O)(=O)O", REAGENT), ("CS(=O)(=O)O", "O=S(=O)(Cl)Cl"),
    ("CS(=O)(=O)O", REAGENT + ".O"),
])
def test_no_automatic_activation_of_wrong_or_competing_sites(acid, chlorinating_agent):
    assert not octk.reaction_outcomes(acid, ACTIVATE, chlorinating_agent)["outcomes"]
