"""Exact reagent recovery, competing nitrogen sites and activation boundaries."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _snar469 as s


def _round_trip(name, halide, amine, product, acid):
    result = octk.reaction_outcomes(halide, name, amine, explain=True)
    row, = result["ranked_outcomes"]
    assert Counter(row["products"]) == Counter((Chem.CanonSmiles(product), acid))
    feeds = halide, amine
    origins = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in origins for ref in group) == Counter(
        (slot, atom.GetIdx()) for slot, feed in enumerate(feeds)
        for atom in Chem.MolFromSmiles(feed).GetAtoms())
    assert any(cut["forward_reaction"] == name and
               Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(product, return_details=True))


@pytest.mark.parametrize("entry", list(s._families()), ids=lambda row: row[0])
def test_examples(entry):
    name, _, _, _, feeds, products = entry
    _round_trip(name, *feeds, *products)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_ester_bromide_and_remote_configuration(tag):
    halide = "COC(=O)c1cc(Br)c(F)cc1"
    donor = f"C[C{tag}H]([15NH2])CN(C)C"
    product = f"C[C{tag}H]([15NH]c1ccc(C(=O)OC)cc1Br)CN(C)C"
    _round_trip(s._ARYL[0], halide, donor, product, "F")


def test_thiadiazole_retains_remote_amine_and_aryl_bromide():
    _round_trip(s._THIA, "Brc1ccc(-c2nnc(Cl)s2)cc1", "CN1CCNCC1",
                "Brc1ccc(-c2nnc(N3CCN(C)CC3)s2)cc1", "Cl")


@pytest.mark.parametrize("donor,expected", [
    ("NC1CCNC1=O", ["N#Cc1ccc(NC2CCNC2=O)cc1", "N#Cc1ccc(N2CCC(N)C2=O)cc1"]),
    ("NCCNC", ["N#Cc1ccc(NCCNC)cc1", "N#Cc1ccc(N(C)CCN)cc1"]),
    ("NCC(N)C", ["N#Cc1ccc(NCC(N)C)cc1", "N#Cc1ccc(NC(C)CN)cc1"]),
    ("NCCN", ["N#Cc1ccc(NCCN)cc1"]),
])
def test_single_capture_competition(donor, expected):
    groups = [group for name in s._ARYL for group in
              octk.reaction_outcomes("Fc1ccc(C#N)cc1", name, donor)["outcomes"]]
    assert sorted(map(sorted, groups)) == sorted(sorted(("F", Chem.CanonSmiles(p))) for p in expected)


@pytest.mark.parametrize("halide,donor", [
    ("Fc1ccccc1", "CN"), ("Fc1cccc(C#N)c1", "CNC"), ("Fc1ccc(CC#N)cc1", "CN"),
    ("Fc1ccncc1", "CNC"), ("Fc1ccc(C#N)cc1", "CN(C)C"), ("Fc1ccc(C#N)cc1", "CC(N)=O"),
    ("Fc1ccc(C#N)cc1", "C[NH3+]"), ("Fc1ccc(C#N)cc1", "NCCCl"),
    ("Clc1nncs1", "CNC"), ("Clc1nncs1", "O=C1CCCN1"), ("Clc1nccs1", "N1CCCC1"),
    ("Clc1nncn1C", "N1CCCC1"), ("Clc1ccncc1", "N1CCCC1"),
])
def test_reject_unactivated_or_other_families(halide, donor):
    for name in s._STEPS:
        assert not octk.reaction_outcomes(halide, name, donor)["outcomes"]
