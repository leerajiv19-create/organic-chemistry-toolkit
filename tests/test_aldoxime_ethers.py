"""Two separately replayable steps, including exact arm and isotope provenance."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aldoxime_ethers as ethers


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def outcomes(name, first, *others):
    result = octk.reaction_outcomes(first, name, *others, explain=True)
    assert not result["invalid_outcomes"]
    assert not result["major_outcomes"]
    return set(result["outcomes"])


def reverse(name, target):
    cut = next(row[2] for row in ethers._families() if row[0] == name)
    products = ReactionFromSmarts(cut).RunReactants((Chem.MolFromSmiles(target),))
    return {tuple(map(Chem.MolToSmiles, row)) for row in products}


@pytest.mark.parametrize("family", tuple(ethers._families()), ids=lambda row: row[0])
def test_aromatic_alcohol_examples(family):
    name, rule, cut, _, inputs, products = family
    for smarts in (rule, cut):
        assert ReactionFromSmarts(smarts).Validate() == (0, 0)
    assert outcomes(name, *inputs) == {group(*products)}
    assert reverse(name, products[0]) == {tuple(map(Chem.CanonSmiles, inputs))}


@pytest.mark.parametrize("i,arm", [(0, "[13CH3]"), (1, "[13CH2]C")])
@pytest.mark.parametrize("chain", ["C[C@H](F)C", "C[C@@H](F)C"])
def test_retained_labels_and_remote_stereo(i, arm, chain):
    capture, reduce = ethers._CAPTURE[i], ethers._REDUCE[i]
    donor = "[15NH2][18O]" + arm
    aldehyde = chain + "[13CH]=[17O]"
    ether = chain + "[13CH]=[15N][18O]" + arm
    amine = chain + "[13CH2][15NH2]"
    assert outcomes(capture, aldehyde, donor) == {group(ether, "[17OH2]")}
    assert outcomes(reduce, ether) == {group(amine, "[18OH]" + arm)}
    # The departing carbonyl oxygen label cannot be inferred from the ether.
    assert reverse(capture, ether) == {
        (Chem.CanonSmiles(chain + "[13CH]=O"), Chem.CanonSmiles(donor))}


@pytest.mark.parametrize("i,tail,other", [(0, "C", "CC"), (1, "CC", "C")])
def test_exact_arm_and_geometry(i, tail, other):
    capture, reduce = ethers._CAPTURE[i], ethers._REDUCE[i]
    assert outcomes(capture, "CCC=O", "NO" + tail) == {group("CCC=NO" + tail, "O")}
    for bond in ("/", "\\"):
        ether = "CC/C=N" + bond + "O" + tail
        assert outcomes(reduce, ether) == {group("CCCN", tail + "O")}
        assert reverse(capture, ether) == {("CCC=O", Chem.CanonSmiles("NO" + tail))}
    assert not reverse(capture, "CCC=NO" + other)
    assert not outcomes(capture, "CCC=O", "NO" + other)
    assert not outcomes(reduce, "CCC=NO" + other)
    assert not reverse(reduce, "CC(N)C")
    assert not reverse(reduce, "CCNC")


def test_competing_sites_and_wrong_partners():
    capture, reduce = ethers._CAPTURE[0], ethers._REDUCE[0]
    for feed in ("C=O", "CC(=O)C", "OC=O", "O=CCC=O", "NCCC=O", "C=CC=O", "ClCC=O"):
        assert not outcomes(capture, feed, "NOC"), feed
    for donor in ("NO", "CNO", "CNOC", "NOCCC", "[NH3+]OC.[Cl-]"):
        assert not outcomes(capture, "CC=O", donor), donor
    for feed in ("CC=NO", "CC(=NOC)C", "COC=NOC", "CC=NOCCC", "N#CCC=NOC",
                 "O=CCC=NOC", "COC(=O)CC=NOC", "CON=CCC=NOC", "C1OC1CC=NOC"):
        assert not outcomes(reduce, feed), feed
