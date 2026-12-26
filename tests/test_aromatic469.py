"""Exact conditional N transfers, including alternative azole tautomers."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aromatic469 as t


def group(*molecules):
    return tuple(sorted(map(Chem.CanonSmiles, molecules)))


def outcomes(name, first, second):
    report = octk.reaction_outcomes(first, name, second, explain=True)
    assert not report["major_outcomes"] and not report["invalid_outcomes"]
    return set(report["outcomes"])


def replay(name, feeds, products):
    assert outcomes(name, *feeds) == {group(*products)}
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*feeds)
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("family", list(t._families()), ids=lambda f: f[0])
def test_exact_examples(family):
    name, _, _, _, feeds, products = family
    replay(name, feeds, products)


@pytest.mark.parametrize("names,partner,fragment,hx", [
    (t._ARYL, "O=Cc1ccc(Br)cc1", "O=Cc1ccc(cc1)-", "Br"),
    (t._SULFONYL, "C[34S](=O)(=O)Cl", "C[34S](=O)(=O)", "Cl"),
])
def test_three_triazole_nitrogens(names, partner, fragment, hx):
    paths = set().union(*(outcomes(n, partner, "Cc1c[15nH]nn1") for n in names))
    assert paths == {group(fragment + ring, hx) for ring in (
        "[15n]1nnc(C)c1", "n1[15n]cc(C)n1", "n1n[15n]cc1C")}


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_hand_and_tertiary_amine(tag):
    ring = f"N1C(=O)OC[C{tag}H]1C"
    replay(t._OXAZOLIDINONE, ("CN(C)Cc1ccc(Br)cc1", ring),
           ("CN(C)Cc1ccc(" + ring.replace("1", "2") + ")cc1", "Br"))


def test_indole_aldehyde():
    replay(t._SULFONYL[0], ("Cc1ccc(S(=O)(=O)Cl)cc1", "O=Cc1c[nH]c2ccccc12"),
           ("O=Cc1cn(S(=O)(=O)c2ccc(C)cc2)c2ccccc12", "Cl"))


@pytest.mark.parametrize("name,first,second", [
    (t._ARYL[0], "Brc1ccccc1", "c1cc[nH]c1"),
    (t._ARYL[0], "BrCc1ccccc1", "c1cc[nH]n1"),
    (t._ARYL[0], "Brc1ccc(N)cc1", "c1cc[nH]n1"),
    (t._LACTAM, "Brc1ccccc1", "CC(=O)NC"),
    (t._LACTAM, "Brc1ccccc1", "O=C1CCC(=O)N1"),
    (t._OXAZOLIDINONE, "Brc1ccccc1", "O=C1NCCN1"),
    (t._SULFONYL[0], "CS(=O)(=O)Cl", "Cn1cccn1"),
    (t._SULFONYL[0], "CS(=O)(=O)Cl", "Oc1ccc2[nH]ccc2c1"),
    (t._SULFONYL[0], "COS(=O)(=O)Cl", "c1cc[nH]n1"),
])
def test_exclusions(name, first, second):
    assert not outcomes(name, first, second)
