"""C3 transfer, haloform cleavage and exact-stock replay."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _fluoroacyl


ACYL, CLEAVE = _fluoroacyl._STEPS
INDOLE = "CCn1ccc2cc(Br)ccc21"
TFAA = "FC(F)(F)C(=O)OC(=O)C(F)(F)F"
KETONE = "CCn1cc(C(=O)C(F)(F)F)c2cc(Br)ccc21"
ACID = "CCn1cc(C(=O)O)c2cc(Br)ccc21"
TFA = "FC(F)(F)C(=O)O"


def group(*products):
    return tuple(sorted(map(Chem.CanonSmiles, products)))


def outcomes(substrate, step, *partners):
    result = octk.reaction_outcomes(substrate, step, *partners, explain=True)
    assert not result["invalid_outcomes"]
    assert not result["major_outcomes"]
    return set(result["outcomes"])


def test_c3_then_cleavage():
    assert outcomes(INDOLE, ACYL, TFAA) == {group(KETONE, TFA)}
    assert outcomes(KETONE, CLEAVE) == {group(ACID, "FC(F)F")}
    assert not outcomes(INDOLE, CLEAVE)
    assert not outcomes(KETONE, ACYL, TFAA)
    assert not outcomes(ACID, CLEAVE)


def test_both_donor_orientations_and_remote_stereo():
    ring = "CC[C@H](C)n1c(C)[13cH]c2ccccc21"
    donor = "F[13C](F)(F)[13C](=[18O])[17O]C(=O)C(F)(F)F"
    template = "CC[C@H](C)n1c(C)[13c]({})c2ccccc21"
    labeled = template.format("[13C](=[18O])[13C](F)(F)F")
    assert outcomes(ring, ACYL, donor) == {
        group(labeled, "[17OH]C(=O)C(F)(F)F"),
        group(template.format("C(=O)C(F)(F)F"), "[17OH][13C](=[18O])[13C](F)(F)F"),
    }
    assert outcomes(labeled, CLEAVE) == {
        group(template.format("[13C](=[18O])O"), "F[13CH](F)F")}


@pytest.mark.parametrize("ring", [
    "c1ccc2[nH]ccc2c1", "Cn1cccc1", "Cn1cc(C)c2ccccc21", "Cn1cc([2H])c2ccccc21",
    "CC(=O)n1ccc2ccccc21", "c1ccccc1-n1ccc2ccccc21", "Cn1ccc2ncccc21",
    "ClCCn1ccc2ccccc21", "OCCn1ccc2ccccc21", "NCCn1ccc2ccccc21",
    "Cn1ccc2cc(C=O)ccc21", "Cn1ccc2cc(O)ccc21", "Cn1ccc2ccccc21.C",
])
def test_ring_scope(ring):
    assert not outcomes(ring, ACYL, TFAA)


@pytest.mark.parametrize("donor", [
    TFA, TFAA + ".C", "FC(F)(F)C(=O)Cl", "CC(=O)OC(=O)C(F)(F)F",
    "FC(F)C(=O)OC(=O)C(F)(F)F", "CC(=O)OC(C)=O",
])
def test_exact_anhydride(donor):
    assert not outcomes(INDOLE, ACYL, donor)


@pytest.mark.parametrize("feed", [
    "CC(=O)C(F)(F)F", "O=C(C(F)(F)F)Cc1ccccc1", "O=C(C(F)F)c1ccccc1",
    "O=C(C(F)(F)F)Oc1ccccc1", "O=C(C(F)(F)F)Nc1ccccc1",
    "COC(=O)c1ccc(C(=O)C(F)(F)F)cc1", "N#Cc1ccc(C(=O)C(F)(F)F)cc1",
    "O=C(C(F)(F)F)c1ccc(C(=O)C(F)(F)F)cc1",
])
def test_cleavage_scope(feed):
    assert not outcomes(feed, CLEAVE)


def test_aryl_cleavage_and_reverse_oxygen_source():
    assert outcomes("O=C(C(F)(F)F)c1ccccc1", CLEAVE) == {
        group("O=C(O)c1ccccc1", "FC(F)F")}
    reverse = ReactionFromSmarts(list(_fluoroacyl._families())[1][2])
    assert not reverse.RunReactants((Chem.MolFromSmiles("O=C([18OH])c1ccccc1"),))


def test_guided_stock_and_order():
    options = dict(search="guided", stock_only=True, carbon_stock=True, max_steps=2, show=False)
    result = octk.plan_retrosynthesis(ACID, [INDOLE, TFAA], **options)
    first, second = result["steps"].itertuples()
    assert (first.reaction, second.reaction) == (ACYL, CLEAVE)
    assert first.coproducts == group(TFA)
    assert second.coproducts == group("FC(F)F")
    assert Counter(v[1] for v in second.route_origins.values()) == {
        Chem.CanonSmiles(INDOLE): 10, Chem.CanonSmiles(TFAA): 1}
    assert not octk.plan_retrosynthesis(ACID, [INDOLE, TFA], **options)["found"]
