import pytest
from rdkit import Chem

from organic_chemistry_toolkit import reaction_outcomes, retrosynthesis


BORYLATION = "Miyaura borylation"
SUZUKI = "aryl pinacol boronate Suzuki coupling"
HYDROLYSIS = "aryl pinacol boronate hydrolysis"
DIBORON = "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"
ARYL_PIN = "C[C@H](O)c1ccc(B2OC(C)(C)C(C)(C)O2)cc1"


@pytest.mark.parametrize("name, inputs, target, sources", [
    (BORYLATION, ("C[C@H](O)c1ccc(I)cc1", DIBORON), ARYL_PIN, (9, 9, 0)),
    (SUZUKI, ("C/C=C/c1ccc(I)cc1", ARYL_PIN), "C/C=C/c1ccc(-c2ccc([C@H](C)O)cc2)cc1",
     (9, 9, 0)),
    (HYDROLYSIS, (ARYL_PIN,), "C[C@H](O)c1ccc(B(O)O)cc1", (10, 0, 2)),
])
def test_boronate_stereo_and_sources(name, inputs, target, sources):
    report = reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)
    row, = report["ranked_outcomes"]
    product, = row["products"]
    assert product == Chem.MolToSmiles(Chem.MolFromSmiles(target))
    assert not report["major_outcomes"]
    origins, = row["why"]["changes"]["product_origins"]
    slots = [origin[0] if origin else None for origin in origins]
    assert tuple(slots.count(slot) for slot in (0, 1, None)) == sources
    reactants = [Chem.MolFromSmiles(s) for s in inputs]
    for atom, origin in zip(Chem.MolFromSmiles(product).GetAtoms(), origins, strict=True):
        if origin is None:
            assert atom.GetSymbol() == "O" and atom.GetTotalNumHs() == 1
        else:
            slot, index = origin
            assert atom.GetSymbol() == reactants[slot].GetAtomWithIdx(index).GetSymbol()


@pytest.mark.parametrize("halide", ["CCBr", "BrC=C", "BrCc1ccccc1", "Fc1ccccc1", "Clc1ccccc1"])
def test_boronate_halide_scope(halide):
    assert not reaction_outcomes(halide, BORYLATION, DIBORON)["outcomes"]
    assert not reaction_outcomes(halide, SUZUKI, ARYL_PIN)["outcomes"]


@pytest.mark.parametrize("donor", [
    "OB(O)c1ccccc1", "COB(OC)c1ccccc1", "c1ccccc1B1OCCO1",
    "c1ccccc1B1OC(C)(C)C(C)(CC)O1", "CB1OC(C)(C)C(C)(C)O1",
    "c1ccccc1[B-]1(O)OC(C)(C)C(C)(C)O1", DIBORON,
])
def test_requires_aryl_pinacol_ester(donor):
    assert not reaction_outcomes("Brc1ccccc1", SUZUKI, donor)["outcomes"]
    assert not reaction_outcomes(donor, HYDROLYSIS)["outcomes"]


def test_requires_two_pinacol_groups_on_diboron():
    assert not reaction_outcomes("Brc1ccccc1", BORYLATION, "OB(O)B1OC(C)(C)C(C)(C)O1")["outcomes"]


@pytest.mark.parametrize("name, target", [
    (BORYLATION, "c1ccccc1B1OCCO1"),
    (SUZUKI, "c1ccc2c(c1)Oc1ccccc1-2"),  # cyclic biaryl bond in dibenzofuran
    (HYDROLYSIS, "COB(O)c1ccccc1"),
])
def test_no_unrelated_inverse(name, target):
    assert all(row["forward_reaction"] != name for row in retrosynthesis(target, return_details=True))
