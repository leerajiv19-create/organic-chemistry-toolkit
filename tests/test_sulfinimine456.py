"""N-sulfinyl aldimines: preserve the auxiliary, withhold face selection."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._sulfinimine456 import _ADD, _FORM


def _plan(target, stock):
    return octk.plan_retrosynthesis(target, stock, max_steps=2, stock_only=True,
                                    carbon_stock=True, forward_depth=0, show=False)


@pytest.mark.parametrize("sulfur", ["[34S@]", "[34S@@]"])
def test_labelled_mirrors_replay_from_stock(sulfur):
    stock = [f"CC(C)(C){sulfur}([15NH2])=O", "C[13CH]=O", "C[13CH2][Mg]Br"]
    imine = f"CC(C)(C){sulfur}([15N]=[13CH]C)=O"
    target = f"CC(C)(C){sulfur}([15NH][13CH](C)[13CH2]C)=O"
    steps = list(_plan(target, stock)["steps"].itertuples())
    assert [s.reaction for s in steps] == [_FORM, _ADD]
    assert steps[0].forward_product == Chem.CanonSmiles(imine) == steps[1].inputs[0]
    assert steps[1].forward_product == Chem.CanonSmiles(target)
    assert {v[1] for v in steps[1].route_origins.values()} == set(map(Chem.CanonSmiles, stock))


def test_reordered_auxiliary_water_and_remote_stereo():
    # Reversing N and phenyl in the sulfur neighbor list flips the written tag.
    aux = "N[S@@](=O)c1ccccc1"
    imine = "c1ccccc1[S@](=O)N=CC[C@H](F)C"
    target = "c1ccccc1[S@](=O)NC(c1ccccc1)C[C@H](F)C"
    assert octk.reaction_outcomes(aux, _FORM, "[18O]=CC[C@H](F)C")["outcomes"] == [
        (Chem.CanonSmiles(imine), "[18OH2]")]
    assert octk.reaction_outcomes(imine, _ADD, "Br[Mg]c1ccccc1")["outcomes"] == [
        (Chem.CanonSmiles(target),)]


@pytest.mark.parametrize("imine", [r"C/C=N\[S@](=O)C(C)(C)C", "C/C=N/[S@](=O)C(C)(C)C"])
def test_consumed_geometry_and_symmetric_carbon(imine):
    assert octk.reaction_outcomes(imine, _ADD, "C[Mg]Cl")["outcomes"] == [
        ("CC(C)N[S@](=O)C(C)(C)C",)]


@pytest.mark.parametrize("center", ["[C@H]", "[C@@H]"])
def test_no_exact_face_credit(center):
    assert not _plan(f"CC(C)(C)[S@](N{center}(C)CC)=O",
                     ["CC(C)(C)[S@](N)=O", "CC=O", "CC[Mg]Br"])["found"]


@pytest.mark.parametrize("stock", [
    ["CC(C)(C)[S@@](N)=O", "CC=O", "CC[Mg]Br"],
    ["CC(C)(C)S(N)=O", "CC=O", "CC[Mg]Br"],
    ["CC(C)(C)[S@](N)=O", "CC=O"],
    ["CC(C)(C)[S@](N)=O", "CC=O", "[13CH3]C[Mg]Br"],
])
def test_exact_inventory(stock):
    assert not _plan("CC(C)(C)[S@](NC(C)CC)=O", stock)["found"]


@pytest.mark.parametrize("name,first,second", [
    (_FORM, "CS(=O)(=O)N", "CC=O"), (_FORM, "CS(=O)NC", "CC=O"),
    (_FORM, "CS(=O)[NH-]", "CC=O"), (_FORM, "CS(=O)N", "CC(C)=O"),
    (_FORM, "CS(=O)N", "O=CCC=O"), (_FORM, "CS(=O)N", "NCCC=O"),
    (_FORM, "CS(=O)N", "OCCC=O"), (_FORM, "NCCS(=O)N", "CC=O"),
    (_ADD, "CS(=O)N=C(C)C", "C[Mg]Br"), (_ADD, "CS(=O)N=CCO", "C[Mg]Br"),
    (_ADD, "CS(=O)N=CC", "OCC[Mg]Br"), (_ADD, "CS(=O)N=CC", "C[Mg]Br.O"),
    (_ADD, "CS(=O)N=CC", "C[Li]"), (_ADD, "CS(=O)N=CCC=O", "C[Mg]Br"),
    (_ADD, "CS(=O)N=CC", "Br[Mg]CC[Mg]Br"), (_ADD, "CS(=O)N=CCC#C", "C[Mg]Br"),
])
def test_wrong_or_competing_inputs(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]
