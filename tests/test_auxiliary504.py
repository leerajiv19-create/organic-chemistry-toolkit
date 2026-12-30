"""Exact forward and stock-side checks for auxiliary alcoholysis."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _auxiliary504 as aux
from organic_chemistry_toolkit.planning import reaction_outcomes
from organic_chemistry_toolkit.route_planner import plan_retrosynthesis


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize("name,alkyl", [(aux._METHANOL, "[13CH3]"),
                                        (aux._ETHANOL, "[13CH2]C")])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_label_destinations_and_local_stereo(name, alkyl, tag):
    acyl = f"C[C{tag}H](F)C[C{tag}H](C)C(=[17O])"
    ring = f"[15N]1C(=[18O])[17O][C{tag}H](C)[C{tag}H]1c1ccccc1"
    expected = sorted((_canonical(acyl + "[18O]" + alkyl),
                       _canonical(ring.replace("[15N]", "[15NH]"))))
    mol = Chem.MolFromSmiles(acyl + ring)
    reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    for substrate in (acyl + ring, Chem.MolToSmiles(reversed_mol, canonical=False)):
        result = reaction_outcomes(substrate, name, "[18OH]" + alkyl, explain=True)
        assert [sorted(group) for group in result["outcomes"]] == [expected]
        assert not result["major_outcomes"]
        edits = result["ranked_outcomes"][0]["why"]["changes"]
        assert not edits["new_atoms"] and not edits["omitted_atoms"]
        assert len(edits["formed_bonds"]) == len(edits["broken_bonds"]) == 1


def test_unspecified_centers_and_remote_geometry():
    result = reaction_outcomes("C/C=C/CC(C)C(=O)N1C(=O)OCC1C", aux._METHANOL, "CO")
    assert result["outcomes"] == [(_canonical("C/C=C/CC(C)C(=O)OC"),
                                   _canonical("N1C(=O)OCC1C"))]


@pytest.mark.parametrize("arm", [
    "COC(=O)CC", "ClC(=O)CC", "O=CCC", "OCC", "NCC", "BrCC", "C1OC1C",
    "C=C", "C#C", "O=C1OCCN1C(=O)C", "O=C1OCCN1C(=O)CC", "CS(=O)(=O)OC",
])
def test_competing_sites(arm):
    assert not reaction_outcomes(arm + "C(=O)N1C(=O)OCC1", aux._ETHANOL, "CCO")["outcomes"]


@pytest.mark.parametrize("substrate,alcohol", [
    ("CC(=O)N1C(=O)OCCC1", "CO"), ("CC(=O)N1C(=O)CCC1", "CO"),
    ("COC(=O)N1C(=O)OCC1", "CO"), ("CC(=O)N1C(=O)OCC1", "CCO"),
    ("CC(=O)N1C(=O)OCC1", "CO.CCO"), ("CC(=O)N1C(=O)OCC1", "COC"),
])
def test_wrong_partners(substrate, alcohol):
    assert not reaction_outcomes(substrate, aux._METHANOL, alcohol)["outcomes"]


def test_stock_meeting_needs_exact_inputs():
    target = "CC[C@H](C)C(=O)[18O]CC"
    imide = "CC[C@H](C)C(=O)N1C(=O)OC[C@@H]1C"

    def search(*stock):
        return plan_retrosynthesis(target, stock, max_steps=1, forward_depth=1,
                                   stock_only=True, carbon_stock=True, strict_stereo=True)

    matched = search(imide, "CC[18OH]")
    assert matched["found"] and aux._ETHANOL in set(matched["steps"]["reaction"])
    assert not search(imide, "CCO")["found"]
    assert not search(imide.replace("[C@H]", "[C@@H]"), "CC[18OH]")["found"]
    assert not search("CC[18OH]")["found"]
