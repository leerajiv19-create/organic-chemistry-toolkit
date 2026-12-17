"""Check formal workup chemistry, stereospecific endpoints and scope labels."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit._answer_key import _Part, _arrow_panel
from organic_chemistry_toolkit._borane_flow import _borane_path
from organic_chemistry_toolkit._worked_reaction import _worked_reaction
from organic_chemistry_toolkit.electron_flow import _inventory


def test_borane_syn_and_retention():
    substrate = "C/C=C(/C)CC"
    flow = generate_mechanism(substrate, "BH3", "THF", show=False)
    alcohols = set()
    for _, path in flow["steps"].groupby("path"):
        assert len(path) == 12 and path.verified.all()
        assert len({_inventory(Chem.MolFromSmiles(s))[1:] for s in path.after}) == 1
        trialkyl = Chem.MolFromSmiles(path.iloc[2].after)
        assert trialkyl.HasSubstructMatch(Chem.MolFromSmarts("[B]([C])([C])[C]"))
        fragments = Counter(Chem.CanonSmiles(path.iloc[-1].after).split("."))
        assert fragments.pop("OB(O)O") == 1 and fragments.pop("[OH-]") == 3
        alcohol, = fragments
        assert fragments[alcohol] == 3
        alcohols.add(alcohol)
    assert alcohols == {"CC[C@@H](C)[C@@H](C)O", "CC[C@H](C)[C@H](C)O"}
    row = next(flow["candidates"].itertuples())
    with pytest.raises(ValueError, match="retention"):
        _borane_path(Chem.MolFromSmiles(r"C/C=C(\C)CC"), row)
    assert _arrow_panel(flow["steps"].iloc[-1]).startswith(b"\x89PNG")


def test_hydroboration_protic_medium_and_diene_withheld():
    assert generate_mechanism("CC=C", "BH3", "water", show=False)["candidates"].empty
    assert generate_mechanism("C=CC=C", "BH3", show=False)["steps"].empty


@pytest.mark.parametrize("s,expected", [
    ("C/C=C/C", {"C[C@@H](O)[C@@H](C)O", "C[C@H](O)[C@H](C)O"}),
    (r"C/C=C\C", {"C[C@H](O)[C@@H](C)O"}),
])
def test_bd3_tracks_original_h_separately_and_delivers_d_syn(s, expected):
    flow = generate_mechanism(s, "BD3", solvent="THF", show=False)
    assert len(flow["steps"]) == 24
    observed = set()
    for _, path in flow["steps"].groupby("path"):
        for value in path.after:
            assert _inventory(Chem.MolFromSmiles(value))[0][(1, 2)] == 3
        fragments = Chem.GetMolFrags(Chem.MolFromSmiles(path.iloc[-1].after), asMols=True)
        alcohols = [m for m in fragments if m.HasSubstructMatch(Chem.MolFromSmarts("[2H]-C-C-[OH]"))]
        assert len(alcohols) == 3
        # Substitute O for D in place, retaining ligand order. The hypothetical
        # diols should be meso from cis-2-butene and an enantiomer pair from trans.
        for mol in alcohols:
            d, = (atom for atom in mol.GetAtoms() if atom.GetIsotope() == 2)
            d.SetIsotope(0)
            d.SetAtomicNum(8)
            d.SetNoImplicit(False)
            Chem.SanitizeMol(mol)
            observed.add(Chem.MolToSmiles(mol))
    assert observed == expected


@pytest.mark.parametrize("s,expected", [
    ("O=C(O)[C@@H](C)[C@@H](C)C(=O)O", "C[C@@H]1C(=O)OC(=O)[C@@H]1C"),
    ("O=C(O)CCCC(=O)O", "O=C1CCCC(=O)O1"),
])
def test_anhydride_formal_dehydration(s, expected):
    flow = generate_mechanism(s, "P2O5", show=False)
    steps = flow["steps"]
    assert len(steps) == 5 and "formal activation" in " ".join(flow["notes"])
    start = _inventory(Chem.MolFromSmiles(steps.before.iloc[0]))
    assert all(_inventory(Chem.MolFromSmiles(value)) == start for value in steps.after)
    products = Chem.CanonSmiles(steps.after.iloc[-1]).split(".")
    products.remove(expected)
    assert len(products) == 1 and CalcMolFormula(Chem.MolFromSmiles(products[0])) == "H2O11P4"


def test_quench_does_not_claim_complete_insertion():
    report, text, _ = _worked_reaction(dict(substrate="Ic1ccccc1", reagent="Mg then water", solvent="ether"))
    assert report["mechanism_status"] == "partial"
    step, = report["worked_steps"]
    assert "[Mg]" in step.before and "Workup only" in text
    assert set(Chem.CanonSmiles(step.after).split(".")) == {"c1ccccc1", "[OH-]", "[Mg+][I]"}


def test_surface_answer_is_not_an_arrow_replay():
    part = _Part(0, "A", "", "Task: mechanism\nSubstrate: CC/C(C)=C(C)/CC\nReagent: H2/Pt-C\nPath: 2")
    part.review()
    part.run()
    assert part.state == "Limited" and part.figures
    assert "Surface path 2:" in part.explanation and "Surface path 1:" not in part.explanation
    assert "syn addition" in part.explanation and "per arrow" not in part.explanation


def test_rigid_cage_alignment_does_not_justify_anti_replay():
    result = generate_mechanism("Br[C@H]1C[C@H]2CC[C@@H]1C2", "NaOtBu", "tBuOH", show=False)
    text = " ".join(result["notes"])
    assert "methylene C[2]" in text and "bridgehead C[6]" in text
    assert "no anti E2 replay" in text and result["steps"].empty
