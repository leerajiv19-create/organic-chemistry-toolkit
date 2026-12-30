import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


@pytest.mark.parametrize("reagent,alkoxy,formula", [
    ("H+, CH3OH", "OC", "C8H18O2"),
    ("EtOH/H+", "OCC", "C9H20O2"),
])
@pytest.mark.parametrize("tag,inverted", [("@", "@@"), ("@@", "@")])
def test_acidic_opening(reagent, alkoxy, formula, tag, inverted):
    # Ring digit and replacement branch occupy the same local ligand slot.
    mol = Chem.MolFromSmiles(f"CC[C{tag}]1(C)[C{tag}H](O1)CC")
    preferred = Chem.CanonSmiles(f"CC[C{inverted}]({alkoxy})(C)[C{tag}H](O)CC")
    alternative = Chem.CanonSmiles(f"CC[C{tag}](O)(C)[C{inverted}H]({alkoxy})CC")
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    for source, faces in [(mol, False), (reverse, True)]:
        for root in range(source.GetNumAtoms()):
            smiles = Chem.MolToSmiles(source, rootedAtAtom=root, canonical=False)
            result = k.predict_reaction(smiles, reagent, enumerate_faces=faces)
            table = result["candidates"]
            assert result["favored"] == (preferred,)
            assert table.products.tolist() == [(preferred,), (alternative,)]
            assert table.formula.tolist() == [(formula,), (formula,)]
            assert not result["minor_groups"] and not result["excluded"]
            assert all(check["stereo"] == check["net_balance"] == "pass"
                       for check in result["audit"]["independent"])
            if alkoxy == "OC":
                assert set(k.reaction_outcomes(smiles, "epoxide methanol opening")["outcomes"]) == {
                    (preferred,), (alternative,)}


def test_remote_center_and_replay():
    source = "C[C@H](CC)C[C@]1(C)CO1"
    result = k.predict_reaction(source, "MeOH/H+", solvent="methanol")
    assert result["favored"] == (Chem.CanonSmiles("C[C@H](CC)C[C@@](OC)(C)CO"),)
    flow = k.generate_mechanism(source, "MeOH/H+", show=False)
    assert flow["steps"].groupby("path").size().tolist() == [3, 3]
    assert set(flow["steps"].independent_electrons) == {"pass"}


@pytest.mark.parametrize("source,expected", [
    ("CC1CO1", {"CCOC(C)CO", "CCOCC(C)O"}),
    ("C1CO1", {"CCOCCO"}),
])
def test_no_unique_tertiary_site(source, expected):
    result = k.predict_reaction(source, "EtOH/H+", solvent="ethanol")
    assert not result["favored"]
    assert set(result["candidates"].products) == {(s,) for s in expected}


@pytest.mark.parametrize("source,solvent", [
    ("CC1(C)CO1", "water"), ("CC1(C)CO1", "ethanol"), ("CC1(C)CO1", "MeOH/H2O"),
    ("C=CC1CO1", ""), ("C1OC1CC1OC1", ""), ("C1OC1CO", ""), ("C1OC1.C", ""),
])
def test_out_of_scope(source, solvent):
    assert k.predict_reaction(source, "MeOH/H+", solvent=solvent)["candidates"].empty
