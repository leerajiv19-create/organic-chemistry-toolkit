from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _carbonyl_roles as roles
from organic_chemistry_toolkit import _reagent_interpreter as labels
from organic_chemistry_toolkit._independent_review import _inventory


def _resolve(m, text):
    stages = labels._stages(labels._ion_pair(labels._ordered(labels._text(text))))
    return roles._resolve(m, stages, labels._DONORS)


def _run(smiles, text, temperature=None):
    m = Chem.MolFromSmiles(smiles)
    key, donor, medium = _resolve(m, text)
    p = Chem.MolFromSmiles(donor) if donor else None
    medium = medium.replace(" ", "")
    rows = roles._predict(m, p, key, medium, temperature, [])
    assert rows
    for row in rows:
        changes = row["changes"]
        before = [m, Chem.MolFromSmiles(changes["net_inputs"])] + ([p] if p else [])
        after = [Chem.MolFromSmiles(s) for s in (*row["products"], *changes["coproducts"])]
        assert _inventory(before) == _inventory(after)
        expected, _, _ = roles._endpoint(m, p, SimpleNamespace(**row), key)
        assert (Chem.MolToSmiles(expected),) == row["products"]
        for bad in ({"net_inputs": "O"}, {"carbonyl_roles": "unassigned"}, {"coproducts": ()}):
            fake = SimpleNamespace(**dict(row, changes={**changes, **bad}))
            assert roles._endpoint(m, p, fake, key)[0] is None
    return rows, roles._preference(m, p, key, rows, medium, temperature)


def test_single_equivalent_competes_across_sites():
    rows, evidence = _run("O=CC1CC(C(C)=O)CC1", "1. 1 Equiv. PhMgBr 2. H3O+")
    assert {r["products"][0]: r["within"] for r in rows} == {
        Chem.CanonSmiles("OC(c1ccccc1)C1CC(C(C)=O)CC1"): 1,
        Chem.CanonSmiles("O=CC1CC(C(O)(C)c2ccccc2)CC1"): 0,
    }
    assert "aldehyde" in evidence
    rows, evidence = _run("CCC(=O)CCC=O", "EtMgCl (1 equiv), THF; H2O")
    assert evidence and {r["products"][0] for r in rows} == {
        Chem.CanonSmiles("CCC(=O)CCC(O)CC"), Chem.CanonSmiles("CCC(O)(CC)CCC=O")}


@pytest.mark.parametrize("smiles,temp", [("CC(=O)CCC(C)(C)C=O", None), ("CC(=O)CCC=O", 70),
                                         ("O=CCCCC1CCC1=O", None)])
def test_no_preference_for_crowding_heat_or_strain(smiles, temp):
    rows, evidence = _run(smiles, "one equivalent MeMgI; aqueous workup", temp)
    assert not evidence and len(rows) == 2 and not any(r["within"] for r in rows)


@pytest.mark.parametrize("smiles,product", [("CCC(=O)CCC=O", "CCC(O)CCC=O"),
                                             ("O=CCC[C@@H](C)CC(=O)C", "O=CCC[C@@H](C)CC(O)C")])
def test_restored_aldehyde_and_returned_glycol(smiles, product):
    (row,), evidence = _run(smiles, "ethylene glycol, H+; NaBH4; H3O+")
    assert row["products"] == (Chem.CanonSmiles(product),)
    assert "OCCO" in row["changes"]["coproducts"]
    assert "Conditional" in row["selectivity"] and not evidence


@pytest.mark.parametrize("text", [
    "2 equiv PhMgBr; H3O+", "PhMgBr; H3O+", "1 equiv MeLi; H3O+", "1 equiv PhMgBr",
    "H2O; 1 equiv PhMgBr", "1 equiv MeMgBr, MeOH; H2O", "1 equiv EtMgCl; D2O",
    "ethylene glycol; NaBH4; H3O+", "ethylene glycol, H+; H3O+; NaBH4",
    "NaBH4; ethylene glycol, H+; H3O+", "ethylene glycol, H+; NaBH4",
])
def test_dose_and_order_are_required(text):
    assert _resolve(Chem.MolFromSmiles("CCC(=O)CCC=O"), text) is None


@pytest.mark.parametrize("smiles", ["CC(=O)CC=O", "CC(=O)CCC(C)=O", "O=CCCC=O", "CC(=O)CC(O)C=O",
                                     "O=CC=CC(=O)C", "CC(=O)C.CC=O", "CC(=O)CCC=[18O]"])
def test_only_isolated_keto_aldehydes(smiles):
    m = Chem.MolFromSmiles(smiles)
    assert not _resolve(m, "1 equiv MeMgBr; H2O")
    assert not _resolve(m, "ethylene glycol, H+; NaBH4; H3O+")
