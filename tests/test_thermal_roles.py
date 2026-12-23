"""Direct checks for thermal electrocyclic site and stereochemical transfer."""

from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import _thermal_roles as thermal

HEAT = (("heat",),)
CATION = "C/C=C(C)/[CH+]/C=C/C"
CIS_D = "[2H][C@H]1C=CC=C[C@H]1[2H]"


def _smiles(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


def _check(s, expected):
    original = Chem.MolFromSmiles(s)
    for m in (original, Chem.RenumberAtoms(original, list(reversed(range(original.GetNumAtoms())))),
              Chem.MolFromSmiles(Chem.MolToSmiles(original, rootedAtAtom=2, canonical=False))):
        key = thermal._resolve(m, HEAT)
        assert key in thermal._KEYS
        rows = thermal._predict(m, key, "", None, [])
        assert sorted(row["products"][0] for row in rows) == sorted(map(_smiles, expected))
        for row in rows:
            graph, kind, note = thermal._endpoint(m, SimpleNamespace(**row), key)
            assert graph is not None, note
            assert kind == row["mechanism"]
            assert CalcMolFormula(graph, separateIsotopes=True) == CalcMolFormula(m, separateIsotopes=True)
            assert Chem.MolToSmiles(m) == _smiles(s)


def test_cis_d_disrotation_and_mirror():
    expected = [r"[2H]/C=C/C=C\C=C\[2H]", r"[2H]\C=C/C=C\C=C/[2H]"]
    _check(CIS_D, expected)
    _check(CIS_D.replace("@", "@@"), expected)
    _check("[2H][C@H]1C=CC=C[C@@H]1[2H]", [r"[2H]/C=C/C=C\C=C/[2H]"])


def test_opening_distinct_ends_central_geometry_and_remote_center():
    _check("C1C=CC=CC1", [r"C=C/C=C\C=C"])
    _check("C[C@H]1C(C)=CC=C[C@@H]1C[C@@H](C)CC",
           [r"C/C=C(C)/C=C\C=C/C[C@@H](C)CC", r"C\C=C(C)/C=C\C=C\C[C@@H](C)CC"])
    _check("C[C@H]1C=CC=CC1", [r"C/C=C/C=C\C=C", r"C\C=C/C=C\C=C"])


def test_conrotation_racemic_trans_pair_and_priority_switch():
    _check(CATION, ["C[C@H]1[C+](C)C=C[C@@H]1C", "C[C@@H]1[C+](C)C=C[C@H]1C"])
    # t-Bu now outranks the path to the cation. The alkene is Z by priority,
    # but the end methyl and the chain continue to lie on opposite sides.
    branched = "C/C=C(C(C)(C)C)/[CH+]/C=C/C"
    assert Chem.MolFromSmiles(branched).GetBondBetweenAtoms(1, 2).GetStereo() == Chem.BondStereo.STEREOZ
    _check(branched, ["C[C@H]1[C+](C(C)(C)C)C=C[C@@H]1C", "C[C@@H]1[C+](C(C)(C)C)C=C[C@H]1C"])
    _check(r"C/C=C(C)/[CH+]/C=C\C", ["C[C@H]1[C+](C)C=C[C@H]1C", "C[C@@H]1[C+](C)C=C[C@@H]1C"])


def test_symmetric_closure_avoids_resonance_duplicates():
    _check("C=C[CH+]C=C", ["C1[CH+]C=CC1"])
    _check(r"C/C=C/[CH+]/C=C\C", ["C[C@@H]1C=C[CH+][C@@H]1C"])


@pytest.mark.parametrize("s", [
    "CC1C=CC=CC1C", "C[C@H]1C=CC=CC1C", "C1CC=CC=C1.C", "C1=CCC=CC1",
    "C1=CC=CC2CCCC12", "C1=CC=CCC1C=C", "C1=CC=COC1", "C=C/C=C/C=C",
    "CC=C[CH+]C=CC", "C/C=C/[CH+]C=CC", "C/C=C/[CH-]/C=C/C", "C=C[CH+]C=C.[Cl-]",
    "CC(C)=C[CH+]C=C", "C=C[CH+]C=CC=C", "C1=C[CH+]C=C1",
])
def test_abstain(s):
    m = Chem.MolFromSmiles(s)
    assert m is not None
    assert thermal._resolve(m, HEAT) is None
    for key in thermal._KEYS:
        assert not thermal._predict(m, key, "", None, [])


def test_heat_only():
    m = Chem.MolFromSmiles(CATION)
    for stages in [(("hv",),), (("heat", "acid"),), (("heat",), ("water",))]:
        assert thermal._resolve(m, stages) is None
    key = thermal._resolve(m, HEAT)
    assert not thermal._predict(m, key, "water", None, [])
    assert not thermal._predict(m, key, "", -78, [])


def test_independent_review_checks_inventory_and_sites():
    m = Chem.MolFromSmiles(CATION)
    key = thermal._resolve(m, HEAT)
    row = SimpleNamespace(**thermal._predict(m, key, "", None, [])[0])
    for changes in ({"thermal_roles": (1, 2)}, {"net_inputs": "O"}, {"coproducts": ("O",)}):
        edited = SimpleNamespace(**{**vars(row), "changes": {**row.changes, **changes}})
        assert thermal._endpoint(m, edited, key)[0] is None


@pytest.mark.parametrize("s,bad", [
    (CIS_D, r"[2H]/C=C/C=C\C=C/[2H]"),
    (CIS_D, r"[2H]/C=C/C=C/C=C/[2H]"),
    (CIS_D, "[2H]C=CC=CC=C[2H]"),
    (CIS_D, r"[2H]/C=C/C=C\C=C\C"),
    (CATION, "C[C@H]1[C+](C)C=C[C@H]1C"),
    (CATION, "CC1[C+](C)C=CC1C"),
    (CATION, "C[C@H]1C(C)C=C[C@@H]1C"),
    (CATION, "C[C@H]1[CH+]C(C)=C[C@@H]1C"),
])
def test_independent_review_rejects_wrong_product(s, bad):
    m = Chem.MolFromSmiles(s)
    key = thermal._resolve(m, HEAT)
    row = SimpleNamespace(**thermal._predict(m, key, "", None, [])[0])
    row.products = (_smiles(bad),)
    assert thermal._endpoint(m, row, key)[0] is None
