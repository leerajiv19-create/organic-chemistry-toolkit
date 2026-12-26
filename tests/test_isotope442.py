from random import Random

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import check_balance
from organic_chemistry_toolkit._parameter_help import _parameters
from organic_chemistry_toolkit.dashboard_ui import _tool_defaults


def test_editable_practice_example_and_element_default():
    fields = _tool_defaults("check_balance", check_balance)
    assert fields["isotope_aware"] is True
    assert ("isotope_aware", "default: False") in {
        (key, status) for key, status, help_text in _parameters("check_balance", check_balance)
        if "[2H]" in help_text
    }
    result = check_balance(**fields)
    assert result["balanced"]
    assert result["products"] == {"C": 2, "H": 4, "[2H]": 2, "charge": 0}
    fields["products"] = ["CC"]
    assert check_balance(**fields)["delta"] == {"[2H]": -2, "H": 2}
    fields.pop("isotope_aware")
    totals = {"C": 2, "H": 6, "charge": 0}
    assert check_balance(**fields) == dict(balanced=True, delta={}, reactants=totals, products=totals)


@pytest.mark.parametrize("before,after,delta", [
    ("[13CH4]", "[14CH4]", {"[13C]": -2, "[14C]": 2}),
    ("C", "[12CH4]", {"C": -2, "[12C]": 2}),
    ("[2H]O", "[3H]O", {"[2H]": -2, "[3H]": 2}),
    ("[18OH-]", "[OH-]", {"[18O]": -2, "O": 2}),
])
def test_label_changes_with_coefficients(before, after, delta):
    sides = ([(before, 2)], [after, after])
    assert check_balance(*sides)["balanced"]
    result = check_balance(*sides, isotope_aware=True)
    assert not result["balanced"] and result["delta"] == delta


def test_charge_and_label_location_are_distinct_questions():
    assert check_balance(["[37Cl-]"], ["[37Cl]"], isotope_aware=True)["delta"] == {"charge": 1}
    assert check_balance(["[13CH3]CO"], ["C[13CH2]O"], isotope_aware=True)["balanced"]
    with pytest.raises(ValueError, match="isotope_aware"):
        check_balance(["C"], ["C"], isotope_aware="False")


def test_generated_atom_order_and_maps_preserve_label_diagnostics():
    rng = Random(442)
    reference = ["[13CH3]C[18O][2H]", "[Na+]"]
    mol = Chem.AddHs(Chem.MolFromSmiles(reference[0]))
    for _ in range(20):
        order = list(range(mol.GetNumAtoms()))
        rng.shuffle(order)
        variant = Chem.RenumberAtoms(mol, order)
        for i, atom in enumerate(variant.GetAtoms(), 1):
            atom.SetAtomMapNum(i)
        for mass, expected in [(18, {}), (17, {"[18O]": -1, "[17O]": 1})]:
            next(a for a in variant.GetAtoms() if a.GetAtomicNum() == 8).SetIsotope(mass)
            products = ["[Na+:99]", Chem.MolToSmiles(variant, canonical=False)]
            result = check_balance(reference, products, isotope_aware=True)
            assert result["delta"] == expected
            assert result["balanced"] == (not expected)
