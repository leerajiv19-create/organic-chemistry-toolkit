import pytest
import organic_chemistry_toolkit as octk


@pytest.mark.parametrize(
    "formula,expected",
    [
        ("C8H8O2", 5),
        ("C6H5Cl", 4),
        ("C6H12O6", 1),
        ("CH3CH2OH", 0),
        ("C2H3N", 2),
        ("CH2BrI", 0),
        ("C2F6", 0),
        ("C4H4S", 3),
        ("C10H8", 7),
        ("CH4", 0),
    ],
)
def test_unsaturation(formula, expected):
    assert octk.degrees_of_unsaturation(formula) == expected
    assert sum(octk.formula_analysis(formula)["mass_percent"].values()) == pytest.approx(100)


@pytest.mark.parametrize(
    "formula", ["", "CO0", "c6H6", "C(OH)2", "2C", "C6H5+", "CH5", "CH6", "NaCl", "C2Xx", "C01", "CH3"]
)
def test_invalid_dou(formula):
    with pytest.raises(ValueError):
        octk.degrees_of_unsaturation(formula)


def test_combustion():
    r = octk.combustion_analysis(0.46069, 0.8802, 0.54045, 46.07)
    assert r["molecular_formula"] == "C2H6O"
    assert r["empirical_mass"] == pytest.approx(46.07, abs=0.01)
    r = octk.combustion_analysis(0.7811, 2.6406, 0.54045, 78.11)
    assert r["empirical_formula"] == "CH" and r["molecular_formula"] == "C6H6"
    assert octk.combustion_analysis(0.7811, 2.6406, 0.54045)["molecular_formula"] is None
    with pytest.raises(ValueError):
        octk.combustion_analysis(0.46, 0.88, 0.54, 60)
    with pytest.raises(ValueError):
        octk.combustion_analysis(0.01, 1, 1)


def test_constraints():
    assert octk.verify_smiles("CC(Br)CC", "C4H9Br", 137.02, 5, 0, 14, 32)["passed"]
    assert not octk.verify_smiles("C", formula="C2H6")["passed"]
    assert octk.verify_smiles("[NH4+]", formal_charge=1, valence_electrons=8)["passed"]
    for bad in ("CCO trailing-name", "C(C)(C)(C)(C)C", "*", ""):
        with pytest.raises(ValueError):
            octk.verify_smiles(bad)


def test_equations():
    r = octk.balance_reaction(["CCO", "O=O"], ["O=C=O", "O"])
    assert r["reactants"] == [("CCO", 1), ("O=O", 3)]
    assert r["products"] == [("O=C=O", 2), ("O", 3)]
    assert octk.check_balance(["[NH4+]", "[OH-]"], ["N", "O"])["balanced"]
    assert octk.check_balance(["[Na+]"], ["[Na]"])["delta"] == {"charge": -1}
    with pytest.raises(ValueError):
        octk.balance_reaction(["CCO"], ["O=C=O"])
    with pytest.raises(ValueError):
        octk.balance_reaction(["C", "O=O"], ["O=C=O", "[C-]#[O+]", "O"])
