"""Regression cases from the independent 1.11.7 audit."""
from pathlib import Path
import re
import tomllib

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("s", ["CC", "c1ccccc1", "C[C@H](O)CC", "CC(C)C", "[13CH3]CC"])
def test_map_labels_do_not_change_nmr(s, capsys):
    mol = Chem.MolFromSmiles(s)
    for i, atom in enumerate(mol.GetAtoms(), 10):
        atom.SetAtomMapNum(i)
    saved = Chem.MolToSmiles(mol)
    for predict, diagram in ((octk.predict_h_nmr, octk.hydrogen_nmr),
                             (octk.predict_c_nmr, octk.carbon_nmr)):
        assert predict(mol).equals(predict(s))
        diagram(mol)
        mapped = capsys.readouterr().out
        diagram(s)
        assert mapped == capsys.readouterr().out
    assert Chem.MolToSmiles(mol) == saved


@pytest.mark.parametrize("a,b,expected", [
    ("CC", "[CH3:1][CH3:2]", "Identical compounds"),
    ("[CH3:1][CH3:2]", "[CH3:4][CH3:5]", "Identical compounds"),
    ("C", "[13CH4]", "Different isotopic composition"),
    ("CCO", "[13CH3]CO", "Different isotopic composition"),
    ("O", "[2H]O[2H]", "Different isotopic composition"),
    ("[13CH3]CO", "C[13CH2]O", "Positional isotopomers"),
    ("CCO", "COC", "Constitutional isomers"),
    ("C[C@H](F)Cl", "[CH3:8][C@@H:4](F)Cl", "Enantiomers"),
    ("C/C=C/C", "C/C=C\\C", "Diastereomers"),
])
def test_isomer_relationship(a, b, expected, capsys):
    octk.compare_isomers(a, b)
    assert capsys.readouterr().out.strip() == expected


@pytest.mark.parametrize("s,counts", [
    ("[2H]O[2H]", []), ("C[2H]", [3]), ("C[3H]", [3]),
    ("O", [2]), ("[1H]O[1H]", [2]), ("[2H]O", [1]),
])
def test_only_protons_in_diagrams_and_tables(s, counts, capsys):
    octk.hydrogen_nmr(s)
    text = capsys.readouterr().out
    assert list(map(int, re.findall(r"Signal \d+: (\d+) H", text))) == counts
    assert octk.predict_h_nmr(s).H.tolist() == counts


@pytest.mark.parametrize("s", ["CC.CC", "C.C=C"])
def test_mixture_is_not_a_single_dbe(s):
    with pytest.raises(ValueError, match="connected"):
        octk.unsaturation(s)


@pytest.mark.parametrize("bad", [-1, 0, float("inf"), float("nan"), True])
def test_invalid_coefficients(bad):
    with pytest.raises(ValueError, match="positive and finite"):
        octk.atom_economy([("CCO", 2), ("O", bad)], "CCO")
    with pytest.raises(ValueError, match="positive and finite"):
        octk.atom_economy([("CCO", 1)], "CCO", bad)


def test_atom_economy_hydration():
    assert octk.atom_economy([("C=C", 0.5), ("O", 0.5)], "CCO", 0.5) == pytest.approx(100)


def test_epoxide_workup_matches_explanation():
    result = octk.generate_mechanism("CC1CO1", "NaOMe", solvent="MeOH", show=False)
    notes = " ".join(result["notes"]).lower()
    assert "water to protonate" in notes and "methanol protonates" not in notes
    first, last = result["steps"].itertuples()
    assert first.after == last.before and "[H]O[H]" in last.before
    assert Chem.CanonSmiles(last.after) == Chem.CanonSmiles("COCC(C)O.[OH-]")


def test_package_description_links_to_release_files():
    root = Path(__file__).resolve().parents[1]
    project = tomllib.loads((root / "pyproject.toml").read_text("utf8"))["project"]
    prefix = f"{project['urls']['Repository']}/blob/v{project['version']}/"
    links = re.findall(r"\]\(([^)]+)\)", (root / project["readme"]).read_text("utf8"))
    assert all(url.startswith(prefix) and (root / url[len(prefix):]).is_file() for url in links)
    assert {prefix + f for f in ("COURSE_STUDIO.md", "INDEPENDENT_REVIEW.md", "CHANGELOG.md")} <= set(links)
