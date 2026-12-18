"""Expected products from the diagrams and controls listed in benchmarks/v1120/phase1011.md."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def _paths(start, reagent, **kwargs):
    report = generate_mechanism(start, reagent, show=False, **kwargs)
    assert report["status"] in {"ranked", "unranked"}, report["notes"]
    paths = report["steps"]
    assert paths.verified.all() and paths.electrons_per_arrow.eq(2).all()
    products = set()
    for number, steps in paths.groupby("path"):
        assert steps.before.tolist()[1:] == steps.after.tolist()[:-1]
        assert steps.charge.nunique() == steps.electrons.nunique() == 1
        assert len({CalcMolFormula(Chem.MolFromSmiles(s), separateIsotopes=True)
                    for s in [*steps.before, *steps.after]}) == 1
        product, = report["candidates"].iloc[number - 1].products
        assert product in Chem.CanonSmiles(steps.after.iloc[-1]).split(".")
        products.add(product)
    return products, report


@pytest.mark.parametrize("start,expected", [
    (r"C/C(=N\O)c1ccc(Cl)cc1", ["CC(=O)Nc1ccc(Cl)cc1"]),
    ("C/C(=N/O)c1ccc(Cl)cc1", ["CNC(=O)c1ccc(Cl)cc1"]),
    ("CC(=NO)c1ccc(Cl)cc1", ["CC(=O)Nc1ccc(Cl)cc1", "CNC(=O)c1ccc(Cl)cc1"]),
    ("ON=C1CCCCC1", ["O=C1CCCCCN1"]),
    (r"C/C(=N\O)[C@H](F)CC", ["CC(=O)N[C@H](F)CC"]),
])
def test_beckmann_anti_and_workup(start, expected):
    products, result = _paths(start, "Beckmann")
    assert products == set(map(Chem.CanonSmiles, expected))
    assert len(result["steps"]) == 6 * len(expected)
    assert result["status"] == "unranked"
    assert all(Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("C#[N+]"))
               for s in result["steps"].query("step == 2").after)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_curtius_migrating_stereocenter_and_nitrogen(tag):
    start = f"CC[C{tag}H](F)C(=O)N=[N+]=[N-]"
    for drawing in (start, Chem.CanonSmiles(start)):
        products, result = _paths(drawing, "Curtius")
        assert products == {Chem.CanonSmiles(f"CC[C{tag}H](F)N=C=O")}
        assert "N#N" in result["steps"].after.iloc[0]
        assert len(result["steps"]) == 1
        assert "retention" in result["candidates"].stereo.iloc[0]


def test_curtius_38_12_stops_before_intramolecular_trapping():
    products, result = _paths("Nc1ccccc1C(=O)N=[N+]=[N-]", "Curtius")
    assert products == {Chem.CanonSmiles("Nc1ccccc1N=C=O")}
    assert "nearby amine" in " ".join(result["notes"])


def test_retention_is_not_a_cip_letter_rule():
    start = "ClC[C@H](C)C(=O)N=[N+]=[N-]"
    products, _ = _paths(start, "Curtius")
    assert products == {Chem.CanonSmiles("ClC[C@H](C)N=C=O")}
    letters = [Chem.FindMolChiralCenters(Chem.MolFromSmiles(s))[0][1]
               for s in [start, *products]]
    assert set(letters) == {"R", "S"}


@pytest.mark.parametrize("start,expected", [
    ("O=C1CC[C@H]2C(=O)C[C@H]2O1", "O=C1CC[C@H]2OC(=O)C[C@H]2O1"),
    ("CC(C)C[C@H](C)C(=O)[C@@H](C)CC(C)C", "CC(C)C[C@H](C)C(=O)O[C@@H](C)CC(C)C"),
    ("CC(=O)C1CCCCC1", "CC(=O)OC1CCCCC1"),
])
def test_peracid_retention_and_ring_expansion(start, expected):
    products, result = _paths(start, "Baeyer-Villiger")
    assert Chem.CanonSmiles(expected) in products
    assert result["status"] == "unranked"
    assert len(result["steps"]) == len(products) * 3
    for s in result["steps"].query("step == 1").after:
        assert Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("C([OH])OOC(=O)"))


@pytest.mark.parametrize("s,key", [
    ("O=Cc1ccccc1", "Baeyer-Villiger"), ("CC(=NOS(=O)(=O)C)CC", "Beckmann"),
    ("CCN=[N+]=[N-]", "Curtius"),
])
def test_migration_limits(s, key):
    assert generate_mechanism(s, key, show=False)["steps"].empty


@pytest.mark.parametrize("start", ["O=C1CCC(C(C)(C)C)CC1", "CC(C)(C)C1CCC(=O)CC1"])
def test_locked_chair_relative_faces_and_conditions(start):
    products, result = _paths(start, "NaBH4", solvent="MeOH")
    trans = "CC(C)(C)[C@H]1CC[C@H](O)CC1"
    assert products == {trans, "CC(C)(C)[C@H]1CC[C@@H](O)CC1"}
    assert result["candidates"]["rank"].tolist() == ["favored", "alternative"]
    assert result["candidates"].products.iloc[0] == (trans,)
    assert result["candidates"].hydride_face.isna().all()
    assert "axial hydride" in result["candidates"].stereo.iloc[0]
    assert predict_reaction(start, "NaBH4", temperature=-60)["favored"] is None
    assert predict_reaction(start, "NaBH4", solvent="THF")["favored"] is None
    assert _paths(start, "NaBH4", path_number=2)[0] == products - {trans}


def test_mobile_chair_retains_both_paths():
    products, result = _paths("CC1CCC(=O)CC1", "NaBH4")
    assert products == {"C[C@H]1CC[C@H](O)CC1", "C[C@H]1CC[C@@H](O)CC1"}
    assert result["status"] == "unranked"


def test_exam_11_2e_acyclic_control():
    products, result = _paths("CC(=O)CCC(=O)O", "NaBH4", enumerate_faces=True)
    assert products == {"C[C@H](O)CCC(=O)O", "C[C@@H](O)CCC(=O)O"}
    assert result["status"] == "unranked"
