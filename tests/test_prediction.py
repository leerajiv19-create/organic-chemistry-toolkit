"""Known outcomes and counterexamples, independent of the template scores."""

import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


@pytest.mark.parametrize("row", list(octk.reagent_reference().itertuples()), ids=lambda r: r.reagent)
def test_profile_example(row):
    report = octk.predict_reaction(row.substrate, row.reagent, second=row.second)
    assert report["status"] in {"ranked", "unranked"}
    assert not report["candidates"].empty
    assert all(any(changes.values()) for changes in report["candidates"].changes)


@pytest.mark.parametrize(
    "substrate,reagent,conditions,expected",
    [
        ("CC(Br)CC", "potassium tert-butoxide", {}, "C=CCC"),
        ("CC(Br)CC", "NaOEt", {"temperature": 80}, "CC=CC"),
        ("CC(Br)CC", "KOH", {"temperature": 20, "solvent": "water"}, "CC(O)CC"),
        ("CC(Br)CC", "NaOMe", {"solvent": "DMSO"}, "CC(OC)CC"),
        ("CC(C)(C)Br", "NaOEt", {}, "C=C(C)C"),
        ("CCBr", "NaOEt", {}, "CCOCC"),
        ("C[C@H]1CCCC[C@@H]1Br", "KOtBu", {}, "C[C@@H]1C=CCCC1"),
        ("CC(=O)CC=O", "NaBH4", {}, "CC(=O)CCO"),
        ("CC=C", "HBr", {}, "CC(Br)C"),
        ("CC(C)=C", "Br2", {"solvent": "water"}, "CC(O)(C)CBr"),
    ],
)
def test_top_choice(substrate, reagent, conditions, expected):
    result = octk.predict_reaction(substrate, reagent, **conditions)
    assert result["favored"] == (canonical(expected),)
    assert result["candidates"].iloc[0]["rank"] == "favored"


@pytest.mark.parametrize(
    "substrate,reagent,product",
    [
        ("CC=C", "HBr/ROOR", "CCCBr"),
        ("CC=C", "BH3", "CCCO"),
        ("CC#CC", "Lindlar", r"C/C=C\C"),
        ("CC#CC", "Na/NH3", "C/C=C/C"),
        ("CCO", "PCC", "CC=O"),
        ("CCO", "Jones", "CC(=O)O"),
        ("CC(=O)OC", "DIBAL-H", "CC=O"),
        ("CC(=O)OC", "LiAlH4", "CCO"),
        ("CC(=O)C", "NaBH4", "CC(O)C"),
        ("CC=O", "NH2OH", "CC=NO"),
        ("CCBr", "NaSH", "CCS"),
        ("CCBr", "NaCN", "CCC#N"),
        ("CCI", "NaOAc", "CCOC(C)=O"),
    ],
)
def test_candidate(substrate, reagent, product):
    result = octk.predict_reaction(substrate, reagent)
    assert any(canonical(product) in p for p in result["candidates"].products)


def test_unresolved_and_ties():
    r = octk.predict_reaction("CC(Br)CC", "NaOEt")
    assert r["favored"] is None and set(r["candidates"].mechanism) == {"SN2", "E2"}
    assert set(octk.predict_reaction("CC(C)(C)Br", "water")["candidates"].mechanism) == {"SN1", "E1"}
    r = octk.predict_reaction("CC=C", "Br2", solvent="water")
    assert r["favored"] is None
    assert {g[0] for g in r["favored_groups"]} == {
        canonical(s) for s in ("C[C@H](O)CBr", "C[C@@H](O)CBr")
    }


@pytest.mark.parametrize(
    "s,key",
    [
        ("CBr", "KOtBu"),
        ("CC(C)(C)Br", "NaN3"),
        ("CC(C)(C)CBr", "NaCN"),
        ("CC(=O)OC", "NaBH4"),
        ("CC1CCCCC1Br", "KOtBu"),
        ("Brc1ccccc1", "NaOMe"),
        ("CCBr", "NaBH4"),
        ("CCO", "HBr/ROOR"),
        ("ClCCBr", "NaOH"),
    ],
)
def test_abstention(s, key):
    assert octk.predict_reaction(s, key)["status"] == "no prediction"


def test_condition_guards():
    assert not octk.predict_reaction("CC=O", "Grignard", "water", second="C[Mg]Br")["favored_groups"]
    with pytest.raises(ValueError):
        octk.predict_reaction("CCBr", "unknown")
    with pytest.raises(ValueError):
        octk.predict_reaction("CCBr", "KOtBu", temperature=float("nan"))
    with pytest.raises(ValueError):
        octk.predict_reaction("CC=O", "Wittig")
    with pytest.raises(ValueError):
        octk.reaction_outcomes("CC=C", "bromination", bulky_base=True)
    r = octk.explain_product("CC(Br)CC", "dehydrohalogenation", bulky_base=True, return_details=True)
    assert r["major_outcomes"] == [("C=CCC",)] and "Hofmann" in r["selectivity"]


@pytest.mark.parametrize("key", ["HBr", "H2O/H+"])
def test_possible_shift_withholds_ranking(key):
    r = octk.predict_reaction("C=CC(C)C", key)
    assert r["status"] == "unranked" and not r["candidates"].empty
    assert any("1,2 shift" in reason for reason in r["notes"])


def test_no_beta_hydrogen():
    r = octk.predict_reaction("c1ccccc1CBr", "NaOEt")
    assert r["candidates"].mechanism.tolist() == ["SN2"]
    assert any("bearing H: []" in reason for reason in r["notes"])


@pytest.mark.parametrize(
    "substituent,geometry", [("C", "Z"), ("COC(=O)", "E"), ("N#C", "E"), ("c1ccccc1", None)]
)
def test_ylide_geometry(substituent, geometry):
    partner = substituent + "[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"
    r = octk.predict_reaction("CC=O", "Wittig", second=partner)
    if not geometry:
        assert r["favored"] is None
    else:
        assert octk.assign_ez(r["favored"][0]).iloc[0].configuration == geometry
        assert octk.check_balance(["CC=O", partner], r["favored"])["balanced"]


def test_spatial_inversion_does_not_require_label_flip():
    t = octk.stereochemical_pathway("C[C@@H](Br)CO", ["halide to nitrile"])
    assert t.before[0] == t.after[0] == "R" and t.event[0] == "inversion"
    t = octk.stereochemical_pathway(
        "C[C@H](Br)CC", ["halide to alcohol", "alcohol tosylation", "sulfonate to bromide"]
    )
    assert t.event.tolist() == ["inversion", "retention", "inversion"]
    assert t.identity.nunique() == 1 and t.before[0] == t.after[2]
    assert octk.stereochemical_pathway("CC(Br)CC", ["halide to alcohol"]).event[0] == "unresolved"
    with pytest.raises(ValueError):
        octk.stereochemical_pathway("CC(Br)CC", ["dehydrohalogenation"])
    assert (
        octk.stereochemical_pathway("C[C@H](Br)CC", ["dehydrohalogenation"], {1: "CC=CC"}).event[0]
        == "lost"
    )
