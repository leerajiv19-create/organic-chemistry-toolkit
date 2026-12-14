"""Transfer checks outside the Chemistry Steps panel."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


@pytest.mark.parametrize("chain", ["CCC", "CCCC"])
def test_ring_opening_and_backside_closure(chain):
    cis = f"O[C@@H]1{chain}[C@@H]1Cl"
    trans = f"O[C@@H]1{chain}[C@H]1Cl"
    for substrate in (cis, canonical(cis)):
        assert not octk.reaction_outcomes(substrate, "halohydrin closure")["outcomes"]
    (epoxide,) = octk.reaction_outcomes(trans, "halohydrin closure")["outcomes"]
    diols = octk.reaction_outcomes(epoxide[0], "epoxide hydrolysis")["outcomes"]
    assert {p for p, in diols} == {
        canonical(f"O[C@@H]1{chain}[C@H]1O"),
        canonical(f"O[C@H]1{chain}[C@@H]1O"),
    }


@pytest.mark.parametrize("substrate", ["CCC(=O)Cl", "CCC(=O)OCC", "CCC(=O)OC(=O)CC"])
def test_excess_grignard_and_chemoselectivity(substrate):
    result = octk.predict_reaction(substrate, "Grignard", second="C[Mg]Cl")
    (row,) = result["candidates"].itertuples()
    assert row.products == (canonical("CCC(O)(C)C"),)
    assert row.changes["ketone"] == canonical("CCC(C)=O")
    if substrate.endswith("Cl"):
        report = octk.predict_reaction(substrate, "Gilman", second="C[Cu-]C")
        assert report["candidates"].iloc[0].products == (canonical("CCC(C)=O"),)


def test_keto_ester_second_attack_tracks_the_new_carbonyl():
    r = octk.predict_reaction("CC(=O)CCC(=O)OC", "Grignard", second="CC[Mg]Br")
    alcohols = r["candidates"].query("mechanism == 'acyl substitution then Grignard addition'")
    assert alcohols.products.tolist() == [(canonical("CC(=O)CCC(O)(CC)CC"),)]
    assert not r["favored_groups"]


@pytest.mark.parametrize("metal,partner", [("Grignard", "C[Mg]Cl"), ("RLi", "C[Li]")])
def test_nitrile_workup_and_protic_incompatibility(metal, partner):
    r = octk.predict_reaction("CCC#N", metal, second=partner)
    assert r["candidates"].products.tolist() == [(canonical("CCC(C)=O"),)]
    for substrate in ("OCCC#N", "NCCC#N"):
        assert octk.predict_reaction(substrate, metal, second=partner)["candidates"].empty


@pytest.mark.parametrize(
    "substrate,reagent,kind,expected",
    [
        ("CC=NC", "H3O+", "imine hydrolysis", ("CC=O", "CN")),
        ("CN(C)C=C", "H3O+", "enamine hydrolysis", ("CC=O", "CNC")),
        ("CCC(C)(C)O", "HBr", "SN1", ("CCC(C)(C)Br",)),
        ("CC[C@H](OS(C)(=O)=O)C", "NaSH", "SN2", ("CC[C@@H](S)C",)),
        ("CCCOS(C)(=O)=O", "KOtBu", "E2", ("CC=C",)),
    ],
)
def test_verified_arrows(substrate, reagent, kind, expected):
    r = octk.generate_mechanism(substrate, reagent, show=False)
    assert set(r["steps"].mechanism) == {kind}
    assert r["steps"].verified.all()
    assert r["steps"].charge.nunique() == r["steps"].electrons.nunique() == 1
    assert r["candidates"].products.tolist() == [tuple(sorted(map(canonical, expected)))]


def test_radical_statistics_change_the_preference():
    # Nine equivalent primary H versus one tertiary H.
    for reagent, product in (("Cl2/hv", "CC(C)CCl"), ("Br2/hv", "CC(C)(C)Br")):
        assert octk.predict_reaction("CC(C)C", reagent)["favored"] == (canonical(product),)
    assert not octk.predict_reaction("CCc1ccccc1", "Br2/hv")["favored_groups"]


def test_ionization_erases_only_the_reacting_configuration():
    result = octk.generate_mechanism("CC[C@](C)(O)C[C@H](F)C", "HBr", show=False)
    assert result["candidates"].products.tolist() == [(canonical("CCC(C)(Br)C[C@H](F)C"),)]
    assert set(result["steps"].mechanism) == {"SN1"}


def test_furan_and_alkyne_cycloadditions():
    for diene, partner, expected in [
        ("c1ccoc1", "C=C", "C1=CC2CCC1O2"),
        ("C=CC=C", "C#C", "C1=CCC=CC1"),
    ]:
        r = octk.reaction_outcomes(diene, "Diels-Alder", partner)
        assert {
            Chem.MolToSmiles(Chem.MolFromSmiles(p), isomericSmiles=False) for p, in r["outcomes"]
        } == {canonical(expected)}
    assert not octk.reaction_outcomes("c1ccccc1", "Diels-Alder", "C=C")["outcomes"]
