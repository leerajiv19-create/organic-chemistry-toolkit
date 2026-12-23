"""Transfer checks outside the Chemistry Steps panel."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


def test_double_bond_migration_preserves_remote_stereo_and_has_no_preference():
    rx = "terminal alkene isomerization"
    r = octk.reaction_outcomes("C=CC[C@H](F)C", rx)
    assert set(r["outcomes"]) == {(canonical(s),) for s in ("C/C=C/[C@H](F)C", r"C/C=C\[C@H](F)C")}
    assert not r["major_outcomes"]
    assert octk.reaction_outcomes("C=CCCC", rx, max_outcomes=1)["hit_match_cap"]
    for s in ("C=CC", "C=CC1CCCC1", "CC=CCC"):
        assert not octk.reaction_outcomes(s, rx)["outcomes"]


def test_migration_replays_both_geometries_from_stock_with_carbon_traces():
    for target in ("C/C=C/CC", r"C/C=C\CC"):
        r = octk.plan_retrosynthesis(target, ["C=CCCC"], max_steps=1, forward_depth=0,
                                    carbon_stock=True, show=False)
        assert r["status"] == "stock matched"
        step = r["steps"].iloc[0]
        assert step.forward_product == canonical(target) and step.alternatives == 1
        assert step.selectivity == "unranked" and not step.new_cc_bonds
        assert len(step.route_origins) == 5


def test_elimination_drawings_do_not_change_rank_or_assert_a_geometry():
    r = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80)
    assert r["favored"] == ("CC=CC",)
    for row in r["candidates"].itertuples():
        if row.products == ("CC=CC",):
            assert set(row.geometry_options) == {"C/C=C/C", r"C/C=C\C"}
        else:
            assert not row.geometry_options
    for s in ("OC1CCCCC1", "CC(O)C", "CC(O)C(C)C"):
        result = octk.reaction_outcomes(s, "alcohol dehydration")
        assert result["outcomes"] and not any(row["geometry_options"] for row in result["ranked_outcomes"])


@pytest.mark.parametrize("reagent,partner", [("Grignard", "CC[Mg]Cl"), ("RLi", "CC[Li]")])
def test_organometallic_proton_sources_and_control(reagent, partner):
    for s in ("C#CCCC=O", "O=CCCC(=O)NC", "O=Cc1cc[nH]c1", "O=CCCNS(=O)(=O)C"):
        assert octk.predict_reaction(s, reagent, second=partner)["candidates"].empty
    # Moving the triple bond away from the terminus removes the acidic H.
    result = octk.predict_reaction("CC#CCC=O", reagent, second=partner)
    assert result["candidates"].products.tolist() == [(canonical("CC#CCC(O)CC"),)]


def test_donor_screen_is_local_to_the_reagent():
    bad = octk.compatibility_report("CCC=O", "Grignard addition", "O=CCC[Mg]Br")
    assert bad["blocked"] and not bad["outcomes"]
    assert any("Input 2" in reason and "electrophile" in reason for reason in bad["blocked_reasons"])
    good = octk.compatibility_report("CCC=O", "Grignard addition", "C#C[Mg]Br")
    assert not good["blocked"] and good["outcomes"] == [(canonical("CCC(O)C#C"),)]


def test_no_single_site_lah_shortcut_in_a_keto_ester():
    s = "CC(=O)CCC(=O)OCC"
    assert octk.predict_reaction(s, "LiAlH4")["candidates"].empty
    assert octk.predict_reaction(s, "NaBH4")["candidates"].products.tolist() == [
        (canonical("CC(O)CCC(=O)OCC"),)
    ]


def test_five_membered_ring_elimination_is_limited_to_flexible_beta_sites():
    for s, expected in [("BrC1CCCC1", "C1=CCCC1"), ("ClC1(c2ccccc2)CCCC1", "c1ccccc1C1=CCCC1")]:
        r = octk.predict_reaction(s, "KOtBu", temperature=80)
        assert r["candidates"].products.tolist() == [(canonical(expected),)]
        assert any("five-membered" in note for note in r["notes"])
    for s in ["CC1(Br)CCCC1", "BrC1C(C)CCC1", "BrC1CC2CCCC2C1"]:
        assert octk.predict_reaction(s, "KOtBu", temperature=80)["candidates"].empty


@pytest.mark.parametrize("ring", ["C1CCCC1", "C1CCCCC1"])
def test_cycloalkyl_donor_requires_activation_and_is_not_stock_carbon(ring):
    target = "c1ccccc1" + ring
    options = {"inventory": ["c1ccccc1"], "stock_only": True, "max_steps": 1, "show": False}
    r = octk.plan_retrosynthesis(target, **options)
    reaction = r["steps"].iloc[0].reaction
    assert reaction.startswith("Friedel-Crafts cyclo")
    assert octk.reaction_outcomes("O=[N+]([O-])c1ccccc1", reaction)["blocked"]
    assert not octk.plan_retrosynthesis(target, carbon_stock=True, **options)["found"]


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


def test_allylic_abstraction_is_scoped_to_substitution():
    for start in ("C=CCCCC", "CCCC=CC"):
        result = octk.predict_reaction(start, "Br2, light")
        assert len(result["favored_groups"]) == (1 if start == "C=CCCCC" else 2)
        assert set(result["minor_groups"]) == set(result["candidates"].products) - set(result["favored_groups"])
        assert all(row.changes["allylic_abstraction"] == (row.rank == "favored")
                   for row in result["candidates"].itertuples())
        assert any("also add across" in note for note in result["notes"])
    assert not octk.predict_reaction("C=CCCCC", "Br2/hv", solvent="water")["favored_groups"]
    assert not octk.predict_reaction("C=CCC=CCC", "Br2/hv")["favored_groups"]
