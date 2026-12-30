"""Cross-check ionic species, local parity and grouped elemental inventories."""

from copy import deepcopy

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._ionic_reagent import _free_anion, _ionic_profile
from organic_chemistry_toolkit._product_review import _review
from organic_chemistry_toolkit._reaction_audit import _ledger, _relationships, _sites


def test_explicit_ions_keep_identity_and_template():
    assert _ionic_profile("[Na+].[O-]CC") == "NaOEt"
    assert _ionic_profile("[K+].[O-]C(C)(C)C") == "KOtBu"
    for invalid in ("[Li+].[OH-]", "[K+].[Na+].[O-]C", "[13CH3][O-]", "CCO", "[O-]C solvent"):
        assert _ionic_profile(invalid) is None
    result = kit.predict_reaction("CCBr", "[K+].[O-]C")
    assert result["favored"] == ("CCOC",)
    assert any("counterion" in note for note in result["notes"])
    assert kit.solve_synthesis_puzzle(["CCBr", "CCOC"], ["C[O-]"])["status"] == "one match"


@pytest.mark.parametrize("salt,profile", [
    ("[Na+].[O-]C(C)(C)C", "NaOtBu"),
    ("CC(C)(C)[O-].[Na+]", "NaOtBu"),
    ("[K+].CC(C)(C)[O-]", "KOtBu"),
])
def test_tert_butoxide_counterion_is_not_a_smiles(salt, profile):
    assert _free_anion(salt) == "CC(C)(C)[O-]"
    assert _ionic_profile(salt) == profile
    actual = kit.predict_reaction("CC(Br)CC", salt, "DMF")
    named = kit.predict_reaction("CC(Br)CC", profile, "DMF")
    assert actual["reagent"] == named["reagent"]
    assert not actual["candidates"].empty
    assert actual["candidates"].products.tolist() == named["candidates"].products.tolist()


def test_local_sites_and_charge_isotope_ledger():
    sites = " ".join(_sites(Chem.MolFromSmiles("CC(C)(C)Br")))
    assert "tertiary crowding" in sites and "beta H" in sites
    parse = Chem.MolFromSmiles
    assert _ledger([parse("CCBr"), parse("[OH-]")], [parse("CCO"), parse("[Br-]")]) == {}
    assert _ledger([parse("CCBr"), parse("[OH-]")], [parse("CCO")]) == {"charge": 1, "Br": -1}
    assert _ledger([parse("[2H]O")], [parse("O")]) == {"2H": -1, "H": 1}


@pytest.mark.parametrize("salt", [
    "[K+].[13CH3][18O-]", "[18O-][13CH3].[Na+]", "[13CH3][18O-]",
])
def test_tracer_uses_intact_partner_and_balances_both_paths(salt):
    substrate = "C[C@H]([81Br])CC"
    result = kit.predict_reaction(substrate, salt, "DMF")
    assert result["resolved_partner"] == "[13CH3][18O-]"
    rows = result["candidates"]
    assert set(rows.mechanism) == {"SN2", "E2"}
    ether, = rows.query("mechanism == 'SN2'").itertuples()
    assert ether.products == (Chem.CanonSmiles("C[C@@H]([18O][13CH3])CC"),)
    assert ether.changes["coproducts"] == ("[81Br-]",)
    for row in rows.query("mechanism == 'E2'").itertuples():
        assert row.changes["coproducts"] == ("[81Br-]", "[13CH3][18OH]")
    for check in result["audit"]["independent"]:
        assert check["mechanism"] == check["net_balance"] == "pass"
    steps = kit.generate_mechanism(substrate, salt, "DMF", show=False)["steps"]
    assert len(steps) == len(rows) and steps.verified.all()
    assert set(steps.independent_electrons) == {"pass"}
    assert all("[81Br-]" in s and "[13CH3]" in s and "[18O]" in s for s in steps.after)


def test_labeled_thiolate_retains_remote_configuration_and_charge_balance():
    result = kit.predict_reaction("CCBr", "[Na+].[34S-]C[C@H](C)CC", "DMF")
    row, = result["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("CC[34S]C[C@H](C)CC"),)
    check, = result["audit"]["independent"]
    assert check["isotope_positions"] == check["stereo"] == check["net_balance"] == "pass"


def test_reject_swapped_isotope_positions_despite_matching_inventory():
    from organic_chemistry_toolkit._independent_review import _verify

    result = kit.predict_reaction("CCCBr", "[K+].[13CH3]C[O-]", "DMF")
    inputs = list(map(Chem.MolFromSmiles, ["CCCBr", result["resolved_partner"]]))
    rows = result["candidates"]
    for i, row in rows.iterrows():
        if row.mechanism == "SN2":
            rows.at[i, "products"] = ("CCCO[13CH2]C",)
        else:
            row.changes["coproducts"] = ("[Br-]", "C[13CH2]O")
    checks = _verify(result, inputs)
    assert len(checks) == 2
    assert all(c["net_balance"] == "pass" and c["status"] == "fail" for c in checks)


def test_tracer_abstention_and_mixture_boundaries():
    salt = "[K+].[13CH3][O-]"
    result = kit.predict_reaction("CCBr", salt, "water")
    assert result["resolved_partner"] == "[13CH3][O-]" and result["candidates"].empty
    assert any("exchange" in note for note in result["notes"])
    with pytest.raises(ValueError, match="Partner"):
        kit.predict_reaction("CCBr", salt, second="C[O-]")
    for raw in ("[13CH3:1][O-]", "[Li+].[13CH3][O-]", salt + ".CO",
                "[K+].[18OH-]", "[13CH3]C(=O)[O-]", "[13CH3][O-] solvent"):
        assert _free_anion(raw) is None


@pytest.mark.parametrize("reagent", ["NaOH", "NaCN", "NaOMe", "NaSH", "NaOAc", "NaSMe"])
def test_displacement_independently_checks_inversion(reagent):
    report = kit.predict_reaction("C[C@H](Br)CC", reagent)
    row = report["candidates"].query("mechanism == 'SN2'").iloc[0]
    assert "backside inversion confirmed" in row.verification
    assert "net atom and charge changes match" in row.verification


def test_wrong_parity_is_excluded_even_with_correct_formula():
    mol = Chem.MolFromSmiles("C[C@H](Br)CC")
    row = {"template": "halide to alcohol", "mechanism": "SN2", "sites": {1: (0, 1)},
               "products": ("C[C@@H](O)CC",), "_origins": [[(0, 0), (0, 1), None, (0, 3), (0, 4)]]}
    assert _review(mol, [deepcopy(row)], "")[0]
    row["products"] = ("C[C@H](O)CC",)
    accepted, rejected = _review(mol, [row], "")
    assert not accepted and "inversion" in rejected[0]["reason"]


def test_relationships_preserve_unknown_stereo_isotopes_and_ez():
    structures = ["C[C@H](O)[C@H](O)C", "C[C@H](O)[C@@H](O)C", "C[C@@H](O)[C@H](O)C",
                  "CC(O)C(O)C", "C/C=C/C", "C/C=C\\C", "[13CH3]/C=C/C"]
    notes = list(_relationships(list(map(Chem.MolFromSmiles, structures))))
    assert any("meso" in n for n in notes)
    assert any("2 and 3: enantiomers" in n for n in notes)
    assert any("5 and 6: diastereomers" in n for n in notes)
    assert all("4" not in n and "7" not in n for n in notes)


def test_explicit_excess_scope_and_stereo():
    def products(smiles, reagent):
        result = kit.predict_reaction(smiles, reagent + " (excess)", enumerate_faces=True)
        assert all("net atom and charge changes match" in r.verification
                   for r in result["candidates"].itertuples())
        return set(result["candidates"].products)

    assert products("C=CCC=C", "H2/Pd-C") == {("CCCCC",)}
    assert not products("C=C=C", "H2/Pd-C")
    # Mild excess reduces the aldehyde while retaining the ordinary ester.
    assert products("CC(=O)OCC=O", "NaBH4") == {("CC(=O)OCCO",)}
    assert not products("CC(=O)OC", "NaBH4")
    assert products("CC(O)CCCO", "PCC") == {("CC(=O)CCC=O",)}
    assert len(products("CC(=O)CC(C)=O", "NaBH4")) == 3  # meso and an enantiomer pair
    e = products("C=CC/C(C)=C(/CC)C", "H2/Pd-C")
    z = products("C=CC/C(C)=C(\\CC)C", "H2/Pd-C")
    assert len(e) == len(z) == 2 and e.isdisjoint(z)


@pytest.mark.parametrize("s,key,solvent,steps", [
    ("C[C@H](Br)CC", "NaOPr", "DMF", [1, 1, 1]),
    ("OCCCCBr", "NaNH2", "", [2]),
    ("CC1C(Br)CCCC1", "NaCl", "MeOH", [2, 2, 2, 3, 3, 4]),
])
def test_balanced_replay_for_new_paths(s, key, solvent, steps):
    report = kit.generate_mechanism(s, key, solvent, show=False)
    frames = report["steps"]
    assert sorted(frames.groupby("path").size()) == steps
    if key == "NaCl":
        # Two E1 sites and both chloride and solvent capture before and after migration.
        assert set(report["candidates"].products) == {
            ("CC1=CCCCC1",), ("CC1C=CCCC1",), ("CC1CCCCC1Cl",),
            ("CC1(Cl)CCCCC1",), ("COC1CCCCC1C",), ("COC1(C)CCCCC1",),
        }
    assert frames.verified.all()
    for path, rows in frames.groupby("path"):
        actual = Chem.MolToSmiles(Chem.MolFromSmiles(rows.after.iloc[-1])).split(".")
        assert set(report["candidates"].iloc[path-1].products) <= set(actual)


def test_epoxide_bridge_and_exact_studio_transfer():
    from organic_chemistry_toolkit._scheme_graph import _from_route, _solve

    def plan(stock, target, **options):
        return kit.plan_retrosynthesis(target, [stock], stock_only=True, max_steps=2, max_nodes=100,
                                       show=False, forward_depth=2, **options)

    result = plan("OCCBr", "COCCO")
    route = result["steps"].query("route == 1")
    assert route.reaction.tolist() == ["halohydrin closure", "terminal epoxide methoxide opening"]
    assert _solve(_from_route(route.to_dict("records")))["answers"][0][0][-1] == "COCCO"
    assert not plan("OCCBr", "COCCO", exclude=["halohydrin closure"])["found"]
    assert plan("C[C@H]1CO1", "COC[C@H](C)O")["found"]
    assert not plan("C[C@H]1CO1", "COC[C@@H](C)O")["found"]
    restricted = plan("CC(Br)CC", "CC=CC", reagents=["NaOEt"])
    board = _from_route(restricted["steps"].query("route == 1").to_dict("records"))
    assert board["arrows"][0][3:] == ["NaOEt", "", "80"]
    assert _solve(board)["answers"][0][1][0].rank == "favored"
