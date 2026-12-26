import pytest

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes, retrosynthesis


def test_graph_comparison_is_not_stock():
    result = plan_retrosynthesis(
        "CC1C=CCC1", ["CCCCCC", "C1CCCCC1", "CC1CCCC1"],
        max_steps=1, stock_only=True, show=False,
    )
    graphs = result["skeletons"].set_index("structure")
    assert graphs.carbon_graph.nunique() == 3
    assert set(graphs.carbons) == {6}
    assert graphs.iloc[0].branch_points == graphs.iloc[0].cycles == 1
    assert not result["found"]
    assert not any("Lindlar" in item["forward_reaction"] for item in retrosynthesis(
        "CC1C=CCC1", return_details=True
    ))


def test_first_cut_and_cross_branch_lineage():
    result = plan_retrosynthesis(
        "CCOC(C)=O", ["CCBr", "CC#N"], stock_only=True, show=False
    )
    assert result["skeletons"].iloc[0].pieces == 2
    cuts = result["disconnections"]
    # Direct substitution uses the stocked bromide. The esterification
    # branch still needs both the acid and the alcohol to be prepared.
    direct = cuts.iloc[0]
    assert direct.reaction == "carboxylate SN2 ester formation with a primary alkyl bromide"
    assert direct.in_stock == ("CCBr",) and direct.same_skeleton_only == ("CC(=O)O",)
    cut, = cuts[cuts.reaction == "esterification"].itertuples()
    assert not cut.in_stock and set(cut.same_skeleton_only) == {"CCO", "CC(=O)O"}
    last = next(
        steps.iloc[-1] for _, steps in result["steps"].groupby("route")
        if {"halide to alcohol", "nitrile hydrolysis", "esterification"} == set(steps.reaction)
    )
    assert last.route_origins == {
        0: ("starting material", "CCBr", 0), 1: ("starting material", "CCBr", 1),
        3: ("starting material", "CC#N", 1), 4: ("starting material", "CC#N", 0),
    }


@pytest.mark.parametrize("search", ["guided", "astar", "breadth", "learned"])
def test_meet_in_the_middle_requires_exact_structure_and_budget(search):
    # The discarded acid is not guessed by the inverse library.
    def solve(depth, steps):
        return plan_retrosynthesis(
            "CCC=O", ["CCCOC(C)=O"], search=search, forward_depth=depth,
            max_steps=steps, max_nodes=30, carbon_stock=True, show=False,
        )

    assert not solve(0, 2)["found"]
    assert not solve(1, 1)["found"]
    result = solve(1, 2)
    assert result["meetings"] >= 1
    assert result["expanded"] == result["forward_expanded"] + result["reverse_expanded"] <= 30
    steps = result["steps"].query("route == 1")
    assert steps.reaction.tolist() == ["ester hydrolysis", "PCC primary alcohol oxidation"]
    assert steps.iloc[-1].route_origins == {
        i: ("starting material", "CCCOC(C)=O", i) for i in range(3)
    }


def test_carbon_constraint_distinguishes_reagent_and_stock():
    kwargs = dict(max_steps=1, stock_only=True, show=False)
    assert plan_retrosynthesis("CCC#N", ["CCBr"], **kwargs)["found"]
    assert not plan_retrosynthesis("CCC#N", ["CCBr"], carbon_stock=True, **kwargs)["found"]
    result = plan_retrosynthesis(
        "CC(O)CC", ["CCBr", "CC=O"], max_steps=2, carbon_stock=True, show=False
    )
    assert result["status"] == "stock matched"
    assert {entry[1] for entry in result["steps"].iloc[-1].route_origins.values()} == {"CCBr", "CC=O"}


def test_pcc_single_site_candidates_do_not_establish_selective_monooxidation():
    reaction = "PCC primary alcohol oxidation"
    settings = dict(max_steps=1, stock_only=True, final_reaction=reaction, show=False)
    for start, target in (("OCCCCO", "O=CCCCO"), ("OCC(C)CCO", "O=CC(C)CCO")):
        assert reaction_outcomes(start, reaction)["outcomes"]
        assert not plan_retrosynthesis(target, [start], **settings)["found"]
    assert plan_retrosynthesis("O=CCC(C)(C)O", ["OCCC(C)(C)O"], **settings)["found"]


def test_ester_masked_hydride_route_preserves_carbon_and_aldehyde():
    settings = dict(max_steps=3, max_nodes=45, carbon_stock=True, show=False)
    start = "CCOC(=O)CC=O"
    assert not plan_retrosynthesis("OCCC=O", [start], protection=False, **settings)["found"]
    result = plan_retrosynthesis("OCCC=O", [start], **settings)
    steps = result["steps"].query("route == 1")
    assert steps.reaction.tolist() == [
        "cyclic acetal protection", "LiAlH4 ester reduction", "cyclic acetal deprotection",
    ]
    for step in steps.itertuples():
        assert any(step.product in group for group in reaction_outcomes(
            step.inputs[0], step.reaction
        )["outcomes"])
    assert {ref[2] for ref in steps.iloc[-1].route_origins.values()} == {3, 5, 6}


def test_long_search_stops_at_shared_budget():
    result = plan_retrosynthesis(
        "CC(O)CC", ["CCBr"], max_steps=20, max_nodes=8, forward_depth=2,
        stock_only=True, show=False,
    )
    assert result["limited"] and result["expanded"] <= 8
    for kwargs in ({"forward_depth": 3}, {"max_steps": 21}, {"carbon_stock": "False"}, {"search": "guess"}):
        with pytest.raises(ValueError):
            plan_retrosynthesis("CCO", show=False, **kwargs)


def test_equally_scored_routes_prefer_less_deactivated_arene():
    result = plan_retrosynthesis(
        "CCCc1ccc(Cl)cc1", ["c1ccccc1"], max_steps=3, stock_only=True, show=False
    )
    steps = result["steps"]
    early_chlorination = steps[
        (steps.reaction == "Friedel-Crafts propionylation") & (steps.step == 2)
    ]
    assert not early_chlorination.empty
    assert all("deactivates" in row.cautions[0] for row in early_chlorination.itertuples())
    assert result["routes"].iloc[0].caution_count == 0


@pytest.mark.parametrize("target,required,wrong", [
    ("C[C@H]1CC=CC[C@@H]1C", "C/C=C/C", "C/C=C\\C"),
    ("C[C@H]1CC=CC[C@H]1C", "C/C=C\\C", "C/C=C/C"),
])
def test_retro_cycloaddition_reconstructs_dienophile_geometry(target, required, wrong):
    settings = dict(max_steps=1, forward_depth=0, stock_only=True, show=False)
    solved = plan_retrosynthesis(target, ["C=CC=C", required], **settings)
    assert solved["status"] == "stock matched"
    assert solved["steps"].iloc[0].check == "exact_match"
    assert not plan_retrosynthesis(
        target, ["C=CC=C", wrong], allow_target_variants=True, **settings
    )["found"]


@pytest.mark.parametrize("target,allowed,wrong", [
    ("C[C@@H]1C=C[C@H](C)CC1", "C/C=C/C=C/C", "C/C=C/C=C\\C"),
    ("C[C@@H]1C=C[C@@H](C)CC1", "C/C=C/C=C\\C", "C/C=C/C=C/C"),
])
def test_reverse_diene_geometry(target, allowed, wrong):
    settings = dict(max_steps=1, forward_depth=0, stock_only=True, show=False)
    assert plan_retrosynthesis(target, [allowed, "C=C"], **settings)["found"]
    assert not plan_retrosynthesis(target, [wrong, "C=C"], **settings)["found"]


def test_both_partners_must_have_compatible_geometry():
    target = "C[C@@H]1[C@@H](C)[C@@H](C)C=C[C@H]1C"
    settings = dict(max_steps=1, forward_depth=0, stock_only=True, show=False)
    for diene, alkene, expected in [
        ("C/C=C/C=C/C", "C/C=C/C", True),
        ("C/C=C/C=C/C", "C/C=C\\C", False),
        ("C/C=C/C=C\\C", "C/C=C/C", False),
    ]:
        result = plan_retrosynthesis(target, [diene, alkene], **settings)
        assert bool(result["found"]) is expected


def test_reverse_diene_preserves_remote_alkene():
    target = "C/C=C/CC[C@@H]1C=C[C@H](C)CC1"
    settings = dict(max_steps=1, forward_depth=0, stock_only=True, show=False)
    assert plan_retrosynthesis(target, ["C/C=C/CC/C=C/C=C/C", "C=C"], **settings)["found"]
    assert not plan_retrosynthesis(target, [r"C/C=C\CC/C=C/C=C/C", "C=C"], **settings)["found"]


def test_aromatic_cut_is_explained_but_not_accepted():
    result = plan_retrosynthesis(
        "C1C=CCC2C1(C(=O)O)c1ccccc1C=C2", ["C=CC=C", "O=C(O)c1cccc2ccccc12"],
        max_steps=1, stock_only=True, show=False,
    )
    assert not result["found"]
    assert any("restores aromaticity" in note for note in result["notes"])


def test_extra_stereo_is_not_a_license_to_drop_a_requested_configuration():
    settings = dict(stock_only=True, max_steps=1, show=False)
    target = "CC1CC=CCC1C"
    stock = ["C=CC=C", "C/C=C/C"]
    assert not plan_retrosynthesis(target, stock, **settings)["found"]
    result = plan_retrosynthesis(target, stock, allow_target_variants=True, **settings)
    assert result["status"] == "target variant"
    step = result["steps"].iloc[0]
    assert step.check == "target_variant" and step.stereo_scope == "additional product stereo"
    assert "@" in step.forward_product
    assert not plan_retrosynthesis(
        "CC[C@H](C)O", ["CCC(C)=O"], allow_target_variants=True, **settings
    )["found"]


def test_annulation_flags_competing_elimination_and_preserves_carbon():
    result = plan_retrosynthesis(
        "CC1(C)CCC(C)(C)c2ccccc21", ["c1ccccc1", "CC(C)(O)CCC(C)(C)O"],
        max_steps=1, carbon_stock=True, show=False,
    )
    step = result["steps"].iloc[0]
    assert len(step.new_cc_bonds) == 2 and len(step.route_origins) == 14
    assert any("eliminate" in warning for warning in result["routes"].iloc[0].review)
