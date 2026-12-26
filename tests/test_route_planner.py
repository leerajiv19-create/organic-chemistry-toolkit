import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def stock(target, inventory, **kwargs):
    return plan_retrosynthesis(target, inventory, stock_only=True, show=False, **kwargs)


def test_canonical_carbon_sources_and_new_connections():
    step = stock("CC(O)CC", ["CC=O", "CC[Mg]Br"], max_steps=1)["steps"].iloc[0]
    assert len(step.carbon_origins) == 4
    assert set(step.carbon_origins.values()) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    (bond,) = step.new_cc_bonds
    assert {step.carbon_origins[i] for i in bond} == {(0, 1), (1, 1)}
    product = Chem.MolFromSmiles(step.forward_product)
    assert product.GetBondBetweenAtoms(*bond)
    reduction = stock("C/C=C/C", ["CC#CC"], max_steps=1)["steps"].iloc[0]
    assert not reduction.new_cc_bonds


def test_diazonium_route_and_inventory_budget():
    target = "Fc1ccccc1"
    assert not stock(target, ["c1ccccc1"], max_steps=3)["found"]
    steps = stock(target, ["c1ccccc1"], max_steps=4)["steps"]
    assert steps.reaction.tolist() == [
        "aromatic nitration", "aromatic nitro reduction",
        "aniline diazotization", "Balz-Schiemann reaction",
    ]
    assert steps.check.eq("exact_match").all()
    assert not stock("Clc1cccc([N+]#N)c1", ["N#[N+]c1ccccc1"], max_steps=1)["found"]


def test_ai_review_requires_matching_precursors_and_target():
    from organic_chemistry_toolkit._retro_extras import _review_routes

    target = "CCOC(C)=O"
    routes = [[(target, ["CCO", "CC(O)=O"])], [(target, ["CO", "CCC(=O)O"])]]
    assert _review_routes(routes, target, 2).exact_replay.tolist() == ["esterification", "unverified"]
    with pytest.raises(ValueError, match="requested target"):
        _review_routes(routes, "CCO", 1)


def test_ai_forward_only_bridge_is_not_stock(monkeypatch):
    from organic_chemistry_toolkit import _retro_extras as ai

    def proposals(target, count):
        return ai._review_routes([[(target, ["C=C"])], [(target, ["CO"])]], target, count)

    monkeypatch.setattr(ai, "_ai_routes", proposals)
    settings = dict(ai_assist=True, max_steps=1, forward_depth=0, carbon_stock=True)
    result = stock("CC", ["C=C"], **settings)
    assert result["ai_review"].all_steps_replayed.tolist() == [True, False]
    assert result["steps"].iloc[0].ai_supported
    assert result["routes"].iloc[0].ai_supported_steps == 1
    assert not stock("CC", ["CO"], **settings)["found"]
    assert not stock("CC", ["C=C"], max_steps=1, forward_depth=0)["found"]


def test_ai_replay_traces_donor_and_rejects_wrong_stereo():
    from organic_chemistry_toolkit._retro_extras import _review_routes

    target = "CC(=O)Oc1ccccc1C(=O)O"
    inventory = ["CC(=O)OC(C)=O", "O=C(O)c1ccccc1O"]
    review = _review_routes([[(target, inventory)]], target, 1)
    assert review.iloc[0].exact_replay == "phenol acylation with anhydride"
    result = stock(target, inventory, max_steps=1, carbon_stock=True)
    assert {ref[1] for ref in result["steps"].iloc[0].route_origins.values()} == set(inventory)
    chiral = "CC[C@H](C)O"
    assert not _review_routes([[(chiral, ["CCC(C)=O"])]], chiral, 1).iloc[0].all_steps_replayed


def test_ai_unavailable_still_runs_local_search(monkeypatch):
    from organic_chemistry_toolkit import _retro_extras as ai

    def offline(*args):
        raise FileNotFoundError("Missing local models")

    monkeypatch.setattr(ai, "_ai_routes", offline)
    result = stock("CC=O", ["CCO"], ai_assist=True, max_steps=1)
    assert result["found"] and result["ai_review"].empty
    assert any("unavailable" in note for note in result["notes"])


def test_two_branches_and_budget():
    inventory = ["CCBr", "CC#N"]
    assert not stock("CCOC(C)=O", inventory, max_steps=1)["found"]
    short = stock("CCOC(C)=O", inventory, max_steps=2, carbon_stock=True)["steps"]
    alkylation = "carboxylate SN2 ester formation with a primary alkyl bromide"
    assert short.reaction.tolist() == ["nitrile hydrolysis", alkylation]
    assert short.inputs.tolist() == [("CC#N",), ("CC(=O)O", "CCBr")]
    assert {ref[1] for ref in short.iloc[-1].route_origins.values()} == set(inventory)
    assert not stock("CCOC(C)=O", ["CCBr"], max_steps=2)["found"]
    # The new Jones inverse allows ethanol to supply both branches in three steps.
    shared = stock("CCOC(C)=O", ["CCBr"])["steps"]
    assert {tuple(rows.reaction) for _, rows in shared.groupby("route")} == {
        ("halide to alcohol", "Jones primary alcohol oxidation", finish)
        for finish in ("esterification", alkylation)
    }
    result = stock("CCOC(C)=O", inventory)
    assert result["status"] == "stock matched"
    branch = result["steps"].query("reaction == 'halide to alcohol'").route
    other = result["steps"].query("reaction == 'nitrile hydrolysis'").route
    steps = result["steps"][result["steps"].route.isin(set(branch) & set(other))]
    assert set(steps.reaction) == {"halide to alcohol", "nitrile hydrolysis", "esterification"}
    available = set(inventory)
    for row in steps.itertuples():
        assert set(row.inputs) <= available
        replay = reaction_outcomes(row.inputs[0], row.reaction, *row.inputs[1:])
        assert any(row.product in group for group in replay["outcomes"])
        available.add(row.product)
    assert steps.iloc[-1]["product"] == result["target"]
    limited = stock("CCOC(C)=O", inventory, max_nodes=1)
    assert limited["limited"] and limited["expanded"] == 1 and not limited["found"]


def test_ranking_and_suggestions():
    r = stock("CCOC(C)=O", ["CCO", "CC(=O)O", "CCC(C)=O"], max_steps=1)
    assert r["steps"].reaction.tolist() == ["esterification", "Baeyer-Villiger oxidation"]
    assert r["routes"].penalty.tolist() == [1, 2]
    r = plan_retrosynthesis("CCOC(C)=O", ["CCO"], top=1, max_steps=1, show=False)
    assert r["status"] == "materials needed"
    assert r["routes"].missing[0] == ("CC(=O)O",)
    assert r["found"] == 5 and len(r["routes"]) == 1
    suggestions = plan_retrosynthesis("CCOC(C)=O", ["CCO"], top=5, max_steps=1, show=False)
    assert set(suggestions["routes"].missing.iloc[3:]) == {
        ("CC(=O)O", "CCBr"), ("CC(=O)O", "CCCl")}
    all_routes = plan_retrosynthesis("CCOC(C)=O", ["CCO"], top=3, max_steps=1, show=False)
    assert all_routes["steps"].reaction.tolist() == [
        "esterification", "alcohol acetylation with acetic anhydride", "Baeyer-Villiger oxidation"]
    assert stock("OCC", ["CCO"])["status"] == "already in stock"


@pytest.mark.parametrize(
    "target,rx", [(r"C/C=C\C", "Lindlar reduction"), ("C/C=C/C", "dissolving metal reduction")]
)
def test_geometry(target, rx):
    r = stock(target, ["CC#CC"], max_steps=1)
    assert r["steps"].reaction.tolist() == [rx]
    assert r["steps"].forward_product[0] == target


@pytest.mark.parametrize("metal", ["CC[Mg]Br", "CC[Li]"])
@pytest.mark.parametrize("depth", [0, 1, 2])
def test_ketone_attack_requires_mask_but_aldehyde_attack_can_compete(metal, depth):
    inventory = ["CC(=O)CCCCC=O", metal]
    opts = dict(forward_depth=depth, carbon_stock=True, max_nodes=24, show=False)
    target = "CCC(C)(O)CCCCC=O"
    assert not plan_retrosynthesis(target, inventory, max_steps=1, **opts)["found"]
    result = plan_retrosynthesis(target, inventory, max_steps=3, **opts)
    path = result["steps"].query("route == 1")
    assert path.reaction.tolist()[::2] == ["cyclic acetal protection", "cyclic acetal deprotection"]
    assert path.check.eq("exact_match").all()
    assert {ref[1] for ref in path.iloc[-1].route_origins.values()} == set(map(Chem.CanonSmiles, inventory))
    other = plan_retrosynthesis("CC(=O)CCCCC(O)CC", inventory, max_steps=1, **opts)
    assert any("ketone" in note for note in other["steps"].iloc[0].cautions)


def test_protected_addition_requires_compatible_profiles_and_release():
    target, inventory = "CCC(C)(O)CCCCC=O", ["CC(=O)CCCCC=O", "CC[Mg]Br"]
    keys = ["ethylene glycol/H+", "Grignard", "H2O/H+"]
    opts = dict(max_steps=3, carbon_stock=True, show=False, max_nodes=24)
    plan = plan_retrosynthesis(target, inventory, reagents=keys, **opts)
    assert plan["steps"].reagent_profile.tolist() == keys
    for control in (dict(protection=False), dict(exclude="cyclic acetal deprotection")):
        assert not plan_retrosynthesis(target, inventory, reagents=keys, **opts, **control)["found"]
    alternate = plan_retrosynthesis(target, inventory, exclude="cyclic acetal deprotection", **opts)
    assert alternate["steps"].query("route == 1").reaction.tolist() == [
        "six-membered acetal protection", "Grignard addition", "six-membered acetal deprotection"]


def test_mask_alcohol_before_metal_insertion():
    opts = dict(max_steps=4, carbon_stock=True, show=False, max_nodes=30,
                final_reaction="TBDPS deprotection", exclude="TBS alcohol protection")
    plan = plan_retrosynthesis("CC(O)CCCCO", ["OCCCCBr", "CC=O"], **opts)
    assert plan["steps"].query("route == 1").reaction.tolist() == [
        "TBDPS alcohol protection", "Grignard formation", "Grignard addition", "TBDPS deprotection"]
    assert not plan_retrosynthesis("CC(O)CCCCO", ["OCCCC[Mg]Br", "CC=O"], **opts)["found"]


def test_single_mask_does_not_resolve_two_aldehydes():
    assert not stock("O=CCC(O)CC=O", ["O=CCC(=O)CC=O"])["found"]


def test_unresolved_and_inversion():
    target = "C[C@H](O)CC"
    assert not stock(target, ["CCC(C)=O"], max_steps=1)["found"]
    review = stock(target, ["CCC(C)=O"], max_steps=1, strict_stereo=False)
    assert review["status"] == "review stereo"
    assert review["steps"].forward_product[0] == "CCC(C)O"
    assert not stock(target, ["C[C@H](Br)CC"], max_steps=1)["found"]
    assert stock(target, ["C[C@@H](Br)CC"], max_steps=1)["status"] == "stock matched"


@pytest.mark.parametrize("target,base", [("C=CCC", "KOtBu"), ("CC=CC", "NaOEt")])
def test_elimination_conditions(target, base):
    row = stock(target, ["CC(Br)CC"], max_steps=1)["steps"].iloc[0]
    assert row.conditions.startswith(base) and row.selectivity == "favored"


@pytest.mark.parametrize(
    "target,inventory,sequence",
    [
        (
            "CC(O)CCO",
            ["O=CCCO", "C[Mg]Br"],
            ["TBS alcohol protection", "Grignard addition", "TBS deprotection"],
        ),
        (
            "CC(O)CC=O",
            ["CC(=O)CC=O"],
            ["cyclic acetal protection", "NaBH4 ketone reduction", "cyclic acetal deprotection"],
        ),
    ],
)
def test_masked_routes(target, inventory, sequence):
    assert not stock(target, inventory, max_steps=1)["found"]
    r = stock(target, inventory)
    steps = r["steps"].query("route == 1")
    assert steps.reaction.tolist() == sequence
    assert steps.check.eq("exact_match").all()
    assert steps.forward_product.iloc[-1] == Chem.MolToSmiles(Chem.MolFromSmiles(target))
    assert (
        sequence[0] not in stock(target, inventory, protection=False)["steps"].get("reaction", []).values
    )


@pytest.mark.parametrize(
    "args",
    [{"max_steps": 0}, {"max_nodes": False}, {"inventory": "CCO"}, {"top": 0}, {"protection": "False"}],
)
def test_input_limits(args):
    with pytest.raises(ValueError):
        plan_retrosynthesis("CCO", show=False, **args)
