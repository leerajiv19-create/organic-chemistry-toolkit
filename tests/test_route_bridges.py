import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def _plan(target, stock, steps, **options):
    return plan_retrosynthesis(target, stock, max_steps=steps, carbon_stock=True,
                               show=False, **options)


@pytest.mark.parametrize("target", ["CC/C=C(C)/CCC", r"CC/C=C(C)\CCC"])
def test_heated_acid_route_survives_studio_transfer(target):
    from organic_chemistry_toolkit._scheme_graph import _from_route, _solve
    from organic_chemistry_toolkit._studio_view import _review

    result = _plan(target, ["CCC(O)C(C)CCC"], 1, reagents=["H3PO4/heat"], forward_depth=0)
    board = _from_route(result["steps"].to_dict("records"))
    (_, (step,)), = _solve(board)["answers"]
    assert step.product == Chem.CanonSmiles(target)
    assert step.reagent == "H3PO4/heat"
    assert any("Other candidate sets" in line and "/" in line for line in _review(step))


@pytest.mark.parametrize("target", ["CC/C=C(C)/CCC", r"CC/C=C(C)\CCC"])
def test_flexible_dehydration_replays_each_geometry_without_selecting_one(target):
    start = "CCC(O)C(C)CCC"
    result = _plan(target, [start], 1, strict_stereo=True, forward_depth=0,
                   max_nodes=10, review_competition=True)
    step, = result["steps"].itertuples()
    assert step.forward_product == Chem.CanonSmiles(target) and step.check == "exact_match"
    assert len(step.route_origins) == 8
    assert {v[1] for v in step.route_origins.values()} == {Chem.CanonSmiles(start)}
    review, = result["competition"].itertuples()
    assert review.planner_alternatives == len(review.alternative_sets) == 3
    assert review.alternative_sets == step.other_products
    assert "E/Z unresolved" in review.preference
    assert set(review.major_sets) == {(Chem.CanonSmiles(s),) for s in ("CC/C=C(C)/CCC", r"CC/C=C(C)\CCC")}
    assert not _plan(target, ["CCC(O)C(C)CC"], 1, max_nodes=10)["found"]


def test_dehydration_removes_only_reacting_stereo_and_preserves_atom_origins():
    mol = Chem.MolFromSmiles("C[C@@H](O)CC[C@H](C)CC")
    expected = {Chem.CanonSmiles(s) for s in (
        "C/C=C/C[C@H](C)CC", r"C/C=C\C[C@H](C)CC", "C=CCC[C@H](C)CC")}
    for start in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = reaction_outcomes(start, "alcohol dehydration", explain=True)
        assert {s for s, in report["product_outcomes"]} == expected
        assert sum(bool(r.get("replay_only")) for r in report["ranked_outcomes"]) == 1
        for row in report["ranked_outcomes"]:
            origins, = row["why"]["changes"]["product_origins"]
            assert set(origins) == {(0, a.GetIdx()) for a in start.GetAtoms() if a.GetAtomicNum() == 6}
    capped = reaction_outcomes(mol, "alcohol dehydration", max_outcomes=1)
    assert capped["hit_match_cap"] and not capped["major_outcomes"]
    for start in ("CC(C)C(O)C", "OC1CCCCC1", "CCCO"):
        report = reaction_outcomes(start, "alcohol dehydration")
        assert all("/" not in s and "\\" not in s for s, in report["outcomes"])


def test_methyl_carbon_must_be_supplied_for_traced_routes():
    target = "C[C@H]1[C@H](O)CCC1"
    start = "OC1CCCC1"
    options = {"required_start": start, "max_nodes": 30}
    for stock in ([start], [start, "CC[Mg]Br"]):
        assert not _plan(target, stock, 4, **options)["found"]
    traced = _plan(target, [start, "C[Mg]Br"], 4, **options)
    assert traced["routes"].outside_stock.tolist() == [0]
    assert traced["steps"].reaction.tolist() == [
        "PCC secondary alcohol oxidation", "Grignard addition",
        "alcohol dehydration", "internal alkene hydroboration"]
    named = plan_retrosynthesis(target, [start], stock_only=True, max_steps=4, show=False, **options)
    assert named["routes"].outside_stock.tolist() == [1]
    assert "not traced to stock" in str(named["steps"].iloc[1].cautions)


def test_dehydration_hydrogenation_uses_available_intermediate():
    result = _plan("CCc1ccccc1", ["OCCc1ccccc1"], 2)
    assert result["steps"].reaction.tolist() == ["alcohol dehydration", "alkene hydrogenation"]
    assert result["steps"].iloc[1].inputs == ("C=Cc1ccccc1",)
    assert not result["routes"].outside_stock.any()


@pytest.mark.parametrize("alkene,product", [
    ("CCC1=CCCC1", "CC[C@H]1CCCC1=O"),
    ("C1=C(CC)CCCC1", "CC[C@@H]1CCCCC1=O"),
    ("CC1=CCCCCC1", "C[C@H]1CCCCCC1=O"),
])
def test_reverse_search_preserves_the_face_through_oxidation(alkene, product):
    for target in (product, product.replace("@@", "@") if "@@" in product else product.replace("@", "@@")):
        result = _plan(target, [alkene], 2, forward_depth=0, max_nodes=10)
        assert result["status"] == "stock matched"
        addition, oxidation = result["steps"].query("route == 1").itertuples()
        assert addition.reaction == "internal alkene hydroboration"
        assert addition.other_products and oxidation.inputs == (addition.forward_product,)
        assert oxidation.forward_product == Chem.CanonSmiles(target)
        assert (oxidation.forward_product,) in reaction_outcomes(
            addition.forward_product, "PCC secondary alcohol oxidation")["outcomes"]
    for options in ({"exclude": "internal alkene hydroboration"},
                    {"exclude": "PCC secondary alcohol oxidation"}):
        assert not _plan(product, [alkene], 2, forward_depth=0, **options)["found"]


def test_cyclic_ketone_variants_trace_both_stock_fragments_without_claiming_exactness():
    start, donor = "O=C1CCCCC1", "c1ccccc1[Mg]Br"
    target = "O=C1C(c2ccccc2)CCCC1"
    settings = dict(required_start=start, max_nodes=30, top=2)
    assert not _plan(target, [start, donor], 4, **settings)["found"]
    settings["allow_target_variants"] = True
    for stock, limit in (([start, donor], 3), ([start], 4), ([start, "CC[Mg]Br"], 4)):
        assert not _plan(target, stock, limit, **settings)["found"]
    result = _plan(target, [start, donor], 4, **settings)
    assert result["status"] == "target variant"
    assert result["routes"].stock_carbons.tolist() == [12, 12]
    ends = set()
    for _, path in result["steps"].groupby("route"):
        assert path.check.tolist() == ["exact_match"] * 3 + ["target_variant"]
        last = path.iloc[-1]
        ends.add(last.forward_product)
        assert {ref[1] for ref in last.route_origins.values()} == {start, Chem.CanonSmiles(donor)}
        assert len(set(last.route_origins.values())) == 12
    assert ends == {Chem.CanonSmiles(f"O=C1[C{hand}H](c2ccccc2)CCCC1") for hand in ("@", "@@")}


@pytest.mark.parametrize("target,stock,steps,ending", [
    ("CCCCc1ccccc1", ["O=Cc1ccccc1", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCC1CCCCC1", ["O=CC1CCCCC1", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCCC", ["CCC=O", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCc1ccc(F)cc1", ["O=Cc1ccc(F)cc1", "CCCO"], 4, "Mozingo reduction"),
    ("CCC[C@@H](C)CC", ["CC=O", "CC[C@H](C)CO"], 4, "Mozingo reduction"),
    ("CCCC(=O)c1ccccc1", ["C1CSC(c2ccccc2)SC1", "CCCO"], 3, "dithiane hydrolysis"),
    ("CCCCC(=O)CC", ["CCC1SCCCS1", "CCCCO"], 3, "dithiane hydrolysis"),
])
def test_autonomous_dithiane_routes_replay_from_exact_stock(target, stock, steps, ending):
    result = _plan(target, stock, steps)
    assert result["status"] == "stock matched"
    assert not result["limited"]
    route = result["routes"].iloc[0]
    assert route.steps == steps and route.outside_stock == 0
    assert route.stock_carbons == sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(target).GetAtoms())
    if steps == 4:
        assert route.longest_branch == 3
    path = result["steps"].query("route == 1")
    assert list(path.reaction.tail(2)) == ["dithiane alkylation", ending]
    available = {Chem.CanonSmiles(s) for s in stock}
    assert set(route.starting_materials) == available
    for step in path.itertuples():
        assert set(step.inputs) <= available
        replay = reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
        assert (step.product,) in replay["outcomes"]
        assert step.check == "exact_match"
        available.add(step.product)
    assert path.iloc[-1]["product"] == Chem.CanonSmiles(target)


def test_oxidize_one_alcohol_and_activate_the_other():
    stock = ["OCC1CCCCC1", "CCCO"]
    target = "CCCCC1CCCCC1"
    result = _plan(target, stock, 5)
    assert result["status"] == "stock matched"
    assert result["routes"].iloc[0].longest_branch == 4
    assert "PCC primary alcohol oxidation" in set(result["steps"].reaction)
    assert not _plan(target, stock, 4)["found"]


def test_wrong_hand_and_wrong_chain_do_not_close_the_cut():
    for alcohol in ("CC[C@@H](C)CO", "CCC(C)CO", "CCCO"):
        assert not _plan("CCC[C@@H](C)CC", ["CC=O", alcohol], 4)["found"]


def test_reverse_only_bridge_still_checks_both_branches_and_filters():
    target, stock = "CCCCC1CCCCC1", ["O=CC1CCCCC1", "CCCO"]
    result = _plan(target, stock, 4, forward_depth=0, via="CCCBr")
    assert result["found"] and not result["forward_expanded"]
    for options in ({"exclude": "dithiane formation"}, {"exclude": "dithiane alkylation"},
                    {"exclude": "Mozingo reduction"}, {"protection": False},
                    {"final_reaction": "alkene hydrogenation"}, {"via": "CCBr"}):
        assert not _plan(target, stock, 4, **options)["found"]
    limited = _plan(target, stock, 4, max_nodes=1)
    assert limited["limited"] and limited["expanded"] == 1 and not limited["found"]
