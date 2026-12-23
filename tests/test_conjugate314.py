"""Aldol alpha-H bookkeeping, acrylate attack and ordered ester cleavage."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("alpha", ["[C@H]", "[C@@H]", "C"])
def test_aldol_only_erases_local_configuration(alpha):
    start = f"CC(=O){alpha}(C)[C@@H](O)C[C@H](C)F"
    r = octk.reaction_outcomes(start, "aldol dehydration", explain=True)
    assert not r["invalid_outcomes"] and not r["major_outcomes"]
    assert {row.get("aldol_geometry") for row in r["ranked_outcomes"]} == {None, "E", "Z"}
    assert set(r["outcomes"]) == {
        (Chem.CanonSmiles(f"CC(=O){a}C(C)=C{b}C[C@H](C)F"),)
        for a, b in [("", ""), ("/", "/"), ("/", "\\")]}


def test_bracketed_alpha_isotope_and_no_removable_hydrogen():
    rx = "aldol dehydration"
    assert octk.reaction_outcomes("NC(=O)[13C@H](C)CO", rx)["outcomes"] == [
        (Chem.CanonSmiles("NC(=O)[13C](C)=C"),)]
    assert not octk.reaction_outcomes("CC(=O)C(C)(C)CO", rx)["outcomes"]
    only_d = octk.reaction_outcomes("[2H]C(C)(C(=O)C)CO", rx)
    assert not only_d["invalid_outcomes"] and not only_d["outcomes"]
    assert octk.reaction_outcomes("CC(=O)[C@@H]([2H])CO", rx)["outcomes"] == [
        (Chem.CanonSmiles("CC(=O)C([2H])=C"),)]


@pytest.mark.parametrize("label,partner,product", [
    ("Me2NH", "CNC", "CN(C)CCC(=O)OCC"),
    ("diethylamine", "CCNCC", "CCN(CC)CCC(=O)OCC"),
    ("pyrrolidine", "N1CCCC1", "CCOC(=O)CCN1CCCC1"),
])
def test_acrylate_beta_capture_and_proton_relay(label, partner, product):
    start = "CCOC(=O)C=C"
    expected = (Chem.CanonSmiles(product),)
    report = octk.predict_reaction(start, label)
    assert report["candidates"].products.tolist() == [expected]
    assert not report["favored_groups"] and not report["minor_groups"]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["mechanism"] == check["skeleton"] == "pass"
    replay = octk.generate_mechanism(start, label, show=False)["steps"]
    assert len(replay) == 3 and set(replay.independent_electrons) == {"pass"}
    assert "[O-]" in replay.iloc[0].after and "[N+]" in replay.iloc[0].after
    assert "ketone" not in replay.to_string().lower()
    assert octk.reaction_outcomes(start, "aza-Michael addition", partner)["outcomes"] == [expected]


def test_wrong_alpha_attachment_rejected():
    report = octk.predict_reaction("C=CC(=O)OC", "Me2NH")
    frame = report["candidates"]
    frame.at[frame.index[0], "products"] = (Chem.CanonSmiles("CC(N(C)C)C(=O)OC"),)
    check, = _verify(report, list(map(Chem.MolFromSmiles, ["C=CC(=O)OC", "CNC"])))
    assert check["status"] == "fail"


def test_ester_scope_does_not_expand_copper_or_acidic_path():
    start = "C=CC(=O)OCC"
    assert octk.predict_reaction(start, "Me2CuLi then H3O+")["candidates"].empty
    assert octk.predict_reaction(start, "aza-Michael", "acetic acid", second="CNC")["candidates"].empty


@pytest.mark.parametrize("acceptor,amine", [
    ("C=CC(=O)OC", "CN"), ("C=CC(=O)OC", "CN(C)C"), ("C=CC(=O)OC", "C[NH2+]C"),
    ("C=CC(=O)OC", "NCCN"), ("C=CC(=O)OC", "CNC(C)=O"),
    ("C=CC(=O)O", "CNC"), ("C=CC(=O)N", "CNC"), ("C=CCC(=O)OC", "CNC"),
    ("C=CC(=O)OCCOC(=O)C=C", "CNC"), ("C=CC(=O)OC.C", "CNC"),
    ("CC=CC(=O)OC", "CNC"), ("C=C(C)C(=O)OC", "CNC"),
])
def test_no_unsupported_acrylate_pair(acceptor, amine):
    assert not octk.reaction_outcomes(acceptor, "aza-Michael addition", amine)["outcomes"]
    assert octk.predict_reaction(acceptor, "aza-Michael", second=amine)["candidates"].empty


def _plan(goal, feeds, **kwargs):
    limits = dict(max_steps=2, forward_depth=1, stock_only=True, max_nodes=30,
                  first_match=True, carbon_stock=True, show=False)
    return octk.plan_retrosynthesis(goal, feeds, **(limits | kwargs))


def test_labelled_coupling_cut_and_mirror():
    donor = "C[15NH]CC"
    feed = "C=[13CH]C(=O)O[C@H](C)CC"
    goal = "C[15N](CC)C[13CH2]C(=O)O[C@H](C)CC"
    report = octk.predict_reaction(feed, "aza-Michael", second=donor)
    assert report["candidates"].products.tolist() == [(Chem.CanonSmiles(goal),)]
    assert report["audit"]["independent"][0]["status"] != "fail"
    replay = octk.generate_mechanism(feed, "aza-Michael", second=donor, show=False)["steps"]
    assert len(replay) == 3 and set(replay.independent_electrons) == {"pass"}
    plan = _plan(goal, [donor, feed], forward_depth=0, max_steps=1)
    assert plan["steps"].reaction.tolist() == ["aza-Michael addition"]
    for other in (feed.replace("@", "@@"), feed.replace("[13CH]", "C")):
        assert not _plan(goal, [donor, other], max_steps=1)["found"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_prepared_ester_before_aminolysis(mode):
    feeds = ["C=CC(=O)OCC", "C1CCNCC1", "CCN"]
    goal = "CCNC(=O)CCN1CCCCC1"
    result = _plan(goal, feeds, search=mode)
    assert result["steps"].reaction.tolist() == ["aza-Michael addition", "ester aminolysis"]
    for opts in (dict(exclude=["aza-Michael addition"]), dict(max_steps=1)):
        assert not _plan(goal, feeds, search=mode, **opts)["found"]


@pytest.mark.parametrize("feed,rx,target", [
    ("CC(=O)Oc1ccc(C(=O)Cl)cc1", "ester hydrolysis", "Oc1ccc(C(=O)Cl)cc1"),
    ("CC(=O)OCCC(=O)Br", "acetyl alcohol deprotection", "OCCC(=O)Br"),
    ("CCC(=O)NCC(=O)Cl", "amide hydrolysis", "NCC(=O)Cl"),
])
def test_no_selective_aqueous_cleavage(feed, rx, target):
    assert not _step((feed,), rx, Chem.CanonSmiles(target), "test")


def test_acylate_then_recover_labelled_phenol():
    stock = ["CC(=O)[18O]c1ccc(C(=O)Cl)cc1", "CCN"]
    target = "CCNC(=O)c1ccc([18OH])cc1"
    plan = _plan(target, stock)
    assert plan["steps"].reaction.tolist() == ["acid chloride aminolysis", "ester hydrolysis"]
    assert plan["steps"].iloc[1].coproducts == ("CC(=O)O",)
    assert not _plan(target, stock, exclude=["acid chloride aminolysis"])["found"]


def test_preserve_aryl_chloride_and_allow_direct_acyl_chloride_hydrolysis():
    assert _step(("CC(=O)Oc1ccc(Cl)cc1",), "ester hydrolysis",
                 Chem.CanonSmiles("Oc1ccc(Cl)cc1"), "test")
    assert _step(("CC(=O)Oc1ccc(C(=O)Cl)cc1",), "acid chloride hydrolysis",
                 Chem.CanonSmiles("CC(=O)Oc1ccc(C(=O)O)cc1"), "test")
