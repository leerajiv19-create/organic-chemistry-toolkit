import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _unmask_alcohol


def releases(target, *available):
    target = Chem.CanonSmiles(target)
    prepared = {Chem.CanonSmiles(s): () for s in available}
    return {(s["inputs"][0], s["reaction"]) for s, in
            _unmask_alcohol(target, Chem.MolFromSmiles(target), prepared)}


def test_actual_labelled_mask_and_configuration():
    feed = "[13CH3]OC[18O][C@H](C)CC"
    other = feed.replace("@", "@@")
    target = "[18OH][C@H](C)CC"
    assert releases(target, feed, other) == {(Chem.CanonSmiles(feed), "MOM deprotection")}
    assert not releases(target, other)
    assert not releases(target.replace("18", ""), feed)


def test_no_match_for_other_ether_or_acetal():
    assert not releases("CCCO", "CCCOCCC", "CCCOC(C)OC", "CCCOCOCC")


@pytest.mark.parametrize("tail", ["CC1CO1", "CC(=O)Cl", "CC(OC)OC", "CCOC(=O)OC(C)(C)C",
                                  "CCO[Si](C)(C)C", "CCOC(=O)Cl"])
def test_acid_sensitive_groups(tail):
    assert not releases("O" + tail, "COCO" + tail)


def test_formylation_before_unmasking_and_esterification():
    stock = ["COCOCCCc1cccc(Br)c1", "CN(C)[13CH]=O", "CCC(=O)Cl"]
    goal = "CCC(=O)OCCCc1cccc([13CH]=O)c1"
    route = octk.plan_retrosynthesis(goal, stock, max_steps=3, max_nodes=30,
        forward_depth=1, stock_only=True, strict_stereo=True, first_match=True,
        carbon_stock=True, review_competition=True, show=False)
    assert route["found"]
    first, release, last = route["steps"].itertuples()
    assert "formylation with DMF" in first.reaction
    assert release.reaction == "MOM deprotection" and release.inputs == (first.product,)
    assert last.reaction == "alcohol acylation with acid chloride"
    assert release.product in last.inputs
    assert sum(r[1] == Chem.CanonSmiles(stock[1]) for r in last.route_origins.values()) == 1
