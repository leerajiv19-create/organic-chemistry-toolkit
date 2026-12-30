"""Competition and independently replayed cuts with exact protecting groups."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _protection501 as p


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def plan(goal, feeds, rule, **kw):
    return octk.plan_retrosynthesis(
        goal, feeds, final_reaction=rule, max_steps=1, forward_depth=0, max_nodes=30,
        stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        first_match=True, show=False, **kw,
    )


@pytest.mark.parametrize("rule,feed,first,second", [
    (p._PHENOL, "C[15NH][C@H](C)c1ccc([18OH])cc1",
     "C[15N](C(=O)OC(C)(C)C)[C@H](C)c1ccc([18OH])cc1",
     "C[15NH][C@H](C)c1ccc([18O]C(=O)OC(C)(C)C)cc1"),
    (p._DIAMINES[0], "NCC[15NH2]", "CC(C)(C)OC(=O)NCC[15NH2]", "NCC[15NH]C(=O)OC(C)(C)C"),
    (p._DIAMINES[1], "CNCCNCC", "CN(C(=O)OC(C)(C)C)CCNCC", "CNCCN(CC)C(=O)OC(C)(C)C"),
    (p._AZOLES[0], "Cc1cc[15nH]n1", "Cc1cc[15n](C(=O)OC(C)(C)C)n1", "Cc1cc[15n]n1C(=O)OC(C)(C)C"),
    (p._AZOLES[1], "Cc1cnc[nH]1", "Cc1cncn1C(=O)OC(C)(C)C", "Cc1cn(C(=O)OC(C)(C)C)c[nH0]1"),
])
def test_both_sites_replay_with_exact_donor(rule, feed, first, second):
    for goal, rival in ((first, second), (second, first)):
        step, = plan(goal, [feed, p._DONOR], rule)["steps"].itertuples()
        assert step.selectivity == "unranked"
        assert step.other_products == (group(rival, "CC(C)(C)O", "O=C=O"),)
        assert sum(ref[1] == p._DONOR for ref in step.route_origins.values()) == 5
    assert not plan(first, [feed], rule)["found"]
    assert not plan(first, [feed, p._DONOR], rule, protection=False)["found"]


@pytest.mark.parametrize("rule,feed", [
    (p._PHENOL, "Oc1ccc([C@@H]2C[15NH]CCO2)cc1"),
    (p._AZOLES[0], "C/C=C/c1cc[15nH]n1"),
    (p._AZOLES[1], "Fc1ccc2[nH]cnc2c1"),
])
def test_labelled_donor_orientations_and_atom_balance(rule, feed):
    donor = "CC(C)(C)O[13C](=O)[17O]C(=O)OC(C)(C)C"
    report = octk.reaction_outcomes(feed, rule, donor, explain=True)
    assert len(report["outcomes"]) == 4 and not report["major_outcomes"]
    assert sum("O=[13C]=[17O]" in g for g in report["outcomes"]) == 2
    for row in report["ranked_outcomes"]:
        origins = row["why"]["changes"]["product_origins"]
        assert Counter(ref for g in origins for ref in g) == Counter(
            (i, j) for i, x in enumerate((feed, donor)) for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))
        assert atoms((feed, donor)) == atoms(row["products"])


def atoms(items):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in items
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def test_exact_donor_stereo_and_symmetry():
    goal = "CN(C(=O)OC(C)(C)C)[C@H](C)c1ccc(O)cc1"
    feed = "CN[C@H](C)c1ccc(O)cc1"
    assert not plan(goal, [feed.replace("@", "@@"), p._DONOR], p._PHENOL)["found"]
    assert not plan(goal, [feed, "CCOC(=O)OC(=O)OC(C)(C)C"], p._PHENOL)["found"]
    assert len(octk.reaction_outcomes("N1CCNCC1", p._DIAMINES[1], p._DONOR)["outcomes"]) == 1
    assert len(octk.reaction_outcomes("c1cc[nH]n1", p._AZOLES[0], p._DONOR)["outcomes"]) == 1


@pytest.mark.parametrize("rule,feeds", [
    (p._PHENOL, ("NCCc1ccc(O)cc1", "CC(=O)NCc1ccc(O)cc1", "CNCc1cc(O)cc(O)c1", "CNCCO")),
    (p._DIAMINES[0], ("NCCNC", "NCN", "NCCNCCN", "NCCO")),
    (p._DIAMINES[1], ("CNCCNC(=O)C", "NCCNC", "N1CCN(C)CC1")),
    (p._AZOLES[0], ("c1cc[nH]c1", "Cn1nccc1", "Nc1cc[nH]n1", "c1nn[nH]c1")),
    (p._AZOLES[1], ("c1nccn1CC", "Oc1cnc[nH]1", "c1[nH]ncc1")),
])
def test_scope(rule, feeds):
    for feed in feeds:
        assert not octk.reaction_outcomes(feed, rule, p._DONOR)["outcomes"]


def test_indole_release_and_acid_conflicts():
    feed = "CC(C)(C)OC(=O)[15n]1cc(C)c2ccccc21"
    goal = "[15nH]1cc(C)c2ccccc21"
    step, = plan(goal, [feed], p._RELEASE)["steps"].itertuples()
    assert step.coproducts == group("O=C=O", "C=C(C)C")
    for other in ("CC(C)(C)OC(=O)n1nccc1", feed.replace("cc(C)", "cc(C(OC)OC)"),
                  feed.replace("CC(", "[13CH3]C(")):
        assert not octk.reaction_outcomes(other, p._RELEASE)["outcomes"]
