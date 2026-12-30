"""Check donor identity, intermediate isolation and the real search budget."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azine481 as a, _donors481 as d, _sulfur481
from organic_chemistry_toolkit._aromatic469 import _SULFONYL
from organic_chemistry_toolkit._benzylic479 import _APPEL
from organic_chemistry_toolkit._explicit_transfers import _BOC_TRANSFER

ACYL = "primary amine addition to acyl isothiocyanate"
BOC = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"


def plan(goal, stock, depth, **kw):
    return octk.plan_retrosynthesis(goal, stock, max_steps=depth, max_nodes=30, forward_depth=1,
        first_match=True, stock_only=True, carbon_stock=True, review_competition=True, show=False, **kw)


@pytest.mark.parametrize("rule,feeds,targets", [(k, f, t) for k, *_, f, t in d._families()])
def test_complete_atom_accounting_and_inverse(rule, feeds, targets):
    report = octk.reaction_outcomes(feeds[0], rule, *feeds[1:], explain=True)
    row, = report["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, targets))
    assert Counter(x for group in row["why"]["changes"]["product_origins"] for x in group) == Counter(
        (i, j) for i, s in enumerate(feeds) for j in range(Chem.MolFromSmiles(s).GetNumAtoms()))
    assert any(c["forward_reaction"] == rule and c["forward_status"] == "exact_match"
               and Counter(c["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for c in octk.retrosynthesis(targets[0], return_details=True))


def test_ring_opening_oxygen_and_remote_stereo():
    r = octk.reaction_outcomes("C[C@H]([18OH])CC", d._DIKETENE, "[13CH2]=C1CC(=O)[17O]1")
    assert r["outcomes"] == [(Chem.CanonSmiles("C[C@H]([18O]C(=O)CC(=[17O])[13CH3])CC"),)]


@pytest.mark.parametrize("form", ["CCn1c(C)nnc1S", "CCn1c(C)n[nH]c1=S"])
def test_thiol_thione_keep_isolation_step(form):
    feeds = ["CC(=O)NN", "CCN=C=S"]
    capture, close = plan(form, feeds, 2)["steps"].itertuples()
    assert capture.reaction == d._CAPTURE and close.inputs == (capture.product,)
    assert close.coproducts == ("O",) and len(close.other_products) == 1
    assert close.selectivity == "unranked"
    assert not plan(form, feeds, 1)["found"]


def test_carbamate_does_not_replace_the_free_amine():
    feeds = ["CC(C)(C)OC(=O)NCC[15NH2]", "CC(=O)N=[13C]=S"]
    target = "CC(C)(C)OC(=O)NCC[15NH][13C](N)=S"
    capture, hydrolysis = plan(target, feeds, 2)["steps"].itertuples()
    assert capture.reaction == ACYL and hydrolysis.coproducts == ("CC(=O)O",)
    assert "thiocarbonyl" in " ".join(hydrolysis.cautions)


@pytest.mark.parametrize("alkyl,medium", [("C", "methanolic"), ("CC", "ethanolic")])
def test_oxide_acetate_meeting_counts_all_steps(alkyl, medium):
    feeds = [alkyl + "OC(=O)c1ccc(C)nc1", "OOC(=O)c1cccc(Cl)c1", "CC(=O)OC(C)=O", "CI"]
    target = alkyl + "OC(=O)c1ccc(COC)nc1"
    steps = plan(target, feeds, 4)["steps"]
    assert steps.reaction.tolist() == [a._OXIDATION, a._BOEKELHEIDE, medium + " acetate deprotection",
                                       "Williamson ether synthesis"]
    assert "quaternary" in " ".join(steps.iloc[-1].cautions)
    assert set(v[1] for v in steps.iloc[-1].route_origins.values()) == {Chem.CanonSmiles(feeds[0]), "CI"}
    # Benzylic bromination then capture by methoxide is a different route.
    # Require the acetate when testing this branch's cost and donor.
    acetate = steps.iloc[1]["product"]
    assert plan(target, feeds, 4, via=acetate)["found"]
    assert not plan(target, feeds, 3, via=acetate)["found"]
    assert not plan(target, feeds, 4, via=acetate, exclude=[a._BOEKELHEIDE])["found"]
    assert not plan(target, feeds[:2] + feeds[3:], 4, via=acetate)["found"]


def test_thiolate_activation_and_elimination():
    feeds = ["CCCO", "CS(=O)(=O)Cl", "C[34SH]"]
    first, last = plan("CCC[34S]C", feeds, 2, final_reaction=_sulfur481._STEPS[0])["steps"].itertuples()
    assert first.product == last.inputs[0] and ("C=CC",) in last.other_products


@pytest.mark.parametrize("rule,feed,partner,goal", [
    (_APPEL, "CC(=O)OCCCCO", "BrC(Br)(Br)Br", "CC(=O)OCCCCBr"),
    (_BOC_TRANSFER, "O=C(O)C1CCNCC1", BOC, "O=C(O)C1CCN(C(=O)OC(C)(C)C)CC1"),
    (_SULFONYL[0], "CS(=O)(=O)Cl", "c1cnc2[nH]ccc2c1", "c1cnc2n(S(C)(=O)=O)ccc2c1"),
    (d._ORTHO[1], "NNc1ccccn1", "CCO[13C](C)(OCC)OCC", "C[13c]1nnc2ccccn12"),
])
def test_compatible_spectators(rule, feed, partner, goal):
    assert any(Chem.CanonSmiles(goal) in g for g in octk.reaction_outcomes(feed, rule, partner)["outcomes"])


@pytest.mark.parametrize("rule,feed,partner", [
    (_APPEL, "CC(=O)CCO", "BrC(Br)(Br)Br"), (_BOC_TRANSFER, "NCCC(=O)O", BOC),
    (ACYL, "NCCN", "CC(=O)N=C=S"), (ACYL, "NCCNC", "CC(=O)N=C=S"),
    (d._DIKETENE, "NCCO", "C=C1CC(=O)O1"), (d._DIKETENE, "CCO", "CC1CC(=O)O1"),
    (d._ORTHO[0], "NNc1cccnc1", "CCOC(OCC)OCC"), (d._DIAMINE[1], "CNc1cccc(N)c1", "CCOC(C)(OCC)OCC"),
    (d._BROMO, "CC(=O)CC(=O)c1ccccc1", "BrBr"), (d._BROMO, "CC(=O)C(=O)c1ccc(O)cc1", "BrBr"),
    (d._CAPTURE, "CC(=O)NN", "CCSC#N"), (d._CAPTURE, "CC(=O)NN", "NCCN=C=S"),
])
def test_no_shortcuts(rule, feed, partner):
    assert not octk.reaction_outcomes(feed, rule, partner)["outcomes"]
