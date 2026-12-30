"""Complete inventories, stereo and actual stock in alcohol transformations."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _fluoride495 as f


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def plan(goal, stock, **options):
    settings = dict(max_steps=1, max_nodes=30, forward_depth=0, stock_only=True,
                    carbon_stock=True, review_competition=True, strict_stereo=True,
                    show=False, first_match=True)
    return octk.plan_retrosynthesis(goal, stock, **(settings | options))


def atoms(items):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for x in items for a in Chem.AddHs(Chem.MolFromSmiles(x)).GetAtoms())


@pytest.mark.parametrize("name,feeds,extra", [
    (f._DAST, ("CCC[18OH]", "CCN(CC)S([18F])(F)F"), ()),
    (f._OXAZ, ("CC(C)(C)OC(=O)[15NH][C@H](C)C[18OH]", "[13CH3]OC(C)(C)OC"), ()),
    (f._DIOLS[0], ("OC[C@@H](O)C", "CO[13C](C)(C)OC"), ()),
    (f._DIOLS[1], ("OCCCO", "COC(C)(C)[18O]C"), ()),
    (f._LOSS, ("COC(=O)[13CH](CC)C(=O)O[13CH3]",), ("O",)),
    (f._REDUCE, ("CC[18O]C(=O)CNC(=O)OC(C)(C)C",), ("[H][H]", "[H][H]")),
])
def test_atom_inventory(name, feeds, extra):
    result = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert result["outcomes"] and not result["major_outcomes"]
    for row in result["ranked_outcomes"]:
        assert atoms(feeds + extra) == atoms(row["products"])
        refs = [r for g in row["why"]["changes"]["product_origins"] for r in g]
        expected = Counter((i, j) for i, x in enumerate(feeds)
                           for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))
        assert all(refs.count(ref) == 1 for ref in expected)
        assert len(refs) == len(expected) + int(name == f._LOSS)


def test_all_three_fluoride_destinations_and_exact_labelled_stock():
    feeds = ["CCC[18OH]", "CCN(CC)S([18F])(F)F"]
    outcomes = octk.reaction_outcomes(feeds[0], f._DAST, feeds[1])["outcomes"]
    assert set(outcomes) == {
        group("CCC[18F]", "CCN(CC)S(=[18O])F", "F"),
        group("CCCF", "CCN(CC)S(=[18O])[18F]", "F"),
        group("CCCF", "CCN(CC)S(=[18O])F", "[18FH]")}
    for target in ("CCC[18F]", "CCCF"):
        step, = plan(target, feeds)["steps"].itertuples()
        assert set(step.inputs) == set(group(*feeds))
        assert step.selectivity == "unranked"
    assert not plan("CCC[18F]", ["CCCO", f._SULFUR])["found"]


@pytest.mark.parametrize("feed", [
    "CC(O)C", "CC(C)(C)O", "OCc1ccccc1", "C=CCO", "CC(C)(C)CO", "OCCO",
    "NCCO", "OCCCOC(C)(C)OC", "CC(=O)CCCO", "OCCCS", "OCCCO[Si](C)(C)C",
    "OCCC(=O)O", "OCCCBr", "OCC[CH2]C1CO1", "OCCCNC(=O)OC(C)(C)C",
])
def test_fluorination_scope(feed):
    assert not octk.reaction_outcomes(feed, f._DAST, f._SULFUR)["outcomes"]


@pytest.mark.parametrize("donor", ["F", "CN(C)S(F)(F)F", "CCN(CC)S(=O)F", "CCN(CC)S(F)(F)Cl"])
def test_no_donor_substitution(donor):
    assert not octk.reaction_outcomes("CCCO", f._DAST, donor)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_geometry_and_alcohol_oxygen(tag):
    feed = f"C[C{tag}H](F)CCO"
    target = feed[:-1] + "F"
    assert octk.reaction_outcomes(feed, f._DAST, f._SULFUR)["outcomes"] == [
        group(target, "CCN(CC)S(=O)F", "F")]
    assert plan(target, [feed, f._SULFUR])["found"]


@pytest.mark.parametrize("name,feed,goal", [
    (f._OXAZ, "CC(C)(C)OC(=O)N[C@H](CC)CO", "CC(C)(C)OC(=O)N1[C@H](CC)COC1(C)C"),
    (f._DIOLS[0], "OC[C@@H](O)C", "CC1(C)OC[C@@H](O1)C"),
    (f._DIOLS[1], "OCCCO", "CC1(C)OCCCO1"),
])
def test_closure_retains_two_methanols_and_backbone(name, feed, goal):
    donor = "COC(C)(C)[18O]C"
    step, = plan(goal, [feed, donor])["steps"].itertuples()
    assert step.reaction == name and step.coproducts == group("CO", "C[18OH]")
    assert sum(ref[1] == Chem.CanonSmiles(donor) for ref in step.route_origins.values()) == 3
    assert not plan(goal, [feed, donor], protection=False, final_reaction=name)["found"]


@pytest.mark.parametrize("name,feed", [
    (f._OXAZ, "NCCO"), (f._OXAZ, "CC(=O)NCCO"), (f._OXAZ, "CC(C)(C)OC(=O)NCCCO"),
    (f._DIOLS[0], "OC1CCCC1O"), (f._DIOLS[0], "OCC(O)CO"), (f._DIOLS[1], "OCCCCO"),
])
def test_closure_boundaries(name, feed):
    assert not octk.reaction_outcomes(feed, name, f._DMP)["outcomes"]


def test_loss_replays_distinguished_arms_without_inventing_face():
    feed = "COC(=O)[C@@](C)(CC)[13C](=O)OC"
    assert set(octk.reaction_outcomes(feed, f._LOSS)["outcomes"]) == {
        group("CCC(C)C(=O)OC", "CO", "O=[13C]=O"),
        group("CCC(C)[13C](=O)OC", "CO", "O=C=O")}
    assert plan("CCC(C)C(=O)OC", [feed])["found"]
    assert not plan("CC[C@H](C)C(=O)OC", [feed])["found"]


@pytest.mark.parametrize("feed", ["CCOC(=O)CC(=O)OCC", "COC(=O)CC(=O)O", "COC(=O)CCC(=O)OC"])
def test_dimethyl_malonate_only(feed):
    assert not octk.reaction_outcomes(feed, f._LOSS)["outcomes"]


def test_ester_reduction_then_oxazolidine():
    feed = "CCOC(=O)[C@H](CC)NC(=O)OC(C)(C)C"
    # In the target N precedes the stereocenter instead of the ester
    # carbon. Swapping those neighbours reverses the SMILES tag.
    goal = "CC(C)(C)OC(=O)N1[C@@H](CC)COC1(C)C"
    steps = plan(goal, [feed, f._DMP], max_steps=2, exclude=["ester reduction", "LiAlH4 ester reduction"])
    first, last = steps["steps"].itertuples()
    assert first.reaction == f._REDUCE and first.coproducts == ("CCO",)
    assert last.reaction == f._OXAZ and first.product in last.inputs
    assert last.coproducts == ("CO", "CO")
    assert not plan(goal.replace("@@", "@"), [feed, f._DMP], max_steps=2)["found"]
