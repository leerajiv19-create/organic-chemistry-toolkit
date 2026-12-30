"""Explicit peracid, anhydride and imidate routing."""
from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azine481 as a


PERACID = "OOC(=O)c1cc(Cl)ccc1"
ANHYDRIDE = "CC(=O)OC(C)=O"
OXIDE = "Cc1cccc[n+]1[O-]"
DIAMINE = "Nc1ccccc1N"


def group(*products):
    return tuple(sorted(map(Chem.CanonSmiles, products)))


def plan(goal, feeds, rule, depth=1):
    return octk.plan_retrosynthesis(goal, feeds, stock_only=True, carbon_stock=True,
        first_match=True, review_competition=True, strict_stereo=True, max_nodes=30,
        max_steps=depth, forward_depth=1, final_reaction=rule, show=False)


@pytest.mark.parametrize("name,forward,reverse,conditions,feeds,products", list(a._families()))
def test_examples_exact_reverse_and_complete_origins(name, forward, reverse, conditions, feeds, products):
    assert octk.reaction_outcomes(feeds[0], name, feeds[1])["outcomes"] == [group(*products)]
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and sorted(cut["precursors"]) == sorted(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(products[0], return_details=True))
    reaction = rdChemReactions.ReactionFromSmarts(forward)
    inputs = tuple(map(Chem.MolFromSmiles, feeds))
    origins = Counter((i, j) for i, mol in enumerate(inputs) for j in range(mol.GetNumAtoms()))
    for outcome in reaction.RunReactants(inputs):
        assert Counter((atom.GetIntProp("react_idx"), atom.GetIntProp("react_atom_idx"))
                       for mol in outcome for atom in mol.GetAtoms()) == origins


def test_terminal_peracid_oxygen_transfers_and_reverses():
    feed = "[18OH]OC(=O)c1cc(Cl)ccc1"
    goal = "c1ccccc1-c1cccc[n+]1[18O-]"
    pyridine = "c1ccccc1-c1ccccn1"
    result = octk.reaction_outcomes(pyridine, a._OXIDATION, feed)
    assert result["outcomes"] == [group(goal, "OC(=O)c1cc(Cl)ccc1")]
    assert plan(goal, [pyridine, feed], a._OXIDATION)["found"]
    assert not plan(goal, [pyridine, PERACID], a._OXIDATION)["found"]


def test_fused_ring_two_step_origins():
    feeds = ["c1ccc2CCCCc2n1", PERACID, ANHYDRIDE]
    target = "c1ccc2CCCC(OC(C)=O)c2n1"
    first, last = plan(target, feeds, a._BOEKELHEIDE, 2)["steps"].itertuples()
    assert first.reaction == a._OXIDATION and first.product in last.inputs
    assert last.coproducts == ("CC(=O)O",)
    # route_origins tracks carbons only; the peracid contributes no carbon.
    assert Counter(v[1] for v in last.route_origins.values()) == {Chem.CanonSmiles(feeds[0]): 9, ANHYDRIDE: 2}
    assert not plan(target, feeds[:-1], a._BOEKELHEIDE, 2)["found"]
    assert not plan("c1ccc2CCC[C@H](OC(C)=O)c2n1", feeds, a._BOEKELHEIDE, 2)["found"]


def test_competing_ortho_sites_and_symmetry():
    result = octk.reaction_outcomes("CCc1cccc(C)[n+]1[O-]", a._BOEKELHEIDE, ANHYDRIDE)
    assert set(result["outcomes"]) == {group(target, "CC(=O)O") for target in
        ("CCc1cccc(COC(C)=O)n1", "CC(OC(C)=O)c1cccc(C)n1")}
    assert not result["major_outcomes"]
    symmetric = octk.reaction_outcomes("Cc1cccc(C)[n+]1[O-]", a._BOEKELHEIDE, ANHYDRIDE)
    assert symmetric["outcomes"] == [group("Cc1cccc(COC(C)=O)n1", "CC(=O)O")]


def test_anhydride_arms_and_oxygen_label_boundary():
    donor = "[13CH3]C(=O)OC(C)=O"
    target = "[13CH3]C(=O)OCc1ccccn1"
    result = octk.reaction_outcomes(OXIDE, a._BOEKELHEIDE, donor)
    assert set(result["outcomes"]) == {group(target, "CC(=O)O"),
                                       group("CC(=O)OCc1ccccn1", "[13CH3]C(=O)O")}
    assert plan(target, [OXIDE, donor], a._BOEKELHEIDE)["found"]
    for labeled in ("CC(=O)[18O]Cc1ccccn1", "CC(=[18O])OCc1ccccn1"):
        assert not any(cut["forward_reaction"] == a._BOEKELHEIDE
                       for cut in octk.retrosynthesis(labeled, return_details=True))


def test_formimidate_with_asymmetric_diamine():
    result = octk.reaction_outcomes("Cc1ccc(N)c(N)c1", a._IMIDATES[1], "CCOC=N")
    assert set(result["outcomes"]) == {group(t, "CCO", "N") for t in
                                       ("Cc1ccc2[nH]cnc2c1", "Cc1ccc2nc[nH]c2c1")}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("rule,tail", list(zip(a._IMIDATES, ("C", "CC"))))
def test_imidate_labels_and_exact_donor(rule, tail):
    feeds = ["[15NH2]c1ccccc1[15NH2]", "c1ccccc1[13C](=N)O" + tail]
    target = "c1ccccc1-[13c]1[15n]c2ccccc2[15nH]1"
    result = octk.reaction_outcomes(feeds[0], rule, feeds[1].replace("=N", "=[15NH]"))
    assert result["outcomes"] == [group(target, "[15NH3]", tail + "O")]
    step, = plan(target, feeds, rule)["steps"].itertuples()
    assert Counter(v[1] for v in step.route_origins.values()) == dict(zip(map(Chem.CanonSmiles, feeds), (6, 7)))
    assert not plan(target, [feeds[0], feeds[1] + "C"], rule)["found"]


@pytest.mark.parametrize("feed,name,partner", [
    ("n1ccccc1", a._OXIDATION, "OOC(=O)c1ccc(Cl)cc1"),
    ("c1cc[nH]c1", a._OXIDATION, PERACID),
    ("C=Cc1ccccn1", a._OXIDATION, PERACID),
    ("CN(C)c1ccccn1", a._OXIDATION, PERACID),
    ("Cc1cc[n+]([O-])cc1", a._BOEKELHEIDE, ANHYDRIDE),
    ("CC(C)(C)c1cccc[n+]1[O-]", a._BOEKELHEIDE, ANHYDRIDE),
    ("C[C@H](CC)c1cccc[n+]1[O-]", a._BOEKELHEIDE, ANHYDRIDE),
    ("ClCc1cccc[n+]1[O-]", a._BOEKELHEIDE, ANHYDRIDE),
    ("Cc1cccc[n+]1[18O-]", a._BOEKELHEIDE, ANHYDRIDE),
    (OXIDE, a._BOEKELHEIDE, "CC(=O)[18O]C(C)=O"),
    (OXIDE, a._BOEKELHEIDE, "CC(=O)OC(CC)=O"),
    ("Nc1cccc(N)c1", a._IMIDATES[0], "CC(=N)OC"),
    (DIAMINE, a._IMIDATES[0], "CC(=N)OCC"),
    (DIAMINE, a._IMIDATES[0], "CC(=NC)OC"),
    (DIAMINE, a._IMIDATES[0], "CC(=[NH2+])OC.[Cl-]"),
])
def test_scope(feed, name, partner):
    assert not octk.reaction_outcomes(feed, name, partner)["outcomes"]
