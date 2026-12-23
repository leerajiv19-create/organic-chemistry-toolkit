"""Local substitution geometry independent of atom order and CIP naming."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def reaction(stem):
    return f"morpholinone closure from alpha-{stem} amide"


@pytest.mark.parametrize("x,stem", [("Cl", "chloro"), ("Br", "bromo"), ("I", "iodo")])
@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_attack_inverts_only_the_leaving_site(x, stem, tag):
    # Feed lists methyl, X, carbonyl; product lists methyl, carbonyl
    # (ring digit), O. The single transposition cancels the tag change.
    feed = f"C[C{tag}H]({x})C(=O)N(C)[C@H](CC)C[18OH]"
    goal = f"C[C{tag}H]1[18O]C[C@@H](CC)N(C)C1=O"
    mol = Chem.MolFromSmiles(feed)
    for m in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(m, reaction(stem))
        assert report["outcomes"] == [tuple(sorted((Chem.CanonSmiles(goal), x)))]
    route = octk.plan_retrosynthesis(goal, [feed], max_steps=1, forward_depth=0,
                                    carbon_stock=True, first_match=True, show=False)
    assert route["steps"].reaction.tolist() == [reaction(stem)]
    if tag:
        wrong = feed.replace(f"[C{tag}H]", "[C@@H]" if tag == "@" else "[C@H]", 1)
        assert not octk.plan_retrosynthesis(goal, [wrong], max_steps=1, carbon_stock=True,
                                           first_match=True, show=False)["found"]


@pytest.mark.parametrize("feed", [
    "OCCNC(=O)CBr", "OCCN(C)C(=O)C(Br)(C)C", "OCCN(C)C(=O)C(Br)Br",
    "OCCCN(C)C(=O)CBr", "OCCN(CCO)C(=O)CBr", "OCCN(CCCl)C(=O)CBr",
    "OCCN(C)C(=O)C(Br)C(C)(C)C", "OCCN(C)C(=O)CCl", "OCCN(C)C(=O)CBr.C",
])
def test_no_wrong_ring_or_competing_attack(feed):
    assert not octk.reaction_outcomes(feed, reaction("bromo"))["outcomes"]
