"""Sulfonate-first substitution, stereochemical replay and stock controls."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _sulfur481 as rules


_MS, _TS = rules._STEPS
_OMS = "OS(=O)(=O)C"
_OTS = "OS(=O)(=O)c2ccc(C)cc2"


@pytest.mark.parametrize("name,tail", [(_MS, _OMS), (_TS, _OTS)])
@pytest.mark.parametrize("start,end", [("@", "@@"), ("@@", "@")])
def test_ring_inversion_with_remote_stereo_and_labels(name, tail, start, end):
    feed = f"O1C[13C{start}H]({tail})CC[C@H]1C"
    thiol = "C[C@@H](F)C[34SH]"
    target = f"O1C[13C{end}H]([34S]C[C@H](F)C)CC[C@H]1C"
    for source in (feed, Chem.CanonSmiles(feed)):
        result = octk.reaction_outcomes(source, name, thiol, explain=True)
        row, = result["ranked_outcomes"]
        assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, (target, tail)))
        origins = row["why"]["changes"]["product_origins"]
        assert Counter(ref for group in origins for ref in group) == Counter(
            (slot, atom.GetIdx()) for slot, smiles in enumerate((source, thiol))
            for atom in Chem.MolFromSmiles(smiles).GetAtoms())
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, (feed, thiol)))
               for cut in octk.retrosynthesis(target, return_details=True))


def test_both_primary_disconnections_replay_and_leaving_label_follows_oxygen():
    pairs = {frozenset(cut["precursors"]) for cut in octk.retrosynthesis("CCSC", return_details=True)
             if cut["forward_reaction"] == _MS and cut["forward_status"] == "exact_match"}
    assert pairs == {frozenset(map(Chem.CanonSmiles, pair)) for pair in
                     [("CC" + _OMS, "CS"), ("C" + _OMS, "CCS")]}
    products, = octk.reaction_outcomes("CC[18O]S(C)(=O)=O", _MS, "CS")["outcomes"]
    assert set(products) == {"CCSC", Chem.CanonSmiles("[18OH]S(C)(=O)=O")}


@pytest.mark.parametrize("feed,thiol,product", [
    ("C" + _OMS, "Sc1ccccc1", "CSc1ccccc1"),
    ("CC(C)C" + _OMS, "CCS", "CC(C)CSCC"),
    ("O1CC(" + _OMS + ")CCC1", "CS", "O1CC(SC)CCC1"),
    ("C1COCCC1" + _OMS, "CS", "C1COCCC1SC"),
    ("C1CCCC1" + _OMS, "CS", "C1CCCC1SC"),
])
def test_accessible_sites_do_not_invent_stereo(feed, thiol, product):
    products, = octk.reaction_outcomes(feed, _MS, thiol)["outcomes"]
    assert set(products) == set(map(Chem.CanonSmiles, (product, _OMS)))


def test_stock_requires_correct_configuration_and_donor():
    def plan(tag, donor):
        return octk.plan_retrosynthesis("O1C[C@@H](SCC)CCC1",
                                        [f"O1C[C{tag}H]({_OTS})CCC1", donor],
                                        max_steps=1, stock_only=True, carbon_stock=True, show=False)

    step, = plan("@", "CCS")["steps"].itertuples()
    assert step.reaction == _TS
    assert not plan("@@", "CCS")["found"]
    assert not plan("@", "C[13CH2]S")["found"]


@pytest.mark.parametrize("feed,thiol", [
    ("CC(C)(C)C" + _OMS, "CS"),
    ("CC(C)" + _OMS, "CS"),
    ("CC1CCCC1" + _OMS, "CS"),
    ("C1CC1" + _OMS, "CS"),
    ("O1CCCCC1" + _OMS, "CS"),
    ("C1CCC2CC1C2" + _OMS, "CS"),
    ("CC" + _OTS, "CS"),
    ("CC" + _OMS, "CC(=O)S"),
    ("CC" + _OMS, "SCCS"),
    ("CC" + _OMS, "CC[S-]"),
    ("CC" + _OMS, "ClCCS"),
    ("BrCC" + _OMS, "CS"),
    ("CS(=O)(=O)OCC" + _OMS, "CS"),
])
def test_outside_scope(feed, thiol):
    assert not octk.reaction_outcomes(feed, _MS, thiol)["outcomes"]
