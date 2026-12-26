"""2-Pyridone ambident substitution, exact cuts and stock-only replay."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _pyridone_transfer as transfer


_LACTAM = "O=c1cccc[nH]1"


def _group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def _outcomes(partner, lactam=_LACTAM):
    groups = set()
    for name in transfer._STEPS:
        report = octk.reaction_outcomes(partner, name, lactam, explain=True)
        assert not report["major_outcomes"]
        groups.update(report["outcomes"])
    return groups


@pytest.mark.parametrize("tail", ["Br", "I", "Cl", "OS(=O)(=O)C", "OS(=O)(=O)c1ccc(C)cc1"])
def test_exact_primary_donor_two_unranked_product_groups(tail):
    assert _outcomes("CC" + tail) == {
        _group("CCn1ccccc1=O", tail), _group("CCOc1ccccn1", tail)}


def test_both_cuts_restore_drawn_lactam_and_specific_donor_with_remote_stereo():
    lactam = "[18O]=c1cc(C)cc[15nH]1"
    chain = "C[C@@H](F)[13CH2]"
    for name, _, reverse, _, _, expected in transfer._families():
        tail = expected[1]
        inputs = (chain + tail, lactam)
        target = chain + ("[15n]1ccc(C)cc1=[18O]" if "N-alkylation" in name
                          else "[18O]c1cc(C)cc[15n]1")
        assert octk.reaction_outcomes(inputs[0], name, lactam, explain=True)["outcomes"] == [
            _group(target, tail)]
        rxn = ReactionFromSmarts(reverse)
        assert rxn.Validate() == (0, 0)
        cuts, = rxn.RunReactants((Chem.MolFromSmiles(target),))
        for mol in cuts:
            Chem.SanitizeMol(mol)
        assert tuple(map(Chem.MolToSmiles, cuts)) == tuple(map(Chem.CanonSmiles, inputs))


@pytest.mark.parametrize("partner", ["CC(C)Br", "CC(C)(C)CBr", "C=CBr", "BrCCCl",
                                     "OCCBr", "BrCCOS(=O)(=O)C", "NCCBr"])
def test_exclude_non_primary_or_competing_handles(partner):
    assert not _outcomes(partner)


@pytest.mark.parametrize("ring", ["Oc1ccccn1", "O=c1cc[nH]cc1", "Cn1ccccc1=O",
                                  "O=c1cc(O)cc[nH]1", "O=c1cccn[nH]1"])
def test_no_implicit_tautomer_swap_wrong_ring_or_competing_proton(ring):
    assert not _outcomes("CBr", ring)


@pytest.mark.parametrize("target", ["Cn1ccccc1=O", "COc1ccccn1"])
def test_stock_only_methylation(target):
    result = octk.plan_retrosynthesis(target, ["CI", _LACTAM], max_steps=1,
                                      stock_only=True, carbon_stock=True, first_match=True,
                                      review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.reaction in transfer._STEPS
    assert "iodide" in step.reaction
    assert step.alternatives == 1 and step.selectivity == "unranked"
    rival = "COc1ccccn1" if target.startswith("Cn") else "Cn1ccccc1=O"
    assert step.other_products == (_group(rival, "I"),)
    assert {ref[1] for ref in step.route_origins.values()} == {"CI", Chem.CanonSmiles(_LACTAM)}
