"""Exact activated-azine displacement and competing cyclic urea capture."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _urea_arylation as transfer


_UREA = "Cn1c(=O)[nH]c2ccccc21"


def _group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def _outcomes(partner, urea=_UREA):
    groups = set()
    for name in transfer._STEPS:
        result = octk.reaction_outcomes(partner, name, urea, explain=True)
        assert not result["major_outcomes"]
        groups.update(result["outcomes"])
    return groups


@pytest.mark.parametrize("halogen", ["Cl", "F"])
@pytest.mark.parametrize("ring", ["c2ncccn2", "c2ccncc2", "c2cnccc2C#N"])
def test_unranked_capture_at_activated_ipso_only(halogen, ring):
    assert _outcomes(halogen + ring) == {
        _group(f"Cn1c(=O)n(-{ring})c2ccccc21", halogen),
        _group(f"Cn1c(O{ring})nc2ccccc21", halogen),
    }


def test_exact_cuts_keep_oxygen_nitrogen_ipso_and_remote_configuration():
    chain = "C[C@H](F)C"
    urea = chain + "n1c(=[18O])[15nH]c2cc(Cl)ccc21"
    ring = "[13c]2ncc(Cl)cc2"
    for name, forward, reverse, _, _, example in transfer._families():
        halogen = example[1]
        inputs = (halogen + ring, urea)
        center = (f"c(=[18O])[15n](-{ring})" if "N-arylation" in name
                  else f"c([18O]{ring})[15n]")
        target = chain + "n1" + center + "c2cc(Cl)ccc21"
        assert ReactionFromSmarts(forward).Validate() == (0, 0)
        assert octk.reaction_outcomes(inputs[0], name, urea, explain=True)["outcomes"] == [
            _group(target, halogen)]
        rxn = ReactionFromSmarts(reverse)
        assert rxn.Validate() == (0, 0)
        cuts, = rxn.RunReactants((Chem.MolFromSmiles(target),))
        for mol in cuts:
            Chem.SanitizeMol(mol)
        assert tuple(map(Chem.MolToSmiles, cuts)) == tuple(map(Chem.CanonSmiles, inputs))


@pytest.mark.parametrize("partner", ["Clc1ccccc1", "Fc1cccnc1", "Brc1ncccc1",
                                     "Clc1ncccc1CO", "Fc1ncccc1CCl", "Fc1nccc(Cl)n1"])
def test_wrong_activation_leaving_group_or_competing_handles(partner):
    assert not _outcomes(partner)


@pytest.mark.parametrize("urea", ["O=c1[nH]c2ccccc2[nH]1", "Cn1c(=O)n(C)c2ccccc21",
                                  "CN1C(=O)NCC1", "Cn1c(=O)[nH]c2ccncc21",
                                  "Cn1c(O)nc2ccccc21", "NCn1c(=O)[nH]c2ccccc21"])
def test_require_monocapped_benzimidazolinone_as_drawn(urea):
    assert not _outcomes("Clc1ccncc1", urea)


@pytest.mark.parametrize("name,feeds,example", [(row[0], *row[-2:]) for row in transfer._families()])
def test_stock_only_examples_replay_both_sites(name, feeds, example):
    result = octk.plan_retrosynthesis(example[0], list(feeds), max_steps=1, stock_only=True,
                                      carbon_stock=True, first_match=True,
                                      review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.reaction == name
    assert step.selectivity == "unranked" and step.alternatives == 1
    rival = next(row[-1] for row in transfer._families() if row[0] == transfer._OTHER_SITE[name])
    assert step.other_products == (_group(*rival),)
    assert {ref[1] for ref in step.route_origins.values()} == set(_group(*feeds))
