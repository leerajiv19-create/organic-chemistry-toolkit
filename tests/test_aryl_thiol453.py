"""Net aryl sulfide formation, competing sites and exact-stock disconnections."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aryl_thiol453 as routes


def _group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def _products(aryl, donor):
    groups = set()
    for name in routes._STEPS:
        result = octk.reaction_outcomes(aryl, name, donor, explain=True)
        assert not result["major_outcomes"]
        groups.update(result["outcomes"])
    return groups


def _cuts(target):
    proposals = set()
    for _, _, reverse, *_ in routes._families():
        rule = ReactionFromSmarts(reverse)
        assert rule.Validate() == (0, 0)
        for pair in rule.RunReactants((Chem.MolFromSmiles(target),)):
            for mol in pair:
                Chem.SanitizeMol(mol)
            proposals.add(tuple(map(Chem.MolToSmiles, pair)))
    return proposals


def _plan(target, *stock):
    return octk.plan_retrosynthesis(target, list(stock), max_steps=1, stock_only=True,
                                     carbon_stock=True, review_competition=True,
                                     first_match=True, show=False)


@pytest.mark.parametrize("name,feeds,example", [(r[0], *r[-2:]) for r in routes._families()])
def test_exact_halide_stock(name, feeds, example):
    assert _products(*feeds) == {_group(*example)}
    step, = _plan(example[0], *feeds)["steps"].itertuples()
    assert step.reaction == name
    assert {ref[1] for ref in step.route_origins.values()} == set(_group(*feeds))


@pytest.mark.parametrize("ring", ["c1ccccc1C#N", "c1ccc(C#N)cc1",
                                  "c1ccccc1[N+](=O)[O-]", "c1ccc([N+](=O)[O-])cc1"])
def test_both_activators_and_positions_with_thiophenol(ring):
    target = "Cc2ccc(S" + ring + ")cc2"
    donor = "Cc1ccc(S)cc1"
    assert _cuts(target) == {(Chem.CanonSmiles(x + ring), Chem.CanonSmiles(donor))
                             for x in ("F", "Cl", "Br")}
    for x in ("F", "Cl", "Br"):
        assert _products(x + ring, donor) == {_group(target, x)}


def test_isotopes_and_configuration():
    ring = "[13c]1ccc(C#N)cc1"
    donor = "C[C@@H](F)[34SH]"
    target = "C[C@@H](F)[34S]" + ring
    assert _products("[81Br]" + ring, donor) == {_group(target, "[81BrH]")}
    assert _cuts(target) == {(Chem.CanonSmiles(x + ring), Chem.CanonSmiles(donor))
                             for x in ("F", "Cl", "Br")}
    assert _plan(target, "Cl" + ring, donor)["found"]
    for wrong in ("C[C@@H](F)S", "C[C@H](F)[34SH]", "CC(F)[34SH]"):
        assert not _plan(target, "Cl" + ring, wrong)["found"]


def test_alternative_sites_and_spectator_meta_halogen():
    feeds = ("N#Cc1c(F)c(Br)c(F)cc1", "CS")
    ortho = "N#Cc1c(SC)c(Br)c(F)cc1"
    para = "N#Cc1c(F)c(Br)c(SC)cc1"
    assert _products(*feeds) == {_group(ortho, "F"), _group(para, "F")}
    step, = _plan(para, *feeds)["steps"].itertuples()
    assert step.selectivity == "unranked" and step.alternatives == 1
    assert step.other_products == (_group(ortho, "F"),)


@pytest.mark.parametrize("ring", ["c1ccccc1", "c1cc(C#N)ccc1", "c1cc([N+](=O)[O-])ccc1",
                                  "c1ccc(CC#N)cc1", "c1ccc(C=O)cc1", "c1nccc(C#N)c1"])
def test_excluded_sites_in_both_directions(ring):
    assert not _products("Cl" + ring, "CCS")
    assert not _cuts("CCS" + ring)


@pytest.mark.parametrize("donor", ["NCCS", "SCCS", "CSSC", "CC(=O)S", "C[S-]", "BrCCS",
                                   "Sc1ccc(O)cc1", "SCC1CO1", "SCCOC(=O)C=C",
                                   "Sc1cc(F)ccc1C#N"])
def test_incompatible_donor(donor):
    assert not _products("Fc1ccc(C#N)cc1", donor)


@pytest.mark.parametrize("aryl", ["Ic1ccc(C#N)cc1", "N#Cc1c(Br)cc(F)cc1",
                                  "N#Cc1cc(S)c(F)cc1", "N#Cc1cc(C(=O)Cl)c(F)cc1",
                                  "N#Cc1cc(-c2cnc(Cl)cc2)c(F)cc1"])
def test_excluded_or_competing_electrophile(aryl):
    assert not _products(aryl, "CS")
