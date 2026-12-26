"""Phosphorus substitution: stock, alcohol competition and stereochemical scope."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._phosphoramidate457 import _AMINE, _ALCOHOL
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410 import origins

DICHLORIDE = "O=P(Cl)(Cl)Oc1ccccc1"
MIDDLE = "CCNP(=O)(Cl)Oc1ccccc1"


def _plan(target, stock):
    return octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                    strict_stereo=True, max_steps=2, max_nodes=30,
                                    forward_depth=0, show=False)


@pytest.mark.parametrize("face", ["@", "@@"])
@pytest.mark.parametrize("site", ["primary", "secondary"])
def test_both_sites_and_mirrors_replay_without_assigning_phosphorus(face, site):
    diol = f"C[C{face}H](O)CO"
    group = "P(=O)(NCC)Oc1ccccc1"
    targets = dict(primary=f"C[C{face}H](O)CO{group}", secondary=f"C[C{face}H](O{group})CO")
    row = octk.reaction_outcomes(MIDDLE, _ALCOHOL, diol)
    assert set(row["outcomes"]) == {(Chem.CanonSmiles(t), "Cl") for t in targets.values()}
    assert not row["major_outcomes"]
    stock = [diol, "CCN", DICHLORIDE]
    first, last = _plan(targets[site], stock)["steps"].itertuples()
    assert [first.reaction, last.reaction] == [_AMINE, _ALCOHOL]
    assert first.forward_product == MIDDLE and MIDDLE in last.inputs
    assert last.forward_product == Chem.CanonSmiles(targets[site])
    for item in (first, last):
        step = _step(item.inputs, item.reaction, item.forward_product, "provenance")
        assert origins.verify(step, item.inputs, item.forward_product)
    assert {ref[1] for ref in last.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


def test_labelled_chlorides_and_transferred_atoms():
    start = "O=[33P](Cl)([37Cl])Oc1ccccc1"
    out = octk.reaction_outcomes(start, _AMINE, "C[15NH2]")
    middle = "C[15NH][33P](=O)([37Cl])Oc1ccccc1"
    assert set(out["outcomes"]) == {(middle, "Cl"), (middle.replace("[37Cl]", "Cl"), "[37ClH]")}
    out = octk.reaction_outcomes(middle, _ALCOHOL, "CC[18OH]")
    target = Chem.CanonSmiles("C[15NH][33P](=O)([18O]CC)Oc1ccccc1")
    assert out["outcomes"] == [tuple(sorted((target, "[37ClH]")))]


@pytest.mark.parametrize("face", ["@", "@@"])
def test_resolved_phosphorus_not_inferred(face):
    resolved = MIDDLE.replace("P", f"[P{face}]")
    assert not octk.reaction_outcomes(resolved, _ALCOHOL, "CCO")["outcomes"]
    assert not _plan(resolved.replace("(Cl)", "(OCC)"), [DICHLORIDE, "CCN", "CCO"])["found"]


@pytest.mark.parametrize("name,substrate,partner", [
    (_AMINE, DICHLORIDE, "CCO"), (_AMINE, DICHLORIDE, "NCCO"),
    (_AMINE, DICHLORIDE, "CC(N)=O"), (_AMINE, DICHLORIDE, "NCCN"),
    (_AMINE, DICHLORIDE, "CNC"), (_AMINE, DICHLORIDE, "CC[NH3+].[Cl-]"),
    (_AMINE, DICHLORIDE, "NCC(=O)O"), (_AMINE, DICHLORIDE, "CCN.O"),
    (_AMINE, "O=P(Cl)(Cl)OCC", "CCN"), (_AMINE, "O=P(Cl)(Cl)Cl", "CCN"),
    (_AMINE, MIDDLE, "CCN"), (_ALCOHOL, DICHLORIDE, "CCO"),
    (_ALCOHOL, MIDDLE, "NCCO"), (_ALCOHOL, MIDDLE, "OCCS"),
    (_ALCOHOL, MIDDLE, "Oc1ccccc1"), (_ALCOHOL, MIDDLE, "CC(C)(C)O"),
    (_ALCOHOL, MIDDLE, "CC[O-]"), (_ALCOHOL, MIDDLE, "CCO.O"),
    (_ALCOHOL, MIDDLE, "CC(=O)CO"), (_ALCOHOL, MIDDLE, "OCCCl"),
])
def test_wrong_stage_or_competing_partner(name, substrate, partner):
    assert not octk.reaction_outcomes(substrate, name, partner)["outcomes"]


def test_symmetric_diol_and_amide_control():
    assert octk.reaction_outcomes(MIDDLE, _ALCOHOL, "OCCO")["outcomes"] == [
        ("CCNP(=O)(OCCO)Oc1ccccc1", "Cl")]
    product = Chem.CanonSmiles("CC(=O)NCCOP(=O)(NCC)Oc1ccccc1")
    assert octk.reaction_outcomes(MIDDLE, _ALCOHOL, "CC(=O)NCCO")["outcomes"] == [(product, "Cl")]


def test_stock_must_supply_aryl_group_even_when_alcohol_and_amine_are_present():
    target = "CCNP(=O)(OCC)Oc1ccccc1"
    assert not _plan(target, ["CCO", "CCN", "O=P(Cl)(Cl)Oc1ccc(F)cc1"])["found"]
