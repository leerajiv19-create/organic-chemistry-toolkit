import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._route_view import _details
from organic_chemistry_toolkit._transformations import _extract


def plan(target, stock, **options):
    defaults = dict(search="bidirectional", max_steps=1, carbon_stock=True, first_match=True,
                    review_competition=True, show=False)
    return octk.plan_retrosynthesis(target, stock, **{**defaults, **options})


def test_edit_extraction_ignores_omitted_internal_bonds_and_map_order():
    left = Chem.MolFromSmiles("[CH3:7][O:2][CH3:4].[NH2:3][CH3:5]")
    right = Chem.MolFromSmiles("[CH3:5][NH:3][CH3:7]")
    edit = _extract(left, right)
    assert edit["bonds"] == ((2, 7, 1, 0), (3, 7, 0, 1))
    assert edit["centers"] == (2, 3, 7) and edit["omitted"] == (2, 4)
    assert edit["charge_h"] == ((3, 0, -1),)
    assert _extract(Chem.RenumberAtoms(left, [4, 3, 2, 1, 0]), right) == edit


@pytest.mark.parametrize("wrong", ["[CH3:1][CH3:1]", "[CH3:1][CH3:3]", "[CH3:1][13CH3:2]", "CC"])
def test_incomplete_or_corrupt_maps_abstain(wrong):
    with pytest.raises(ValueError):
        _extract(Chem.MolFromSmiles("[CH3:1][CH3:2]"), Chem.MolFromSmiles(wrong))


def test_forward_only_rule_can_meet_a_target_cut():
    target = "CCNC(C)=CC(C)=O"
    inputs = ["CC(=O)CC(C)=O", "CCN"]
    report = plan(target, inputs)
    step, = report["steps"].to_dict("records")
    assert step["reaction"] == "beta-diketone enamine formation"
    assert step["forward_product"] == Chem.CanonSmiles(target)
    assert {slot for slot, index in step["traced_portions"].values()} == {0, 1}
    assert len(step["traced_portions"]) == 7 and len(step["mapped_edits"]["bonds"]) == 3
    assert "Changed product atoms" in _details(step)
    assert report["competition"].exact_match.all()
    assert not plan(target, inputs, exclude=step["reaction"])["found"]
    assert not plan(target, inputs, reagents=["PCC"])["found"]
    assert not plan(target, inputs, final_reaction="imine formation")["found"]


def test_no_credit_for_transient_ketone_or_wrong_label():
    assert not plan("CCC(=O)C", ["CCC(=O)Cl", "C[Mg]Br"])["found"]
    assert not plan("C=CC(=[18O])CC", ["C=C[Sn](C)(C)C", "CCC(=O)Cl"])["found"]
    step, = plan("C=CC(=O)CC", ["C=C[Sn](C)(C)C", "CCC(=O)Cl"])["steps"].itertuples()
    assert step.reaction == "acyl Stille coupling" and len(step.traced_portions) == 5


def test_explicit_repeated_acid_and_order_independent_stock():
    target, stock = "CC(=O)OC(C)=O", ["CC(=O)O"]
    assert not plan(target, stock)["found"]
    step, = plan(target, [*stock, "OC(C)=O"])["steps"].itertuples()
    assert step.input_portions == (0, 1)
    assert len(set(step.traced_portions.values())) == 4


def test_prepared_meeting_is_not_purchased_stock():
    r = plan("CCOC(C)=O", ["CCBr", "CC#N"], max_steps=3, via="CC(=O)O")
    assert r["found"] and not r["limited"]
    last = r["steps"].iloc[-1]
    assert last.depends_on and None in last.input_portions
    assert {s for s, _ in last.traced_portions.values()} == {0, 1}
    assert not plan("CCOC(C)=O", ["CCBr", "CC#N"], max_steps=1)["found"]
