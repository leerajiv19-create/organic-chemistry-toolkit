import pytest

from organic_chemistry_toolkit import plan_retrosynthesis


def _plan(alcohol, target, **options):
    return plan_retrosynthesis(target, [alcohol, "CC(=O)Cl"], show=False, max_steps=3,
                               carbon_stock=True, review_competition=True,
                               exclude=["esterification"], **options)


@pytest.mark.parametrize("depth", [0, 1])
def test_amino_alcohol_needs_protection_with_acid_chloride(depth):
    result = _plan("NCC[C@H](O)C", "NCC[C@H](OC(C)=O)C", forward_depth=depth)
    assert result["status"] == "stock matched"
    first = result["steps"].query("route == 1")
    assert first.reaction.tolist() == ["Boc amine protection", "alcohol acylation with acid chloride",
                                       "Boc deprotection"]
    assert "CC(=O)Cl" in first.iloc[1].inputs
    assert result["competition"].exact_match.all()
    assert "migration" in first.iloc[-1].rationale
    assert not _plan("NCC[C@H](O)C", "NCC[C@H](OC(C)=O)C", forward_depth=depth, protection=False)["found"]


def test_no_unverified_masks_or_stereo_changes():
    assert not _plan("NCC[C@H](O)C", "NCC[C@@H](OC(C)=O)C", forward_depth=0)["found"]
    assert not _plan("NC(CN)CCO", "NC(CN)CCOC(C)=O", forward_depth=0)["found"]
    result = _plan("CCO", "CCOC(C)=O", protection=False, forward_depth=0)
    assert result["steps"].iloc[0].reaction == "alcohol acylation with acid chloride"


def test_protected_ester_requires_both_additions_and_exact_inventory():
    stock = ["CCOC(=O)CCO", "CC[Mg]Cl"]
    target = "CCC(O)(CC)CCO"
    options = dict(carbon_stock=True, show=False, max_steps=4, max_nodes=50)
    result = plan_retrosynthesis(target, stock, **options)
    first = result["steps"].query("route == 1")
    assert first.reaction.tolist() == ["TBS alcohol protection", "ester Grignard acyl substitution",
                                       "Grignard addition", "TBS deprotection"]
    assert first.inputs.iloc[1][1] == first.inputs.iloc[2][1]
    assert first.check.eq("exact_match").all()
    assert not plan_retrosynthesis(target, stock, protection=False, **options)["found"]


def test_terminal_alkyne_cut_preserves_the_remote_site():
    options = dict(max_steps=2, max_nodes=40, forward_depth=0, carbon_stock=True, show=False)
    stock = ["C#C", "C[C@H](F)CCBr"]
    result = plan_retrosynthesis("C[C@H](F)CCC=C", stock, **options)
    assert result["steps"].reaction.tolist() == ["acetylide alkylation", "alkyne partial hydrogenation"]
    assert not plan_retrosynthesis("C[C@@H](F)CCC=C", stock, **options)["found"]
