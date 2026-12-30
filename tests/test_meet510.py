"""Keep each feed and operation explicit through protection and coupling."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aromatic469 as a
from organic_chemistry_toolkit._explicit_transfers import _BOC_TRANSFER


@pytest.mark.parametrize("ring", ["[15nH]1ccc2ncncc12", "[15nH]1ccc2nnccc12",
                                  "[15nH]1ccc2nccnc12"])
def test_fused_diazine_sulfonylation(ring):
    partner = "C[34S](=O)(=O)Cl"
    goal = Chem.CanonSmiles("C[34S](=O)(=O)" + ring.replace("nH", "n"))
    out = octk.reaction_outcomes(partner, a._SULFONYL[0], ring)
    assert out["outcomes"] == [tuple(sorted((goal, "Cl")))]
    assert not out["major_outcomes"]
    assert any(c["forward_reaction"] == a._SULFONYL[0] and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (partner, ring)))
               for c in octk.retrosynthesis(goal, return_details=True))


def test_amine_alkylation_before_boc_requires_actual_bromine_and_boc():
    stock = ["[13CH3]c1ccc(F)cc1", "O=C1CCC(=O)N1Br", "CC[15NH2]", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"]
    goal = "CC[15N]([13CH2]c1ccc(F)cc1)C(=O)OC(C)(C)C"

    def plan(feeds, steps=3, **extra):
        return octk.plan_retrosynthesis(goal, feeds, max_steps=steps, max_nodes=30, forward_depth=1,
            stock_only=True, carbon_stock=True, strict_stereo=True, first_match=True, show=False,
            review_competition=True, final_reaction=_BOC_TRANSFER, **extra)

    first, second, last = plan(stock)["steps"].itertuples()
    assert first.reaction == "benzylic methyl bromination with NBS"
    assert second.reaction == "amine alkylation" and first.product in second.inputs
    assert last.reaction == _BOC_TRANSFER and second.product in last.inputs
    assert last.forward_product == Chem.CanonSmiles(goal)
    assert not plan(stock, 2)["found"]
    assert not plan(stock[:-1])["found"]
    assert not plan(stock, exclude=["amine alkylation"])["found"]
