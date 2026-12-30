import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._explicit_transfers import _BOC_TRANSFER


@pytest.mark.parametrize("acid,arm", [("CC[13C](=O)O", "CC[13CH2]"),
                                      ("O=[13C](O)c1ccc(F)cc1", "Fc1ccc(cc1)[13CH2]")])
def test_amide_carbon_becomes_methylene_before_masking(acid, arm):
    stock = [acid, "N[C@H](C)CC", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"]
    goal = arm + "N([C@H](C)CC)C(=O)OC(C)(C)C"

    def plan(limit, **extra):
        return octk.plan_retrosynthesis(goal, stock, max_steps=limit, max_nodes=30,
            forward_depth=1, stock_only=True, strict_stereo=True, carbon_stock=True,
            first_match=True, review_competition=True, final_reaction=_BOC_TRANSFER,
            show=False, **extra)

    first, second, final = plan(3)["steps"].itertuples()
    assert first.reaction == "amide formation" and second.reaction == "LiAlH4 amide reduction"
    assert first.product in second.inputs and second.product in final.inputs
    assert final.product == Chem.CanonSmiles(goal)
    carbons = sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(acid).GetAtoms())
    assert sum(v[1] == Chem.CanonSmiles(acid) for v in final.route_origins.values()) == carbons
    assert not plan(2)["found"]
    assert not plan(3, exclude=["LiAlH4 amide reduction"])["found"]
