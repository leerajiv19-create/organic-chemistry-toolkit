"""Prefer specific formate transfers only after filtering and exact replay."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _donor_roles461 as roles


@pytest.mark.parametrize("arm,rule", tuple(zip(("C", "CC"), roles._FORMYL, strict=True)))
@pytest.mark.parametrize("constraint", ["default", "exclude", "requested"])
def test_formate_choice_preserves_carbon(arm, rule, constraint):
    donor = Chem.CanonSmiles(arm + "O[13CH]=O")
    goal = "CCCN[13CH]=O"
    generic = "ester aminolysis"
    options = {"default": {}, "exclude": {"exclude": [rule]},
               "requested": {"final_reaction": generic}}[constraint]
    result = octk.plan_retrosynthesis(
        goal, ["CCCN", donor], stock_only=True, carbon_stock=True, forward_depth=0,
        max_steps=1, first_match=True, review_competition=True, show=False, **options)
    step, = result["steps"].itertuples()
    assert step.reaction == (rule if constraint == "default" else generic)
    if constraint == "default":
        assert step.coproducts == (arm + "O",)
    index, = [a.GetIdx() for a in Chem.MolFromSmiles(step.product).GetAtoms() if a.GetIsotope() == 13]
    kind, source, atom = step.route_origins[index]
    assert (kind, source) == ("starting material", donor)
    assert Chem.MolFromSmiles(source).GetAtomWithIdx(atom).GetIsotope() == 13


def test_prepared_amine_and_exact_formate_in_installed_package():
    result = octk.plan_retrosynthesis(
        "CCCNC=O", ["CCCBr", "CCOC=O"], max_steps=2, max_nodes=30,
        forward_depth=1, stock_only=True, carbon_stock=True, strict_stereo=True,
        review_competition=True, first_match=True, show=False)
    first, final = result["steps"].itertuples()
    assert final.inputs == (first.forward_product, "CCOC=O")
    assert final.reaction == roles._FORMYL[1] and final.coproducts == ("CCO",)
