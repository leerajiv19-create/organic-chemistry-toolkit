"""Explicit partners, retained labels and competing sites."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners511 as p


def check(name, first, second, product, acid):
    goal = Chem.CanonSmiles(product)
    result = octk.reaction_outcomes(first, name, second)
    assert result["outcomes"] == [tuple(sorted((goal, acid)))]
    assert not result["major_outcomes"]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (first, second)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("amine", ["CN(C)", "CCN(C)", "C1CCN1"])
def test_carbonyl_and_phenol_oxygens(amine):
    check(p._CARB, "[18OH]c1ccc(F)cc1", amine + "[13C](=[17O])Cl",
          amine + "[13C](=[17O])[18O]c1ccc(F)cc1", "Cl")


@pytest.mark.parametrize("tag", ["@", "@@"])
@pytest.mark.parametrize("arm", ["C", "C(C)(C)"])
def test_aminothiol_retains_remote_center(tag, arm):
    start = f"N[C{tag}H](C(=O)O){arm}[34SH]"
    check(p._BENZYL, start, "Br[13CH2]c1ccc(F)cc1",
          start.replace("[34SH]", "[34S][13CH2]c1ccc(F)cc1"), "Br")


@pytest.mark.parametrize("name,first,second", [
    (p._CARB, "Nc1ccc(O)cc1", "CN(C)C(=O)Cl"),
    (p._CARB, "Oc1ccc(O)cc1", "CN(C)C(=O)Cl"),
    (p._CARB, "Oc1ccccc1", "CNC(=O)Cl"),
    (p._CARB, "Oc1ccccc1", "COC(=O)Cl"),
    (p._CARB, "Oc1ccccc1", "OCCN(C)C(=O)Cl"),
    (p._BENZYL, "NC(CS)C(=O)O", "BrCCc1ccccc1"),
    (p._BENZYL, "NC(CS)C(=O)O", "BrCc1ccc(CBr)cc1"),
    (p._BENZYL, "NC(CS)C(=O)OC", "BrCc1ccccc1"),
    (p._BENZYL, "NC(CS)C(=O)O", "BrCc1ccc(N)cc1"),
])
def test_competing_or_incorrect_partner(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]


def test_explicit_carbamoyl_source():
    goal = "CCN(C)[13C](=O)Oc1ccccc1"

    def plan(partner):
        return octk.plan_retrosynthesis(goal, ["Oc1ccccc1", partner], max_steps=1,
            forward_depth=0, stock_only=True, strict_stereo=True, carbon_stock=True,
            final_reaction=p._CARB, first_match=True, review_competition=True, show=False)

    partner = "CCN(C)[13C](=O)Cl"
    row, = plan(partner)["steps"].itertuples()
    assert sum(ref[1] == Chem.CanonSmiles(partner) for ref in row.route_origins.values()) == 4
    assert not plan("CCN(C)C(=O)Cl")["found"]
    assert not plan("CN(C)[13C](=O)Cl")["found"]
