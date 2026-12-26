"""Exact feed, coproduct, isotope and forward replay checks for net substitutions."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _donor_roles461 as roles
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410.origins import verify


def check(rule, left, right, target, byproduct, reverse=True):
    pair = left, right
    product = Chem.CanonSmiles(target)
    result = octk.reaction_outcomes(left, rule, right, explain=True)
    assert result["outcomes"] == [tuple(sorted((product, Chem.CanonSmiles(byproduct))))]
    assert not result["major_outcomes"] and not result["hit_match_cap"]
    assert verify(_step(pair, rule, product, "test"), pair, product)
    if reverse:
        assert any(row["forward_reaction"] == rule and row["forward_status"] == "exact_match"
                   and row["precursors"] == tuple(sorted(map(Chem.CanonSmiles, pair)))
                   for row in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("i,halide", list(enumerate(("Br", "I", "Cl"))))
@pytest.mark.parametrize("face", ["@", "@@"])
def test_thioacetate_identity(i, halide, face):
    chain = f"C[C{face}H](F)CC"
    product = chain + "[34S]C(C)=O"
    check(roles._S_ALKYL[2*i], chain + halide, "CC(=O)[34S-]", product, f"[{halide}-]")
    check(roles._S_ALKYL[2*i+1], chain + halide, "CC(=O)[34SH]", product, halide)


@pytest.mark.parametrize("amine,product", [
    ("CCN", "CCN[13CH]=[18O]"), ("N1CCCCC1", "[18O]=[13CH]N1CCCCC1"),
    ("Nc1ccccc1", "[18O]=[13CH]Nc1ccccc1"), ("CNCC", "CN(CC)[13CH]=[18O]"),
])
@pytest.mark.parametrize("rule,alkyl", list(zip(roles._FORMYL, ("C", "CC"))))
def test_formate_oxygen_partition(rule, alkyl, amine, product):
    check(rule, amine, alkyl + "[17O][13CH]=[18O]", product, alkyl + "[17OH]", reverse=False)
    check(rule, amine, alkyl + "O[13CH]=[18O]", product, alkyl + "O")


@pytest.mark.parametrize("amine,product", [
    ("C[C@@H](N)CC", "C[C@@H](NS(=O)(=O)[15NH2])CC"),
    ("N1CCCC1", "[15NH2]S(=O)(=O)N1CCCC1"),
])
def test_sulfamide_nitrogens(amine, product):
    check(roles._SULFAMIDE, amine, "[15NH2]S(=O)(=O)Cl", product, "Cl")


@pytest.mark.parametrize("amine", ["CC(=O)N", "CS(=O)(=O)N", "NCCO", "CN(C)C", "NN",
                                   "NCCN", "NCCBr", "CC[NH3+]", "NCCS", "NC1CO1"])
def test_competition_and_nonamines(amine):
    for rule, donor in [(roles._SULFAMIDE, "NS(=O)(=O)Cl"), (roles._FORMYL[0], "COC=O")]:
        assert not octk.reaction_outcomes(amine, rule, donor)["outcomes"]


@pytest.mark.parametrize("substrate", ["C=CCBr", "CC(Br)C", "CC(C)(C)CBr", "CCCl", "BrCCBr",
                                        "OCBr", "NCCBr", "COCBr", "BrCC1CO1", "Brc1ccccc1"])
def test_not_simple_primary(substrate):
    assert not octk.reaction_outcomes(substrate, roles._S_ALKYL[0], "CC(=O)[S-]")["outcomes"]


@pytest.mark.parametrize("donor", ["CC(=O)S", "[K+].CC(=O)[S-]", "CC(=O)[O-]", "CS", "C[S-]"])
def test_no_substituting_donor(donor):
    assert not octk.reaction_outcomes("CCCBr", roles._S_ALKYL[0], donor)["outcomes"]


@pytest.mark.parametrize("stock,target,last", [
    (["CCBr", "CCOC=O"], "CCNC=O", roles._FORMYL[1]),
    (["CCBr", "NS(=O)(=O)Cl"], "CCNS(N)(=O)=O", roles._SULFAMIDE),
    (["CCCO", "CC(=O)[S-]"], "CCCSC(C)=O", roles._S_ALKYL[0]),
    (["C[C@H](F)CCBr", "CC(=O)[S-]"], "C[C@H](F)CCS", "thioester hydrolysis to thiol"),
])
def test_verified_two_step_stock(stock, target, last):
    plan = octk.plan_retrosynthesis(
        target, stock, max_steps=2, max_nodes=30, forward_depth=1, stock_only=True,
        carbon_stock=True, strict_stereo=True, review_competition=True, first_match=True,
        exclude=["halide to thiol"], show=False)
    first, final = plan["steps"].itertuples()
    assert first.forward_product in final.inputs and final.reaction == last
    assert final.forward_product == Chem.CanonSmiles(target)
    assert all(ref and ref[1] in set(map(Chem.CanonSmiles, stock)) for ref in final.route_origins.values())
    assert all(step.check == "exact_match" for step in (first, final))
