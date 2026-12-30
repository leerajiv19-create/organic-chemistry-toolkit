import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk


def plan(target, stock, **options):
    return octk.plan_retrosynthesis(target, stock, max_steps=3, max_nodes=30,
        stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        first_match=True, forward_depth=1, show=False, **options)


@pytest.mark.parametrize("partner", ["CCN", "[13CH3]N"])
def test_reductive_amination_before_boc(partner):
    donor = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
    stock = ["O=Cc1ccc(F)cc1", "Oc1ccc(Cl)cc1", partner, donor]
    target = partner + "(Cc1ccc(Oc2ccc(Cl)cc2)cc1)C(=O)OC(C)(C)C"
    result = plan(target, stock)
    assert result["found"]
    make, join, cap = result["steps"].itertuples()
    assert make.product in join.inputs and join.reaction == "reductive amination"
    assert cap.reaction == "explicit Boc2O amine protection"
    assert set(cap.inputs) == {join.product, Chem.CanonSmiles(donor)}
    assert {v[1] for v in cap.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("bond", ["/", "\\"])
def test_oxime_geometry_after_thiazole_assembly(bond):
    stock = [f"COC(=O)/C(=N{bond}OCC)C(C)=O", "O=S(=O)(Cl)Cl", "N[13C](N)=S"]
    target = f"O=C(O)/C(=N{bond}OCC)c1cs[13c](N)n1"
    result = plan(target, stock)
    assert result["found"]
    prepare, close, release = result["steps"].itertuples()
    assert Chem.CanonSmiles(stock[1]) in prepare.inputs
    assert prepare.product in close.inputs and "Hantzsch" in close.reaction
    assert release.inputs == (close.product,) and release.reaction == "ester hydrolysis"
    assert release.forward_product == Chem.CanonSmiles(target)
    assert sum(v[1] == Chem.CanonSmiles(stock[-1]) for v in release.route_origins.values()) == 1
