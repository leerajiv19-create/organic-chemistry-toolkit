"""Check ureide orientation and methyl capture independently of route ranking."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._aminouracil import _CLOSURES, _METHYLATIONS


_RING = "CCn1c(N)cc(=O)[nH]c1=O"
_DONOR = "COS(=O)(=O)OC"
_ACID = "COS(=O)(=O)O"
_PRODUCTS = ("CCn1c(N)cc(=O)n(C)c1=O", "CCn1c(N)cc(=O)nc1OC",
             "CCn1c(N)cc(OC)nc1=O", "CCn1c(NC)cc(=O)[nH]c1=O")


def atoms(*structures):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for s in structures for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def plan(target, stock, **options):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=2, max_nodes=30, first_match=True, stock_only=True,
        carbon_stock=True, strict_stereo=True, review_competition=True, show=False, **options)


@pytest.mark.parametrize("arm,name", tuple(zip(("C", "CC"), _CLOSURES)))
def test_ring_nitrogens_are_not_interchangeable(arm, name):
    urea = "CC[15NH][13C](=[18O])[14NH2]"
    ester = arm + "[17O]C(=[16O])[13CH2]C#[15N]"
    expected = Chem.CanonSmiles("CC[15n]1c([15NH2])[13cH]c(=[16O])[14nH][13c]1=[18O]")
    [group] = octk.reaction_outcomes(urea, name, ester)["outcomes"]
    assert set(group) == {expected, arm + "[17OH]"}
    assert atoms(*group) == atoms(urea, ester)
    assert any(r["forward_reaction"] == name and r["forward_status"] == "exact_match"
               and set(r["precursors"]) == set(map(Chem.CanonSmiles, (urea, arm + "OC(=[16O])[13CH2]C#[15N]")))
               for r in octk.retrosynthesis(expected, return_details=True))
    # N3 substitution would place ethyl between both carbonyls.
    wrong = "CCn1c(=O)cc(N)[nH]c1=O"
    assert not any(r["forward_reaction"] in _CLOSURES
                   for r in octk.retrosynthesis(wrong, return_details=True))


@pytest.mark.parametrize("urea,donor", [
    ("NC(N)=O", "CCOC(=O)CC#N"), ("CNC(=O)NC", "CCOC(=O)CC#N"),
    ("CCNC(=S)N", "CCOC(=O)CC#N"), ("NC(=O)Nc1ccccc1", "CCOC(=O)CC#N"),
    ("NCCNC(N)=O", "CCOC(=O)CC#N"), ("OCCNC(N)=O", "CCOC(=O)CC#N"),
    ("CCNC(N)=O", "COC(=O)CC#N"), ("CCNC(N)=O", "CCOC(=O)C(C)C#N"),
    ("CCNC(N)=O", "CCOC(=O)CCC#N"), ("CCNC(N)=O", "OC(=O)CC#N"),
    ("CCNC(N)=O", "CCOC(=O)CC#N.O"), ("CCNC(N)=O", "CCOC(=O)CC(N)=O"),
])
def test_no_wrong_urea_or_ester_substitution(urea, donor):
    assert not octk.reaction_outcomes(urea, _CLOSURES[1], donor)["outcomes"]


@pytest.mark.parametrize("name,product", tuple(zip(_METHYLATIONS, _PRODUCTS)))
def test_single_transfer_and_three_competing_product_sets(name, product):
    [group] = octk.reaction_outcomes(_RING, name, _DONOR)["outcomes"]
    assert set(group) == {product, _ACID}
    assert atoms(*group) == atoms(_RING, _DONOR)
    route = plan(product, [_RING, _DONOR], forward_depth=0)
    step, = route["steps"].itertuples()
    assert step.reaction == name and step.coproducts == (_ACID,)
    assert step.selectivity == "unranked"
    assert set(step.other_products) == {tuple(sorted((s, _ACID))) for s in _PRODUCTS if s != product}
    review = route["competition"].iloc[0]
    assert review.condition_alternatives == step.other_products
    assert not review.alternative_sets and not review.major_sets


@pytest.mark.parametrize("name,site", tuple(zip(_METHYLATIONS, ("[14n]", "[18O]", "[16O]", "[15NH]"))))
def test_isotopic_donor_arm_and_capture_atom(name, site):
    ring = "CCn1c([15NH2])cc(=[16O])[14nH]c1=[18O]"
    donor = "[13CH3]OS(=O)(=O)OC"
    report = octk.reaction_outcomes(ring, name, donor)
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    for group in report["outcomes"]:
        assert atoms(*group) == atoms(ring, donor)
        product = next(s for s in group if "S" not in s)
        if _ACID in group:
            assert Chem.MolFromSmiles(product).HasSubstructMatch(Chem.MolFromSmarts(site + "-[13CH3]"))
        else:
            assert "[13CH3]" not in product


@pytest.mark.parametrize("donor", ["CI", "CS(C)=O", "CS(=O)(=O)OC", "CCOS(=O)(=O)OC",
                                   _ACID, "COS(=O)(=O)[O-]", _DONOR + ".O"])
def test_no_other_methyl_source_is_dimethyl_sulfate(donor):
    assert all(not octk.reaction_outcomes(_RING, name, donor)["outcomes"] for name in _METHYLATIONS)


@pytest.mark.parametrize("feed", [
    "CCn1c(=O)cc(N)[nH]c1=O", "NCCn1c(N)cc(=O)[nH]c1=O",
    "CCn1c(N)c(C)c(=O)[nH]c1=O", *_PRODUCTS,
])
def test_methylation_requires_the_original_n1_alkyl_ring(feed):
    assert all(not octk.reaction_outcomes(feed, name, _DONOR)["outcomes"] for name in _METHYLATIONS)


@pytest.mark.parametrize("tag", ["@", "@@"])
@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("arm,name", tuple(zip(("C", "CC"), _CLOSURES)))
def test_exact_stock_and_remote_configuration_through_both_operations(tag, mode, arm, name):
    side = f"C[C{tag}H](F)C"
    urea = Chem.CanonSmiles(side + "NC(N)=O")
    ester = Chem.CanonSmiles(arm + "OC(=O)CC#N")
    target = side + "n1c(N)cc(=O)n(C)c1=O"
    route = plan(target, [urea, ester, _DONOR], search=mode)
    first, last = route["steps"].itertuples()
    assert first.reaction == name and first.coproducts == (arm + "O",)
    assert last.reaction == _METHYLATIONS[0] and last.product == Chem.CanonSmiles(target)
    assert Counter(x[1] for x in last.route_origins.values()) == {urea: 4, ester: 3, _DONOR: 1}
    assert len(last.other_products) == 3


def test_no_implicit_sulfate_or_excluded_closure():
    feeds = ["CCNC(N)=O", "CCOC(=O)CC#N"]
    assert not plan(_PRODUCTS[0], feeds)["found"]
    assert not plan(_PRODUCTS[0], feeds + [_DONOR], exclude=[_CLOSURES[1]])["found"]
    assert not plan(_PRODUCTS[0], feeds + [_DONOR], exclude=[_METHYLATIONS[0]])["found"]
