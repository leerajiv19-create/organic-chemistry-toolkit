"""Competition must follow the same stock, including alternate ring nitrogens."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _primary_transfer as primary
from organic_chemistry_toolkit import _dichloride_annulation as annulation
from organic_chemistry_toolkit.route_planner import _step


def plan(target, stock, **options):
    return octk.plan_retrosynthesis(target, stock, max_nodes=30, stock_only=True,
                                    carbon_stock=True, first_match=True, show=False,
                                    review_competition=True, **options)


@pytest.mark.parametrize("halogen", ["Cl", "Br", "I"])
@pytest.mark.parametrize("feed,products", [
    ("Nc1c(C#N)c[nH]n1", ("CCNc1c(C#N)c[nH]n1", "CCn1cc(C#N)c(N)n1", "CCn1ncc(C#N)c1N")),
    ("Nc1nc[nH]c1C#N", ("CCNc1nc[nH]c1C#N", "CCn1cnc(N)c1C#N", "CCn1cnc(C#N)c1N")),
    ("Oc1ccc(-c2cc[nH]n2)cc1", ("CCOc1ccc(-c2cc[nH]n2)cc1",
                                 "CCn1ccc(-c2ccc(O)cc2)n1", "CCn1nccc1-c1ccc(O)cc1")),
])
def test_cross_site_comparison_for_each_requested_product(feed, products, halogen):
    stock = [feed, "CC" + halogen]
    expected = set(map(Chem.CanonSmiles, products))
    for target in expected:
        step, = plan(target, stock, max_steps=1)["steps"].itertuples()
        assert step.selectivity == "unranked" and step.alternatives == 2
        assert {s for group in step.other_products for s in group if s != halogen} == expected - {target}
        assert {v[1] for v in step.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("feed,expected", [("c1cn[nH]c1", 0), ("Cc1cc[nH]n1", 1)])
def test_equivalent_ring_orientations_count_once(feed, expected):
    product = "CCn1ccc(C)n1" if expected else "CCn1cccn1"
    step, = plan(product, [feed, "CCBr"], max_steps=1)["steps"].itertuples()
    assert step.alternatives == expected


@pytest.mark.parametrize("sub,eligible", [
    ("C", False), ("CC#N", False), ("c2ccc(C#N)cc2", False),
    ("C#N", True), ("[N+](=O)[O-]", True), ("C(=O)OCC", True),
])
def test_unmasked_aminoazole_requires_conjugated_acceptor_for_planning(sub, eligible):
    feed = f"Nc1c(-{sub})c[nH]n1"
    target = Chem.CanonSmiles(f"CCn1cc(-{sub})c(N)n1")
    # A single reaction is a candidate even where the planner requires protection.
    assert (("Br", target) in octk.reaction_outcomes("CCBr", primary._N[0], feed)["outcomes"])
    assert bool(plan(target, [feed, "CCBr"], max_steps=1)["found"]) == eligible


@pytest.mark.parametrize("feed", [
    "NCc1cc[nH]n1", "OCc1cc[nH]n1", "Nc1ccc(-c2cc[nH]n2)cc1",
    "Oc1ccc(-c2cc(N)[nH]n2)cc1", "Oc1ccc(-c2cc[nH]n2)c(O)c1",
    "CSc1c(N)c[nH]n1", "O=C(O)c1cc[nH]n1",
])
def test_no_general_free_nucleophile_exception(feed):
    assert not octk.reaction_outcomes("CCBr", primary._N[0], feed)["outcomes"]


def test_sulfide_alone_keeps_candidate_with_sulfonium_warning():
    # A thioether has no acidic proton. It can still attack the halide,
    # but the possible side reaction does not rule out ring substitution.
    feed = "CSc1cc[nH]n1"
    target = "CCn1ccc(SC)n1"
    assert ("Br", target) in octk.reaction_outcomes("CCBr", primary._N[0], feed)["outcomes"]
    step, = plan(target, [feed, "CCBr"], max_steps=1)["steps"].itertuples()
    assert "sulfonium" in str(step.cautions)
    assert step.selectivity == "unranked"


@pytest.mark.parametrize("halide", ["Oc1ccc(CBr)cc1", "Nc1cc(CBr)[nH]n1", "BrCCO", "BrCCN"])
def test_phenol_or_amine_on_electrophile_is_not_an_allowed_site(halide):
    assert not octk.reaction_outcomes(halide, primary._N[0], "Cc1cc[nH]n1")["outcomes"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("arm", ["C", "CC", "CCC"])
def test_preserve_real_ester_until_after_alkylation(mode, arm):
    stock = ["Oc1ccc(OCC(=O)O" + arm + ")cc1", "CI"]
    result = plan("COc1ccc(OCC(=O)O)cc1", stock, max_steps=2, search=mode)
    ether, release = result["steps"].itertuples()
    assert ether.reaction == primary._PHENOL
    assert ether.product == Chem.CanonSmiles("COc1ccc(OCC(=O)O" + arm + ")cc1")
    assert release.reaction == "ester hydrolysis" and release.inputs == (ether.product,)
    assert not plan("COc1ccc(OCC(=O)O)cc1", stock, max_steps=1, search=mode)["found"]


@pytest.mark.parametrize("feed,product", [
    ("Clc1ccc(Cl)cc1", "Clc1ccccc1"),
    ("Brc1ccc(OCc2ccccc2)cc1", "c1ccc(OCc2ccccc2)cc1"),
    ("Ic1ccc(C=C)cc1", "C=Cc1ccccc1"),
    ("Clc1ccc([N+](=O)[O-])cc1", "O=[N+]([O-])c1ccccc1"),
])
def test_single_event_does_not_establish_selective_hydrogenolysis(feed, product):
    name = "aromatic dehalogenation"
    assert (Chem.CanonSmiles(product),) in octk.reaction_outcomes(feed, name)["outcomes"]
    assert not _step((feed,), name, Chem.CanonSmiles(product), "test")


def test_substitution_before_hydrogenolysis():
    stock = ["CCn1c(=O)[nH]c2ccccc21", "Clc1cc(Cl)ncn1"]
    target = "CCn1c(=O)n(-c2ccncn2)c2ccccc21"
    first, last = plan(target, stock, max_steps=2)["steps"].itertuples()
    assert "N-arylation" in first.reaction and first.alternatives == 1
    assert last.reaction == "aromatic dehalogenation" and last.inputs == (first.product,)
    assert not plan(target, stock, max_steps=1)["found"]
    assert not plan(target, stock, max_steps=2, exclude=["aromatic dehalogenation"])["found"]


def test_ether_bridge_respects_constraints_and_stock():
    target = "CCOc1ccc(C(=O)O)cc1"
    stock = ["Oc1ccc(C(=O)OCC)cc1", "CCBr"]
    for name in (primary._PHENOL, "ester hydrolysis"):
        assert not plan(target, stock, max_steps=2, exclude=[name])["found"]
    assert not plan(target, [stock[0], "CBr"], max_steps=2)["found"]
    forced = plan(target, stock, max_steps=2, final_reaction=primary._PHENOL)
    assert list(forced["steps"].reaction) == ["ester hydrolysis", primary._PHENOL]


@pytest.mark.parametrize("x", ["Cl", "F", "Br"])
@pytest.mark.parametrize("index", [0, 1])
def test_alkyl_substituted_haloarene_is_conditional(x, index):
    ring = "CCc1cc(" + x + ")ccc1"
    spacer = "C" * (index + 1)
    donor = "CC(C)(Cl)" + spacer + "C(C)(C)Cl"
    target = "CCc1cc(" + x + ")c2c(c1)C(C)(C)" + spacer + "C2(C)C"
    step, = plan(target, [ring, donor], max_steps=1, forward_depth=0)["steps"].itertuples()
    assert step.reaction == annulation._STEPS[index] and step.coproducts == ("Cl", "Cl")
    assert step.alternatives == 1 and "deactivates" in str(step.cautions)
    for other in (x + "c1ccccc1", "Cc1cc(Cl)cc(" + x + ")c1"):
        assert not octk.reaction_outcomes(other, step.reaction, donor)["outcomes"]
