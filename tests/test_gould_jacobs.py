"""Check pyrazole fusion orientation, donor accounting and ordered acid release."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._gould_jacobs import _CLOSE, _CONDENSE, _DECARB


AMINE = "CCn1nccc1N"
DONOR = "CCOC=C(C(=O)OCC)C(=O)OCC"
OPEN = "CCOC(=O)C(=CNc1ccnn1CC)C(=O)OCC"
ESTER = "CCOC(=O)c1cnc2c(cnn2CC)c1O"
ACID = "CCn1ncc2c(O)c(C(=O)O)cnc21"
FINAL = "CCn1ncc2c(O)ccnc21"
SEQUENCE = (_CONDENSE, _CLOSE, "ester hydrolysis", _DECARB)


def atoms(*smiles):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for s in smiles for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


@pytest.mark.parametrize("name,feeds,product,leaving", [
    (_CONDENSE, (AMINE, DONOR), OPEN, "CCO"),
    (_CLOSE, (OPEN,), ESTER, "CCO"),
    (_DECARB, (ACID,), FINAL, "O=C=O"),
])
def test_single_balanced_event_and_exact_reverse(name, feeds, product, leaving):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:])
    assert report["outcomes"] == [tuple(sorted((product, leaving)))]
    assert atoms(*feeds) == atoms(product, leaving)
    assert any(r["forward_reaction"] == name and r["forward_status"] == "exact_match"
               and set(r["precursors"]) == set(feeds)
               for r in octk.retrosynthesis(product, return_details=True))


def test_equivalent_ester_arms_become_distinguishable_with_labels():
    amine = "CCn1nccc1[15NH2]"
    donor = "CC[17O][13CH]=C([13C](=[18O])OCC)C(=O)OCC"
    [first] = octk.reaction_outcomes(amine, _CONDENSE, donor)["outcomes"]
    assert atoms(*first) == atoms(amine, donor) and "CC[17OH]" in first
    intermediate = max(first, key=len)
    closure = octk.reaction_outcomes(intermediate, _CLOSE)
    assert len(closure["outcomes"]) == 2 and not closure["major_outcomes"]
    endpoints = set()
    for group in closure["outcomes"]:
        assert atoms(*group) == atoms(intermediate) and "CCO" in group
        ester = max(group, key=len)
        [hydrolysis] = octk.reaction_outcomes(ester, "ester hydrolysis")["outcomes"]
        assert atoms(*hydrolysis) == atoms(ester, "O")
        acid = max(hydrolysis, key=len)
        [last] = octk.reaction_outcomes(acid, _DECARB)["outcomes"]
        assert atoms(*last) == atoms(acid)
        endpoints.add(last)
    # One ester carbonyl supplies ring C4 and its OH; the other leaves in CO2.
    expected = [
        ("CCn1ncc2[13c]([18OH])c[13cH][15n]c21", "O=C=O"),
        ("CCn1ncc2c(O)c[13cH][15n]c21", "O=[13C]=[18O]"),
    ]
    assert endpoints == {tuple(sorted(map(Chem.CanonSmiles, pair))) for pair in expected}


@pytest.mark.parametrize("feed", [
    "Nc1cc[nH]n1", "CCn1nc(N)cc1", "CCn1ncc(C)c1N", "CCn1nccc1NC",
    "CCn1nccc1[NH3+]", "CCn1nc(N)cc1N", "CCn1nccc1N.O", "Nc1ccccc1",
    "OCCn1nccc1N", "CC(=O)n1nccc1N", "CCn1nccc1O",
])
def test_exocyclic_amine_and_open_c4_required(feed):
    assert not octk.reaction_outcomes(feed, _CONDENSE, DONOR)["outcomes"]


@pytest.mark.parametrize("feed", [
    "CCOC(=O)CC(=O)OCC", "COC=C(C(=O)OCC)C(=O)OCC", "CCOC=C(C(=O)OC)C(=O)OCC",
    "CCOC=C(C(=O)OCC)C#N", "CCOC=C(C(=O)OCC)C(=O)O", DONOR + ".CCO",
])
def test_no_invented_ethoxy_groups(feed):
    assert not octk.reaction_outcomes(AMINE, _CONDENSE, feed)["outcomes"]


@pytest.mark.parametrize("feed", [
    OPEN.replace("ccnn", "c(C)cnn"), OPEN.replace("nn1CC", "n[nH]1"),
    OPEN.replace("OCC", "OC"), OPEN.replace("CNc", "CN(C)c"), DONOR,
])
def test_cyclization_requires_the_correct_open_intermediate(feed):
    assert not octk.reaction_outcomes(feed, _CLOSE)["outcomes"]


@pytest.mark.parametrize("feed", [
    ESTER, ACID.replace("C(=O)O", "C(=O)[O-]"), ACID.replace("c(O)", "c(OC)"),
    ACID.replace("c(O)", "c"), "O=C(O)c1ccccc1O", "CCn1ncc2c(O)cc(C(=O)O)nc21",
    "CCn1nc(C(=O)O)c2c(O)c(C(=O)O)cnc21",
])
def test_decarboxylation_is_not_generic_acid_deletion(feed):
    assert not octk.reaction_outcomes(feed, _DECARB)["outcomes"]


def plan(amine=AMINE, target=FINAL, depth=4, **options):
    return octk.plan_retrosynthesis(
        target, [amine, DONOR], max_steps=depth, max_nodes=30, stock_only=True,
        first_match=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        show=False, **options)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_atom_origins_and_remote_configuration(mode, tag):
    side = f"C[C{tag}H](F)C"
    amine = Chem.CanonSmiles(side + "n1nccc1N")
    target = Chem.CanonSmiles(side + "n1ncc2c(O)ccnc21")
    route = plan(amine, target, search=mode)
    steps = list(route["steps"].itertuples())
    assert tuple(s.reaction for s in steps) == SEQUENCE
    assert [s.coproducts for s in steps] == [("CCO",)] * 3 + [("O=C=O",)]
    assert [sum(x[1] == DONOR for x in s.route_origins.values()) for s in steps] == [8, 6, 4, 3]
    assert Counter(x[1] for x in steps[-1].route_origins.values()) == {amine: 6, DONOR: 3}
    assert steps[-1].product == target


def test_four_distinct_operations_are_needed():
    assert not plan(depth=3)["found"]
    for name in SEQUENCE:
        assert not plan(exclude=[name])["found"]


@pytest.mark.parametrize("stock", [
    [AMINE], [AMINE, "CCOC(=O)CC(=O)OCC", "CCO"],
    [AMINE, "COC=C(C(=O)OCC)C(=O)OCC"], ["CCn1nc(N)cc1", DONOR],
])
def test_reverse_cuts_cannot_create_a_missing_stock_partner(stock):
    result = octk.plan_retrosynthesis(
        FINAL, stock, max_steps=4, max_nodes=30, stock_only=True,
        first_match=True, carbon_stock=True, strict_stereo=True, show=False)
    assert not result["found"]
