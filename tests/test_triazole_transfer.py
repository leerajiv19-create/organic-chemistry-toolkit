"""Independent analogues for net aminoguanidine cyclodehydration."""
from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _triazole_transfer as triazole


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def outcomes(name, donor, ester):
    report = octk.reaction_outcomes(donor, name, ester, explain=True)
    assert not report["invalid_outcomes"]
    assert not report["major_outcomes"]
    return set(report["outcomes"])


@pytest.mark.parametrize("rule", tuple(triazole._families()), ids=lambda r: r[0])
def test_exact_stock_roundtrip(rule):
    name, _, cut, _, feeds, example = rule
    assert outcomes(name, *feeds) == {group(*example)}
    donor, ester = feeds
    assert not outcomes(name, donor, "CCC(=O)OC" if ester.endswith("OCC") else "CCC(=O)OCC")
    assert not outcomes(name, "NNC(=N)N" if donor == "NN=C(N)N" else "NN=C(N)N", ester)
    pairs = ReactionFromSmarts(cut).RunReactants((Chem.MolFromSmiles(example[0]),))
    assert [tuple(map(Chem.MolToSmiles, p)) for p in pairs] == [tuple(map(Chem.CanonSmiles, feeds))]


def test_isotopes_track_both_ring_carbons_and_leaving_groups():
    donor = "[15NH2]N[13C](=[15NH])N"
    ester = "F[12C](F)(F)[13C](=[17O])[18O][13CH3]"
    assert outcomes(triazole._STEPS[0], donor, ester) == {
        group("F[12C](F)(F)[13c]1[15nH]n[13c](N)[15n]1", "[17OH2]", "[13CH3][18OH]")}


@pytest.mark.parametrize("side", ["", "c1cccnc1-", "C[C@H](F)", "C/C=C/", "C/C=C\\"])
def test_three_unranked_nh_forms(side):
    observed = set()
    for name in triazole._STEPS[3:6]:
        observed.update(outcomes(name, "NNC(N)=N", side + "C(=O)OCC"))
        if "=" in side:
            assert "Michael addition" in octk.reaction_conditions[name]
    assert observed == {group(side + ring, "CCO", "O") for ring in (
        "c1nc(N)n[nH]1", "c1nc(N)[nH]n1", "c1[nH]c(N)nn1")}


@pytest.mark.parametrize("ester", ["CC(=O)O", "CC(=O)OCCC", "COC(=O)OC", "COC(N)=O",
                                   "COC(=O)C=O", "COC(=O)CCN", "COC(=O)CBr", "COC(=O)C.O"])
def test_nonesters_and_competing_sites(ester):
    assert not outcomes(triazole._STEPS[0], "NNC(N)=N", ester)


@pytest.mark.parametrize("donor", ["NC(=N)N", "NNC(N)=O", "CNNC(=N)N", "NNC(=[NH2+])N.[Cl-]",
                                   "NNC(N)=N.N", "NN=C(N)N"])
def test_exact_free_base_only(donor):
    assert not outcomes(triazole._STEPS[0], donor, "CC(=O)OC")


@pytest.mark.parametrize("target", ["Cc1nnc(N)n1C", "Cc1nnc(NC)[nH]1", "Nc1nn[nH]c1C", "Nc1nnc(O)[nH]1"])
def test_reverse_rejects_wrong_ring_or_substitution(target):
    for _, _, cut, *_ in triazole._families():
        assert not ReactionFromSmarts(cut).RunReactants((Chem.MolFromSmiles(target),))


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("donor,tail", [("NN=C(N)N", "C"), ("NNC(=N)N", "CC")])
def test_stock_only_route(mode, donor, tail):
    ester = "CC(C)C(=O)O" + tail
    target = "CC(C)c1nnc(N)[nH]1"
    settings = dict(search=mode, max_steps=1, max_nodes=20, first_match=True,
                    show=False, stock_only=True, carbon_stock=True)
    result = octk.plan_retrosynthesis(target, [donor, ester], **settings)
    step, = result["steps"].itertuples()
    assert step.reaction in triazole._STEPS
    assert group(*step.coproducts) == group("O", "O" + tail)
    assert Counter(v[1] for v in step.route_origins.values()) == {
        Chem.CanonSmiles(donor): 1, Chem.CanonSmiles(ester): 4}
    assert not octk.plan_retrosynthesis(target, [ester], **settings)["found"]


@pytest.mark.parametrize("side,competes", [("C/C=C/", True), ("CCC", False)])
def test_route_warns_about_conjugate_capture_only_when_relevant(side, competes):
    route = octk.plan_retrosynthesis(
        side + "c1[nH]nc(N)n1", ["NNC(=N)N", side + "C(=O)OC"],
        max_steps=1, stock_only=True, carbon_stock=True, first_match=True, show=False)
    step, = route["steps"].itertuples()
    assert step.selectivity == "unranked"
    assert ("Conjugate addition" in str(step.cautions)) == competes
    assert "tautomer" in str(step.cautions)
