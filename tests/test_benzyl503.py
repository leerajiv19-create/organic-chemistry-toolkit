"""Pair-specific benzylation, regioisomers and exact forward/reverse stock."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _primary_transfer as primary, _pyridone_transfer as pyr
from organic_chemistry_toolkit.route_planner import _step


_ARM = "C[C@H](F)c1ccc([13CH2]{})cc1"
_BOC = "CC(C)(C)OC(=O)N[C@@H](C)"
_PYRAZOLE = _BOC + "c1cc[15nH]n1"
_PYRIDONE = "[18O]=c1cc(-c2ccncc2)cc[15nH]1"


def _group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def test_simple_benzylation_still_uses_original_rules():
    for ring, names, sites in (
        ("O=c1cccc[nH]1", pyr._HALIDES["Br"][:2], ("n2ccccc2=O", "Oc2ccccn2")),
        ("O=c1cc[nH]cc1", pyr._HALIDES["Br"][2:], ("n2ccc(=O)cc2", "Oc2ccncc2")),
        ("Cc1cc[nH]n1", primary._RING_SITES["Br"][:2], ("n2ccc(C)n2", "n2nccc2C")),
    ):
        for name, site in zip(names, sites, strict=True):
            report = octk.reaction_outcomes("BrCc1ccccc1", name, ring, explain=True)
            assert not report.get("conditional_site")
            assert report["outcomes"] == [_group("c1ccc(C" + site + ")cc1", "Br")]


def _compare(halide, ring, names, targets, x):
    expected = {_group(s, x) for s in targets}
    assert len(expected) == 2
    for name, target in zip(names, targets, strict=True):
        report = octk.reaction_outcomes(halide, name, ring, explain=True)
        assert report["conditional_site"] and not report["major_outcomes"]
        assert report["outcomes"] == [_group(target, x)]
        step = _step((halide, ring), name, Chem.CanonSmiles(target), "check")
        assert step["selectivity"] == "unranked"
        assert set(step["other_products"]) == expected - {_group(target, x)}
        assert _step((halide, ring), name, Chem.CanonSmiles(target.replace("[C@H]", "[C@@H]")),
                     "wrong stereo") is None


@pytest.mark.parametrize("x", ["Br", "Cl", "I"])
def test_pyridone_n_o_and_labelled_remote_stereo(x):
    targets = [_ARM.format(site) for site in (
        "[15n]2ccc(-c3ccncc3)cc2=[18O]", "[18O]c2cc(-c3ccncc3)cc[15n]2")]
    _compare(_ARM.format(x), _PYRIDONE, pyr._HALIDES[x][:2], targets, x)
    ring = "O=c1cc[nH]c(C(=O)NC)c1"
    targets = [_ARM.format(site) for site in ("n2c(C(=O)NC)cc(=O)cc2", "Oc2ccnc(C(=O)NC)c2")]
    _compare(_ARM.format(x), ring, pyr._HALIDES[x][2:], targets, x)


@pytest.mark.parametrize("x", ["Br", "Cl", "I"])
def test_two_labelled_pyrazole_nitrogens_and_boc_retention(x):
    targets = [_BOC + "c1cc[15n]([13CH2]c2ccc([C@H](C)F)cc2)n1",
               _BOC + "c1cc[15n]n1[13CH2]c2ccc([C@H](C)F)cc2"]
    _compare(_ARM.format(x), _PYRAZOLE, primary._RING_SITES[x][:2], targets, x)


def test_boc_on_benzyl_donor_and_imidazole_other_n():
    donor = _BOC + "c1ccc(CBr)cc1"
    name = primary._RING_SITES["Br"][2]
    target = _BOC + "c1ccc(Cn2c[15n]cc2F)cc1"
    assert octk.reaction_outcomes(donor, name, "Fc1c[15nH]cn1")["outcomes"] == [_group(target, "Br")]


@pytest.mark.parametrize("ring,target", [
    (_PYRIDONE, "[18O]=c1cc(-c2ccncc2)cc[15n]1[13CH2]c1ccccc1"),
    (_PYRIDONE, "c1ccc([13CH2][18O]c2cc(-c3ccncc3)cc[15n]2)cc1"),
    (_PYRAZOLE, _BOC + "c1cc[15n]n1[13CH2]c1ccccc1"),
])
def test_autonomous_exact_stock_and_rival(ring, target):
    stock = ["Br[13CH2]c1ccccc1", ring]
    result = octk.plan_retrosynthesis(target, stock, max_steps=1, first_match=True,
                                      carbon_stock=True, stock_only=True,
                                      review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.alternatives == 1 and step.selectivity == "unranked"
    assert {ref[1] for ref in step.route_origins.values()} == set(_group(*stock))
    assert "spectator survival" in str(step)


@pytest.mark.parametrize("halide", ["CBr", "BrCCc1ccccc1", "CC(Br)c1ccccc1", "BrCc1ccc(CBr)cc1",
                                    "BrCc1ccc(O)cc1", "BrCc1ccc(N)cc1", "BrCc1ccc(SC)cc1",
                                    "BrCc1ccccc1.C", "BrCc1ccc(C=O)cc1"])
def test_no_exception_for_wrong_donor_or_competing_functionality(halide):
    for ring, names in ((_PYRIDONE, pyr._HALIDES["Br"]), (_PYRAZOLE, primary._RING_SITES["Br"])):
        for name in names:
            assert not octk.reaction_outcomes(halide, name, ring)["outcomes"]


@pytest.mark.parametrize("ring", ["NCCc1cc[nH]n1", "CCOC(=O)NCc1cc[nH]n1", _BOC + "c1cc[nH]c1",
                                  _BOC + "c1c(O)c[nH]n1", _BOC + "c1c(N)c[nH]n1",
                                  "O=c1cc(-c2ccncc2)c(O)c[nH]1", "O=c1cc(-c2nccnc2)cc[nH]1"])
def test_no_general_protic_or_basic_site_waiver(ring):
    for name in (*primary._RING_SITES["Br"], *pyr._HALIDES["Br"]):
        assert not octk.reaction_outcomes("BrCc1ccccc1", name, ring)["outcomes"]
