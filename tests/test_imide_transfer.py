"""Exact donors, workup coproducts, tautomer graphs and transfer scope."""
from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _amidoxime as amid, _imide_transfer as imide
from organic_chemistry_toolkit._site_competition import _conflict


def group(*xs):
    return tuple(sorted(map(Chem.CanonSmiles, xs)))


def outcomes(name, *xs):
    result = octk.reaction_outcomes(xs[0], name, *xs[1:], explain=True)
    assert not result["invalid_outcomes"]
    return set(result["outcomes"])


def inventory(xs):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for x in xs for a in Chem.AddHs(Chem.MolFromSmiles(x)).GetAtoms())


@pytest.mark.parametrize("rule", [*imide._families(), *amid._ester_families()], ids=lambda r: r[0])
def test_complete_inventory_and_exact_reverse(rule):
    name, _, reverse, _, feeds, example = rule
    observed = outcomes(name, *feeds)
    assert group(*example) in observed
    for row in observed:
        assert inventory(row) == inventory(feeds)
        main = max(row, key=lambda s: Chem.MolFromSmiles(s).GetNumHeavyAtoms())
        cuts = ReactionFromSmarts(reverse).RunReactants((Chem.MolFromSmiles(main),))
        assert {tuple(map(Chem.MolToSmiles, pair)) for pair in cuts} == {tuple(map(Chem.CanonSmiles, feeds))}


@pytest.mark.parametrize("chain", ["C[C@@H](F)C", "c1ccccc1", "c1ccn(C)n1"])
def test_mask_and_release_retain_nitrogen(chain):
    # Prefix the amino site so it bonds to carbon even on an azole.
    amine = "[15NH2]" + chain
    mask = "O=C1[18O]C(=O)c2ccccc21"
    row, = outcomes(imide._MASK, amine, mask)
    assert "[18OH2]" in row and inventory(row) == inventory([amine, mask])
    protected, = set(row) - {"[18OH2]"}
    assert outcomes("phthalimide hydrazinolysis", protected) == {
        group(amine, "O=C1NNC(=O)c2ccccc21")}


def test_acid_supplies_bridge_and_both_waters_without_exchanging_n():
    observed = outcomes(imide._BENZIM, "C[13C](=[17O])[18OH]", "CC[15NH]c1ccc(F)cc1N")
    assert observed == {group("CC[15n]1[13c](C)nc2cc(F)ccc21", "[17OH2]", "[18OH2]")}


def test_azine_tautomers_not_an_assigned_major_product():
    result = octk.reaction_outcomes("O=C(O)c1ccccc1", imide._AZINE, "Nc1ncccc1N")
    assert not result["major_outcomes"]
    assert set(result["outcomes"]) == {
        group("c1ccccc1-c1nc2ncccc2[nH]1", "O", "O"),
        group("c1ccccc1-c1nc2cccnc2[nH]1", "O", "O")}


@pytest.mark.parametrize("index,feed", [(0, "C[13C]([15NH2])=N[18OH]"), (1, "C[13C](=[15NH])N[18OH]")])
def test_oxadiazole_isotope_paths_and_tautomer_identity(index, feed):
    ester = "CC[12C](=[17O])[16O]C"
    expected = group("C[13c]1n[18o][12c](CC)[15n]1", "[17OH2]", "C[16OH]")
    assert outcomes(amid._ESTERS[index], feed, ester) == {expected}
    assert not outcomes(amid._ESTERS[1-index], feed, ester)
    assert not outcomes(amid._ESTERS[index+2], feed, ester)


@pytest.mark.parametrize("amine", ["CNC", "NCCN", "Nc1ccc(N)cc1", "Nc1ccc(O)cc1",
                                    "NCCBr", "NCC=O", "C[NH3+]", "NCCS"])
def test_mask_exclusions(amine):
    assert not outcomes(imide._MASK, amine, "O=C1OC(=O)c2ccccc21")


@pytest.mark.parametrize("partner", ["Nc1cc(N)ccc1", "CNc1ccccc1NC", "Nc1ccc(N)nc1",
                                      "Nc1c(N)cc(N)cc1", "Nc1ccccc1N"])
def test_wrong_ring_or_donor(partner):
    for name in (imide._BENZIM, imide._AZINE):
        assert not outcomes(name, "CCC(=O)O", partner)


@pytest.mark.parametrize("ester", ["COC(=O)C(=O)OC", "CCOC(=O)OC", "ClCC(=O)OC",
                                    "C=CC(=O)OC", "COC(=O)CO", "NCC(=O)OC"])
def test_competing_ester_sites(ester):
    assert not outcomes(amid._ESTERS[0], "CC(N)=NO", ester)


@pytest.mark.parametrize("source,blocked", [("Oc1ccccc1CBr", True), ("Oc1ccc(CCl)cc1", True),
                                            ("Oc1cccc(CBr)c1", False), ("Oc1ccc(Br)cc1", False)])
def test_phenoxide_elimination_requires_conjugation(source, blocked):
    assert _conflict(Chem.MolFromSmiles(source), "phenol Williamson synthesis", "") == blocked


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("target,site", [("CCn1nc(C)cc1N", "drawn NH"), ("CCn1nc(N)cc1C", "adjacent N")])
def test_amine_mask_azole_alkylation_and_release(mode, target, site):
    stock = ["Nc1cc(C)n[nH]1", "O=C1OC(=O)c2ccccc21", "CCI"]
    settings = dict(search=mode, max_nodes=30, max_steps=3, first_match=True,
                    stock_only=True, carbon_stock=True, review_competition=True, show=False)
    result = octk.plan_retrosynthesis(target, stock, **settings)
    first, middle, last = result["steps"].itertuples()
    assert first.reaction == imide._MASK
    assert first.coproducts == ("O",)
    assert middle.reaction.endswith(f"primary iodide ({site})")
    assert last.reaction == "phthalimide hydrazinolysis"
    assert Counter(v[1] for v in middle.route_origins.values()) == dict(zip(map(Chem.CanonSmiles, stock), (4, 8, 2)))
    assert Counter(v[1] for v in last.route_origins.values()) == {Chem.CanonSmiles(stock[0]): 4, "CCI": 2}
    assert not octk.plan_retrosynthesis(target, [stock[0], stock[2]], **settings)["found"]
