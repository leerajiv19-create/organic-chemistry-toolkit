"""Transfer controls for ring construction, masks and explicit heteroatom donors."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


MASK = "2,5-dimethylpyrrole amine protection"
RELEASE = "2,5-dimethylpyrrole amine deprotection"
SULFAMOYL = "O-sulfamoylation with sulfamoyl chloride"
TRANSFER = "alcohol sulfamoylation with an activated aryl sulfamate"
CHLORINATE = "aminopyrazole C4 chlorination with sulfuryl chloride"
THIAZOLE = "oxidative aminobenzothiazole formation with thiocyanate"
THIOETHER = "arenethiol alkylation with a primary halide"
ANNULATE = "benzothiophene cyclization of an arylthio acetal"
BROMINATE = "benzylic methyl bromination with NBS"
ALKYLATE = "uracil ring N-alkylation"
NITROSATE = "6-aminouracil C5 nitrosation"
REDUCE = "5-nitroso-6-aminouracil reduction"


def group(*structures):
    return tuple(sorted(map(Chem.CanonSmiles, structures)))


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_sulfamoylation_preserves_labeled_alcohol_and_separates_donor_oxygen(hand):
    alcohol = f"C[C{hand}H]([18OH])CC"
    target = f"C[C{hand}H]([18O][34S](=O)(=O)[15NH2])CC"
    donor = "[15NH2][34S](=O)(=O)"
    assert octk.reaction_outcomes(alcohol, SULFAMOYL, donor + "[37Cl]")["outcomes"] == [
        group(target, "[37ClH]")]
    for halogen in ("F", "Cl"):
        ring = f"c1c({halogen})c({halogen})c({halogen})c({halogen})c1{halogen}"
        report = octk.reaction_outcomes(alcohol, TRANSFER, donor + "[17O]" + ring)
        assert report["outcomes"] == [group(target, "[17OH]" + ring)]
    plan = octk.plan_retrosynthesis(target, [alcohol, donor + "Cl"], stock_only=True,
                                    max_steps=1, forward_depth=0, final_reaction=SULFAMOYL, show=False)
    assert plan["found"]


@pytest.mark.parametrize("feed", ["CCO", "Oc1ccccc1", "CC(C)(C)O"])
def test_sulfamoyl_chloride_is_not_an_aryl_sulfamate_or_a_sulfonyl_chloride(feed):
    assert octk.reaction_outcomes(feed, SULFAMOYL, "NS(=O)(=O)Cl")["outcomes"]
    for other in ("CS(=O)(=O)Cl", "CNS(=O)(=O)Cl", "NS(=O)(=O)Cl.C"):
        assert not octk.reaction_outcomes(feed, SULFAMOYL, other)["outcomes"]
    report = octk.reaction_outcomes(feed, TRANSFER, "NS(=O)(=O)Oc1ccccc1", explain=True)
    assert not report["outcomes"] and "plain phenyl" in report["template_scope"]


@pytest.mark.parametrize("start", ["OCCO", "NCCO", "SCCO", "CC(O)OC", "CC(=O)O"])
def test_competing_or_wrong_hydroxyl(start):
    assert not octk.reaction_outcomes(start, SULFAMOYL, "NS(=O)(=O)Cl")["outcomes"]


@pytest.mark.parametrize("side", ["CC", "C[C@H](F)C", "C[C@@H](F)C", "c1ccccc1", "c1ccccn1"])
def test_pyrrole_mask_roundtrip_with_original_nitrogen(side):
    source = "[15NH2]" + side
    protected = "Cc1ccc(C)[15n]1-" + side
    result = octk.reaction_outcomes(source, MASK, "CC(=[18O])CCC(C)=O")
    assert result["outcomes"] == [group(protected, "O", "[18OH2]")]
    assert octk.reaction_outcomes(protected, RELEASE)["outcomes"] == [group(source)]


@pytest.mark.parametrize("source", ["Cn1cccc1", "Cn1c(C)cc(C)c1", "Cn1c(C)c(F)cc1C",
                                    "O=CCn1c(C)ccc1C", "N#CCn1c(C)ccc1C"])
def test_pyrrole_mask_regiochemistry_and_hydroxylamine_competition(source):
    assert not octk.reaction_outcomes(source, RELEASE)["outcomes"]


def test_pyrazole_chlorination_tracks_both_chlorines_and_sulfur():
    result = octk.reaction_outcomes("CCn1nc(N)cc1", CHLORINATE, "[37Cl][34S](=O)(=O)Cl")
    assert set(result["outcomes"]) == {
        group("CCn1nc(N)c([37Cl])c1", "O=[34S]=O", "Cl"),
        group("CCn1nc(N)c(Cl)c1", "O=[34S]=O", "[37ClH]")}
    assert not result["major_outcomes"]
    assert not octk.reaction_outcomes("CCn1nc(N)cc1", CHLORINATE, "O=S(Cl)Cl")["outcomes"]
    assert not octk.reaction_outcomes("CCn1nc(N)c(C)c1", CHLORINATE, "O=S(=O)(Cl)Cl")["outcomes"]


@pytest.mark.parametrize("counterion", ["", ".[Na+]", ".[K+]", ".[NH4+]"])
def test_thiocyanate_n_is_exocyclic_and_aniline_n_joins_ring(counterion):
    for aniline, ion, product in (
        ("Cc1ccc([15NH2])cc1", "N#[13C][34S-]", "Cc1ccc2[15n][13c](N)[34s]c2c1"),
        ("Cc1ccc(N)cc1", "[15N]#C[S-]", "Cc1ccc2nc([15NH2])sc2c1"),
    ):
        result = octk.reaction_outcomes(aniline, THIAZOLE, ion + counterion)
        assert result["outcomes"] == [group(product)]


@pytest.mark.parametrize("bad", ["N#CS", "N#CSC", "N#C[S-].C", "N#C[S-].[K+].[K+]", "[C-]#N"])
def test_thiocyanate_slot_does_not_silently_activate_or_discard(bad):
    assert not octk.reaction_outcomes("Cc1ccc(N)cc1", THIAZOLE, bad)["outcomes"]


def test_acid_requires_activation_and_open_para_is_outside_scope():
    assert not octk.reaction_outcomes("Nc1ccccc1", THIAZOLE, "N#C[S-]")["outcomes"]
    stock = ["Cc1ccc(N)cc1", "N#[13C]S"]
    target = "Cc1ccc2n[13c](N)sc2c1"
    options = dict(stock_only=True, carbon_stock=True, final_reaction=THIAZOLE, show=False)
    assert not octk.plan_retrosynthesis(target, stock, max_steps=1, **options)["found"]
    plan = octk.plan_retrosynthesis(target, stock, max_steps=2, top=1, **options)
    assert plan["steps"].reaction.tolist() == ["thiocyanic acid deprotonation", THIAZOLE]


def test_two_ortho_positions_and_two_distinct_alcohol_coproducts():
    result = octk.reaction_outcomes("CO[C@H](CSc1cccc(C)c1)OCC", ANNULATE)
    assert set(result["outcomes"]) == {
        group("Cc1ccc2ccsc2c1", "CCO", "CO"), group("Cc1cccc2sccc12", "CCO", "CO")}
    assert not result["major_outcomes"]
    assert not octk.reaction_outcomes("COC(CSc1c(C)cccc1C)OC", ANNULATE)["outcomes"]


@pytest.mark.parametrize("bad", ["CC(C)Br", "BrCC(C)(C)C", "Brc1ccccc1", "ClCCBr", "CC(=O)Cl"])
def test_thiolate_primary_substitution_scope(bad):
    assert not octk.reaction_outcomes("Sc1ccccc1", THIOETHER, bad)["outcomes"]


def test_benzothiophene_closure_uses_both_acetal_backbone_carbons():
    thiol = "Sc1ccccc1"
    halide = "CO[13CH]([13CH2]Br)OC"
    target = "c1ccc2s[13cH][13cH]c2c1"
    plan = octk.plan_retrosynthesis(target, [thiol, halide], max_steps=2, max_nodes=24, top=1,
                                    stock_only=True, carbon_stock=True, forward_depth=2, show=False)
    first, last = plan["steps"].itertuples()
    assert first.reaction == THIOETHER and last.reaction == ANNULATE
    assert last.coproducts == ("CO", "CO")
    assert Counter(ref[1] for ref in last.route_origins.values()) == {
        Chem.CanonSmiles(thiol): 6, Chem.CanonSmiles(halide): 2}


def test_only_bromine_transfers_from_nbs():
    nbs = "O=C1CC[13C](=O)N1[81Br]"
    result = octk.reaction_outcomes("[13CH3]c1ccccc1", BROMINATE, nbs)
    assert result["outcomes"] == [group("[81Br][13CH2]c1ccccc1", "O=C1CC[13C](=O)N1")]
    for source in ("CCc1ccccc1", "Cc1ccc(C=C)cc1", "Cc1ccc(N)cc1"):
        assert not octk.reaction_outcomes(source, BROMINATE, nbs)["outcomes"]


def test_uracil_n_sites_and_transfer_of_nitrous_acid_nitrogen():
    ring = "Nc1cc(=O)[nH]c(=O)[nH]1"
    result = octk.reaction_outcomes(ring, ALKYLATE, "CCBr")
    assert set(result["outcomes"]) == {group(s, "Br") for s in (
        "CCn1c(=O)cc(N)[nH]c1=O", "CCn1c(N)cc(=O)[nH]c1=O")}
    assert not result["major_outcomes"]
    for source in ("Cn1c(=O)cc(N)n(CC)c1=O", "CCn1c(=O)cc(N)[nH]c1=O"):
        intermediate = source.replace("cc(N)", "c([15N]=[18O])c(N)")
        product = source.replace("cc(N)", "c([15NH2])c(N)")
        assert octk.reaction_outcomes(source, NITROSATE, "O[15N]=[18O]")["outcomes"] == [
            group(intermediate, "O")]
        assert octk.reaction_outcomes(intermediate, REDUCE)["outcomes"] == [group(product, "[18OH2]")]


@pytest.mark.parametrize("wrong", ["Nc1c(C)c(=O)[nH]c(=O)[nH]1", "O=c1cc[nH]c(=O)[nH]1", "Nc1ccccc1"])
def test_nitrosation_needs_both_c6_amine_and_open_c5(wrong):
    assert not octk.reaction_outcomes(wrong, NITROSATE, "O=NO")["outcomes"]
