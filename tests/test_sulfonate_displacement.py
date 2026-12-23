"""Independent stock, spatial configuration and atom-transfer checks."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


ACTIVATE = "alcohol activation with sulfonyl chloride"
DISPLACE = "alkyl sulfonate cyanation with cyanide ion"
CLEAVE = "vinyl ether hydrolysis"
MS = "CS(=O)(=O)Cl"
TS = "Cc1ccc(S(=O)(=O)Cl)cc1"


def group(*structures):
    return tuple(sorted(Chem.CanonSmiles(s) for s in structures))


@pytest.mark.parametrize("before,after", [("@", "@@"), ("@@", "@")])
@pytest.mark.parametrize("tail", ["C", "c1ccc(C)cc1", "[13CH3]"])
def test_activation_retains_carbon_and_displacement_inverts(before, after, tail):
    start = f"C[C{before}H]([18OH])C[C@H](F)C"
    reagent = "ClS(=O)(=O)" + tail
    activated = f"C[C{before}H]([18O]S(=O)(=O){tail})C[C@H](F)C"
    target = f"C[C{after}H]([13C]#[15N])C[C@H](F)C"
    leaving = "[18O-]S(=O)(=O)" + tail
    first = octk.reaction_outcomes(start, ACTIVATE, reagent)
    assert first["outcomes"] == [group(activated, "Cl")]
    mol = Chem.MolFromSmiles(activated)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        second = octk.reaction_outcomes(feed, DISPLACE, "[13C-]#[15N]", explain=True)
        assert second["outcomes"] == [group(target, leaving)]
        assert not second["major_outcomes"]
        row, = second["ranked_outcomes"]
        parts = row["why"]["changes"]["product_origins"]
        assert Counter(ref for part in parts for ref in part) == Counter(
            (slot, i) for slot, n in enumerate([mol.GetNumAtoms(), 2]) for i in range(n))
        index = row["products"].index(Chem.CanonSmiles(target))
        carbon, nitrogen = Chem.MolFromSmiles(row["products"][index]).GetSubstructMatch(
            Chem.MolFromSmarts("C#N"))
        assert parts[index][carbon] == (1, 0) and parts[index][nitrogen] == (1, 1)


@pytest.mark.parametrize("chloride", [MS, TS, "CCS(=O)(=O)Cl"])
@pytest.mark.parametrize("donor", ["[13C-]#N", "[K+].[13C-]#N", "[Na+].[13C-]#N"])
def test_reverse_search_uses_actual_sulfonyl_partner_and_counterion(chloride, donor):
    def plan(hand, source):
        return octk.plan_retrosynthesis(
            f"C[C{hand}H]([13C]#N)CC", ["C[C@H](O)CC", chloride, source],
            forward_depth=0, max_steps=2, stock_only=True, carbon_stock=True,
            required_start=chloride, final_reaction=DISPLACE, show=False)

    first, last = plan("@@", donor)["steps"].itertuples()
    assert first.reaction == ACTIVATE and first.inputs[1] == Chem.CanonSmiles(chloride)
    assert last.inputs == (first.forward_product, Chem.CanonSmiles(donor))
    assert Counter(r[1] for r in last.route_origins.values()) == {
        Chem.CanonSmiles("C[C@H](O)CC"): 4, Chem.CanonSmiles(donor): 1}
    assert not plan("@", donor)["found"]
    assert not plan("@@", "[C-]#N")["found"]


def test_neutral_donor_requires_its_own_step():
    def plan(budget):
        return octk.plan_retrosynthesis("CC[13C]#N", ["CCOS(C)(=O)=O", "[13CH]#N"],
                                        max_steps=budget, stock_only=True, carbon_stock=True,
                                        final_reaction=DISPLACE, forward_depth=0, show=False)
    assert not plan(1)["found"]
    assert plan(2)["steps"].reaction.tolist() == ["HCN deprotonation", DISPLACE]


def test_haloacid_net_conversion_is_not_a_single_cyanide_step():
    source = "BrCCC(=O)O"
    target = "N#CCCC(=O)O"
    net = octk.reaction_outcomes(source, "halide to nitrile", explain=True)
    assert net["outcomes"] == [group(target)]
    assert "neutralization" in net["template_scope"] and "workup" in net["template_scope"]
    assert not octk.reaction_outcomes(source, "alkyl halide cyanation with cyanide ion", "[C-]#N")["outcomes"]
    assert not octk.plan_retrosynthesis(target, [source], max_steps=1, stock_only=True,
                                       final_reaction="halide to nitrile", show=False)["found"]


@pytest.mark.parametrize("feed", [
    "C=COS(C)(=O)=O", "CC(C)(C)OS(C)(=O)=O", "CC(C)(C)COS(C)(=O)=O",
    "C1CC1OS(C)(=O)=O", "C1CC2CCC1C2OS(C)(=O)=O", "COC(OS(C)(=O)=O)C",
    "CCOS(=O)(=O)O", "O=CCCOS(C)(=O)=O", "CCOS(C)(=O)=O.C",
])
def test_unsupported_substitution_sites(feed):
    assert not octk.reaction_outcomes(feed, DISPLACE, "[C-]#N")["outcomes"]


@pytest.mark.parametrize("feed", ["C#N", "CC#N", "[Li+].[C-]#N", "[C-]#N.C"])
def test_donor_identity_is_not_implicit(feed):
    assert not octk.reaction_outcomes("CCOS(C)(=O)=O", DISPLACE, feed)["outcomes"]


def test_terminal_vinyl_carbons_leave_together_and_oxygen_stays_on_alcohol():
    result = octk.reaction_outcomes("[13CH2]=[13CH][18O]C[C@H](F)C", CLEAVE, explain=True)
    assert result["outcomes"] == [group("[13CH3][13CH]=O", "[18OH]C[C@H](F)C")]
    row, = result["ranked_outcomes"]
    assert sum(ref is None for part in row["why"]["changes"]["product_origins"]
               for ref in part) == 1


@pytest.mark.parametrize("feed", [
    "C=CCOCC", "CC=COCC", "C=COC(=O)C", "C=COCCOC=C", "C=COC(OC)C", "C=COCC(=O)Cl",
])
def test_vinyl_ether_scope(feed):
    assert not octk.reaction_outcomes(feed, CLEAVE)["outcomes"]
