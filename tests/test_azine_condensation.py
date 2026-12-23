"""Net coupling, atom inventory and site-specific activation checks."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


DOEBNER = "Doebner condensation with malonic acid"
PRIMARY = "chloroazine substitution with a primary amine"
SECONDARY = "chloroazine substitution with a secondary amine"
REMOVE = "aryl benzyl ether deprotection"
MALONIC = "O=C(O)CC(=O)O"


def test_geometry_loss_detour_requires_a_reason_to_keep_it():
    options = dict(stock_only=True, carbon_stock=True, max_steps=3, forward_depth=2,
                   max_nodes=60, show=False)
    target, stock = "CCC=CC(=O)O", ["CCC=O", MALONIC]
    direct = octk.plan_retrosynthesis(target, stock, **options)
    assert direct["steps"].reaction.tolist() == [DOEBNER]
    required = "CC/C=C/C(=O)O"
    via = octk.plan_retrosynthesis(target, stock, via=required, **options)
    assert via["found"]
    for _, steps in via["steps"].groupby("route"):
        assert required in steps.forward_product.tolist()
        assert steps.forward_product.iloc[-1] == target


def test_chlorination_and_dehydration_cannot_ignore_competing_sites():
    for source, rx in (("CC(O)CC(=O)O", "acid chloride formation"),
                       ("CC(O)CC(=O)Cl", "alcohol dehydration")):
        result = octk.reaction_outcomes(source, rx, explain=True)
        assert result["blocked_reasons"] and not result["outcomes"]
    assert octk.reaction_outcomes("CC(OC)CC(=O)O", "acid chloride formation")["outcomes"]


def group(*structures):
    return tuple(sorted(Chem.CanonSmiles(s) for s in structures))


@pytest.mark.parametrize("chain", ["C", "c1ccccc1", "C[C@H](F)C", "C[C@@H](F)C"])
def test_doebner_alkene_and_both_carboxyl_ends(chain):
    feeds = (chain + "[13CH]=[18O]", "O=[13C](O)[13CH2]C(=O)O")
    result = octk.reaction_outcomes(feeds[0], DOEBNER, feeds[1], explain=True)
    expected = {
        group(chain + "/[13CH]=[13CH]" + geometry + end, gas, "[18OH2]")
        for geometry in ("/", "\\")
        for end, gas in (("[13C](=O)O", "O=C=O"), ("C(=O)O", "O=[13C]=O"))
    }
    assert set(result["product_outcomes"]) == expected
    assert not result["major_outcomes"]
    assert sum(row["replay_only"] for row in result["ranked_outcomes"]) == 2
    inventory = Counter((i, atom.GetIdx()) for i, s in enumerate(feeds)
                        for atom in Chem.MolFromSmiles(s).GetAtoms())
    for row in result["ranked_outcomes"]:
        origins = row["why"]["changes"]["product_origins"]
        assert Counter(ref for part in origins for ref in part) == inventory


@pytest.mark.parametrize("substrate,donor", [
    ("C=O", MALONIC), ("CC(=O)C", MALONIC), ("O=CC=O", MALONIC), ("NCC=O", MALONIC),
    ("CC=O", "COC(=O)CC(=O)OC"), ("CC=O", "CC(C(=O)O)C(=O)O"), ("CC=O", MALONIC + ".C"),
])
def test_no_implicit_malonate_or_undifferentiated_carbonyl(substrate, donor):
    assert not octk.reaction_outcomes(substrate, DOEBNER, donor)["outcomes"]


@pytest.mark.parametrize("geometry", ["/", "\\"])
def test_alkene_replay_requires_exact_donor_and_preserves_geometry(geometry):
    acid = "CC/C=C" + geometry + "C(=O)O"
    options = dict(max_steps=1, forward_depth=0, carbon_stock=True, review_competition=True, show=False)
    result = octk.plan_retrosynthesis(acid, ["CCC=O", MALONIC], **options)
    step, = result["steps"].itertuples()
    assert step.reaction == DOEBNER and step.forward_product == Chem.CanonSmiles(acid)
    assert step.coproducts == ("O", "O=C=O") and step.alternatives == 1
    assert Counter(ref[1] for ref in step.route_origins.values()) == {"CCC=O": 3, MALONIC: 2}
    assert not octk.plan_retrosynthesis(acid, ["CCC=O", "O=C(O)[13CH2]C(=O)O"], **options)["found"]


@pytest.mark.parametrize("site", ["Clc1ccccn1", "Clc1ccncc1", "Clc1ncccn1"])
@pytest.mark.parametrize("reaction,partner,attached", [
    (PRIMARY, "C[C@H](F)C[15NH2]", "C[C@H](F)C[15NH]"),
    (SECONDARY, "C[15NH]CC", "CC[15N](C)"),
    (SECONDARY, "N1CCOCC1", "C1COCCN1"),
])
def test_ring_activation_and_partner_identity(site, reaction, partner, attached):
    expected = group(attached + site[2:])
    mol = Chem.MolFromSmiles(site)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert octk.reaction_outcomes(substrate, reaction, partner)["outcomes"] == [expected]


@pytest.mark.parametrize("site,partner", [
    ("Clc1cccnc1", "CCN"), ("Clc1ccccc1", "CCN"), ("Fc1ccncc1", "CCN"),
    ("Clc1ccncc1", "CC(=O)N"), ("Clc1ccncc1", "NCCN"), ("Clc1ccncc1", "C[NH3+]"),
    ("Clc1ccncc1", "N"), ("Clc1ccncc1", "CN.C"), ("Clc1ccncc1", "CN(C)C"),
])
def test_no_wrong_site_or_wrong_partner(site, partner):
    for reaction in (PRIMARY, SECONDARY):
        assert not octk.reaction_outcomes(site, reaction, partner)["outcomes"]


def test_two_activated_chlorides_are_alternatives():
    result = octk.reaction_outcomes("Clc1cc(Cl)ncc1", PRIMARY, "CCN")
    assert set(result["outcomes"]) == {group("CCNc1cc(Cl)ncc1"), group("Clc1cc(NCC)ncc1")}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("name,atom", [("chlorination", "Cl"), ("bromination", "Br"), ("iodination", "I")])
def test_ring_site_between_two_nitrogens_not_generic_electrophilic_site(name, atom):
    result = octk.reaction_outcomes("Oc1cncnc1", "aromatic " + name)
    assert result["outcomes"] == [group("Oc1cncnc1" + atom)]


def test_hydrogenolysis_is_not_silent_deletion():
    result = octk.reaction_outcomes("c1ccccc1[18O][13CH2]c1ccccc1", REMOVE)
    assert result["outcomes"] == [group("c1ccccc1[18OH]", "[13CH3]c1ccccc1")]
    for group_ in ("Cl", "Br", "C=C", "N#C", "O=C"):
        assert not octk.reaction_outcomes(group_ + "c1ccc(OCc2ccccc2)cc1", REMOVE)["outcomes"]
