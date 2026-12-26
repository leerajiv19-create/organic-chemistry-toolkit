"""Exact donor identity, atom provenance and competition in two-step assemblies."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._acyl_discovery import _AMMONOLYSIS
from organic_chemistry_toolkit._nitrogen_assembly import _ENAMINONE, _PYRIMIDINE, _UREA


def plan(target, stock, depth=2, trace=True, **options):
    return octk.plan_retrosynthesis(target, stock, carbon_stock=trace, max_steps=depth,
                                    max_nodes=30, first_match=True, stock_only=True,
                                    review_competition=True, show=False, **options)


def atoms(*smiles):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in smiles
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def test_both_alkene_geometries_converge_with_balanced_coproducts():
    ketone = "CC(=[18O])c1ccccc1"
    donor = "CO[13CH](OC)N(C)C"
    report = octk.reaction_outcomes(ketone, _ENAMINONE, donor)
    groups = report["product_outcomes"]
    assert not report["major_outcomes"]
    assert set(groups) == {(f"CN(C)/[13CH]=C{slash}C(=[18O])c1ccccc1", "CO", "CO")
                           for slash in ("/", "\\")}
    assert sum(r["replay_only"] for r in report["ranked_outcomes"]) == 1
    guanidine = "N=[13C](N)N"
    for group in groups:
        assert atoms(*group) == atoms(ketone, donor)
        result, = octk.reaction_outcomes(group[0], _PYRIMIDINE, guanidine)["outcomes"]
        assert result == ("CNC", "N[13c]1n[13cH]cc(-c2ccccc2)n1", "[18OH2]")
        assert atoms(*result) == atoms(group[0], guanidine)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_urea_uses_isocyanate_carbon_and_preserves_remote_configuration(tag):
    amine = "Nc1ccccc1"
    donor = f"C[C{tag}H](F)C[15N]=[13C]=O"
    expected = Chem.CanonSmiles(f"C[C{tag}H](F)C[15NH][13C](=O)Nc1ccccc1")
    mol = Chem.MolFromSmiles(donor)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert octk.reaction_outcomes(amine, _UREA, feed)["outcomes"] == [(expected,)]
    assert atoms(expected) == atoms(amine, donor)
    assert any(r["forward_reaction"] == _UREA and r["forward_status"] == "exact_match"
               and set(r["precursors"]) == {amine, Chem.CanonSmiles(donor)}
               for r in octk.retrosynthesis(expected, return_details=True))
    # A forward index could hide a broken inverse. Make the planner
    # recover the labelled donor in reverse and check the exact inventory.
    opposite = donor.replace(tag, "@@" if tag == "@" else "@")
    for feed in (donor, opposite, donor.replace("[15N]", "N")):
        r = plan(expected, [amine, feed], depth=1, forward_depth=0)
        assert bool(r["found"]) == (feed == donor)


@pytest.mark.parametrize("reaction,first,second", [
    (_UREA, "Nc1ccc(O)cc1", "CCN=C=O"),
    (_UREA, "Nc1ccc(N)cc1", "CCN=C=O"),
    (_UREA, "Nc1ccccc1", "O=C=NCCN=C=O"),
    (_UREA, "Nc1ccccc1", "NCCN=C=O"),
    (_UREA, "Nc1ccccc1", "CCN=C=S"),
    (_UREA, "Nc1ccccc1", "CCN=C=O.O"),
    (_UREA, "CCN", "O=C=Nc1ccccc1"),
    (_AMMONOLYSIS, "COC(=O)c1ccc(N)cc1", "N"),
    (_AMMONOLYSIS, "COC(=O)c1ccc(NC(=O)N)cc1", "N"),
    (_AMMONOLYSIS, "COC(=O)c1cc(C=O)cc(NC(=O)NCC)c1", "N"),
    (_ENAMINONE, "CC(=O)c1ccccc1", "CN(C)C=O"),
    (_ENAMINONE, "CC(=O)c1ccccc1", "COC(OC)N(C)C.O"),
    (_ENAMINONE, "CC(=O)c1ccc(C(C)=O)cc1", "COC(OC)N(C)C"),
    (_ENAMINONE, "CCC(=O)c1ccccc1", "COC(OC)N(C)C"),
    (_ENAMINONE, "CC(=O)c1ccc(N)cc1", "COC(OC)N(C)C"),
    (_PYRIMIDINE, "CN(C)C=CC(=O)c1ccccc1", "NC(=O)N"),
    (_PYRIMIDINE, "CN(C)C=CC(=O)c1ccccc1", "CN=C(N)N"),
    (_PYRIMIDINE, "CN(C)C=CC(=O)c1ccc(Cl)nc1", "N=C(N)N"),
])
def test_wrong_partner_or_competing_site(reaction, first, second):
    assert not octk.reaction_outcomes(first, reaction, second)["outcomes"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_complete_two_step_carbon_origins(mode):
    feeds = ["CC(=O)c1ccccc1", "COC(OC)N(C)C", "N=C(N)N"]
    target = "Nc1nc(-c2ccccc2)ccn1"
    first, last = plan(target, feeds, search=mode)["steps"].itertuples()
    assert (first.reaction, last.reaction) == (_ENAMINONE, _PYRIMIDINE)
    assert first.coproducts == ("CO", "CO") and last.coproducts == ("CNC", "O")
    assert first.alternatives == 2 and first.selectivity == "unranked"
    assert Counter(v[1] for v in last.route_origins.values()) == {feeds[0]: 8, feeds[1]: 1, feeds[2]: 1}
    assert not plan(target, feeds, depth=1, search=mode)["found"]


@pytest.mark.parametrize("arm,alcohol", [("C", "CO"), ("CC", "CCO")])
def test_ammonia_on_prepared_urea_does_not_require_hydrolysis(arm, alcohol):
    ester = Chem.CanonSmiles(arm + "OC(=O)c1ccc(N)cc1")
    stock = [ester, "CCN=C=O", "N"]
    target = "CCNC(=O)Nc1ccc(C(N)=O)cc1"
    first, last = plan(target, stock, exclude=["ester hydrolysis"])["steps"].itertuples()
    assert (first.reaction, last.reaction) == (_UREA, _AMMONOLYSIS)
    assert last.inputs == (first.product, "N") and last.coproducts == (alcohol,)
    assert Counter(v[1] for v in last.route_origins.values()) == {ester: 7, stock[1]: 3}
    labelled = target.replace("C(N)=O", "C([15NH2])=O")
    opts = dict(depth=1, forward_depth=0, final_reaction=_AMMONOLYSIS)
    assert plan(labelled, [first.product, "[15NH3]"], **opts)["found"]
    assert not plan(labelled, [first.product, "N"], **opts)["found"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("partner", ["CCl", "CBr", "CI"])
def test_methyl_source_is_explicit_even_without_carbon_gate(partner, mode):
    stock = ["Oc1ccccc1", partner]
    route = plan("COc1ccccc1", stock, depth=1, trace=False, search=mode)
    step, = route["steps"].itertuples()
    assert step.inputs == tuple(stock) and step.reaction == "phenol Williamson synthesis"
    assert route["routes"].iloc[0].outside_stock == 0


def test_generic_methylation_fallback_cannot_supply_a_traced_carbon():
    stock = ["Oc1ccccc1", "CI"]
    opts = dict(depth=1, exclude=["phenol Williamson synthesis"])
    step, = plan("COc1ccccc1", stock, trace=False, **opts)["steps"].itertuples()
    assert step.reaction == "phenol methylation"
    assert not plan("COc1ccccc1", stock, **opts)["found"]
