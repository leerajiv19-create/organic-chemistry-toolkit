"""Explicit partners: off-panel chemistry, provenance and competing sites."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partner_capture as pc


def atoms(group):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge()) for smiles in group
                   for a in Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms())


def plan(target, feeds, **options):
    return octk.plan_retrosynthesis(target, feeds, max_steps=1, forward_depth=0, first_match=True,
                                    carbon_stock=True, stock_only=True, strict_stereo=True,
                                    review_competition=True, show=False, **options)


@pytest.mark.parametrize("name,a,b,goal", [
    ("dialkyl urea formation", "CCCN", "CCN=C=O", "CCCNC(=O)NCC"),
    ("diaryl urea formation", "Nc1ccc(F)cc1", "O=C=Nc1cccc(C)c1", "Fc1ccc(NC(=O)Nc2cccc(C)c2)cc1"),
    ("secondary aliphatic amine addition to aryl isocyanate", "C1CCNC1", "O=C=Nc1ccccc1",
     "O=C(Nc1ccccc1)N1CCCC1"),
    ("dialkyl thiourea formation", "CCN", "CCCN=C=S", "CCNC(=S)NCCC"),
    ("diaryl thiourea formation", "Nc1ccccc1", "S=C=Nc1ccc(Cl)cc1", "S=C(Nc1ccccc1)Nc1ccc(Cl)cc1"),
    ("aryl amine addition to alkyl isothiocyanate", "Nc1ccccc1", "CCCN=C=S", "CCCNC(=S)Nc1ccccc1"),
    ("secondary aliphatic amine addition to isothiocyanate", "CNC", "S=C=Nc1ccccc1", "CN(C)C(=S)Nc1ccccc1"),
    ("primary amine addition to acyl isothiocyanate", "CCCN", "CCC(=O)N=C=S", "CCCNC(=S)NC(=O)CC"),
    (pc._LACTAM, "CNCCC1CCC(=O)N1", "CN=C=O", "CNC(=O)N(C)CCC1CCC(=O)N1"),
    (pc._ACTIVE, "CCC(=O)Oc1ccc([N+](=O)[O-])cc1", "CN", "CCC(=O)NC"),
    (pc._PHOSPHONATE, "COC(=O)c1ccc(F)cc1", "COP(C)(=O)OC", "COP(=O)(CC(=O)c1ccc(F)cc1)OC"),
])
def test_reverse_replay_traces_every_carbon(name, a, b, goal):
    step, = plan(goal, [b, a])["steps"].itertuples()
    assert step.reaction == name and step.check == "exact_match"
    assert step.inputs == tuple(map(Chem.CanonSmiles, (a, b)))
    assert step.product == Chem.CanonSmiles(goal)
    assert atoms(step.inputs) == atoms([step.product, *step.coproducts])
    assert {ref[1] for ref in step.route_origins.values()} == set(step.inputs)
    assert not plan(goal, [a])["found"]
    assert not plan(goal, [a, b], exclude=[name])["found"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_labelled_urea_keeps_remote_stereo_and_donor_identity(tag):
    amine = f"C[C{tag}H](N)CC"
    donor = "CC[15N]=[13C]=[18O]"
    expected = Chem.CanonSmiles(f"C[C{tag}H](N[13C](=[18O])[15NH]CC)CC")
    result = octk.reaction_outcomes(amine, "dialkyl urea formation", donor)
    assert result["outcomes"] == [(expected,)] and not result["major_outcomes"]
    assert plan(expected, [amine, donor])["found"]
    assert not plan(expected, [amine, "CCN=C=O"])["found"]
    other = "@@" if tag == "@" else "@"
    assert not plan(expected, [amine.replace(tag, other), donor])["found"]


@pytest.mark.parametrize("name,a,b,expected", [
    ("primary amine addition to acyl isothiocyanate", "C[15NH2]", "CC(=O)N=[13C]=[34S]",
     ("C[15NH][13C](=[34S])NC(C)=O",)),
    (pc._ACTIVE, "CC(=O)[18O]c1ccc([N+](=O)[O-])cc1", "C[15NH2]",
     ("C[15NH]C(C)=O", "O=[N+]([O-])c1ccc([18OH])cc1")),
    (pc._PHOSPHONATE, "[13CH3][18O]C(=O)c1ccccc1", "COP([13CH3])(=O)OC",
     ("COP(=O)([13CH2]C(=O)c1ccccc1)OC", "[13CH3][18OH]")),
])
def test_balance_includes_leaving_groups(name, a, b, expected):
    assert atoms([a, b]) == atoms(expected)
    mol = Chem.MolFromSmiles(a)
    for feed in (mol, Chem.RenumberAtoms(mol, list(range(mol.GetNumAtoms()))[::-1])):
        result = octk.reaction_outcomes(feed, name, b)
        assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, expected)))]
        assert not result["major_outcomes"]


@pytest.mark.parametrize("amine", [
    "NCCO", "NCCS", "NCCN", "CC[NH3+]", "CN(C)C", "CCN.O", "CC(=O)N", "NCCBr", "NCC=O",
])
def test_no_hidden_neutralization_or_unique_site_claim(amine):
    assert not octk.reaction_outcomes(amine, "dialkyl urea formation", "CCN=C=O")["outcomes"]


@pytest.mark.parametrize("a,b", [
    ("O=C1NCCC1", "CN=C=O"), ("CN(C)CCC1CCC(=O)N1", "CN=C=O"),
    ("CNCCC1CCC(=O)N1", "CN=C=S"), ("CNCCC1CCC(=O)N1", "O=C=NCCN=C=O"),
    ("CNCCC1CCC(=O)N1", "NCCN=C=O"), ("CNC.O=C1NCCC1", "CN=C=O"),
    ("CNCCC1NC(=O)CC1=O", "CN=C=O"), ("CNCC(N)C1CCC(=O)N1", "CN=C=O"),
])
def test_lactam_must_be_an_intact_spectator(a, b):
    assert not octk.reaction_outcomes(a, pc._LACTAM, b)["outcomes"]


@pytest.mark.parametrize("ester,amine", [
    ("CC(=O)Oc1ccccc1", "CN"), ("CC(=O)Oc1ccccc1[N+](=O)[O-]", "CN"),
    ("CC(=O)Oc1ccc([N+](=O)[O-])cc1", "NCCO"),
    ("CC(=O)Oc1ccc([N+](=O)[O-])cc1", "C[NH3+]"),
    ("NCC(=O)Oc1ccc([N+](=O)[O-])cc1", "CN"),
])
def test_activated_ester_role_and_competition(ester, amine):
    assert not octk.reaction_outcomes(ester, pc._ACTIVE, amine)["outcomes"]


@pytest.mark.parametrize("ester,donor", [
    ("CCOC(=O)C", "COP(C)(=O)OC"), ("COC(=O)C", "COP(CC)(=O)OC"),
    ("COC(=O)C", "CCOP(C)(=O)OCC"), ("COC(=O)C", "COP(=O)(OC)OC"),
    ("COC(=O)[C@H](C)CC", "COP(C)(=O)OC"), ("COC(=O)CC=O", "COP(C)(=O)OC"),
    ("COC(=O)CCO", "COP(C)(=O)OC"), ("COC(=O)CC(=O)OC", "COP(C)(=O)OC"),
])
def test_phosphonate_requires_real_donor_and_compatible_ester(ester, donor):
    assert not octk.reaction_outcomes(ester, pc._PHOSPHONATE, donor)["outcomes"]


@pytest.mark.parametrize("name,amine,donor", [
    ("diaryl urea formation", "Nc1ccc(O)cc1", "O=C=Nc1ccccc1"),
    ("diaryl urea formation", "Nc1ccc(NC)cc1", "O=C=Nc1ccccc1"),
    ("secondary aliphatic amine addition to aryl isocyanate", "CNCCC1C(=O)NC(=O)C1", "O=C=Nc1ccccc1"),
    ("primary amine addition to acyl isothiocyanate", "NCCO", "CC(=O)N=C=S"),
    ("primary amine addition to acyl isothiocyanate", "CCN", "CC(=O)N=C=O"),
    ("secondary aliphatic amine addition to isothiocyanate", "CCNC", "CC(=O)N=C=S"),
    (pc._LACTAM, "CNCCC1C(=O)NC(=O)C1", "CCN=C=O"),
    (pc._ACTIVE, "Oc1ccc(C(=O)Oc2ccc([N+](=O)[O-])cc2)cc1", "CCN"),
])
def test_do_not_waive_other_sites_or_replace_donors(name, amine, donor):
    assert not octk.reaction_outcomes(amine, name, donor)["outcomes"]
