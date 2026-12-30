"""Distinct carbon donors, protected bromination and net ring closures."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _benzylic479 as b, _formyl496 as f, _thp_routes as thp
from organic_chemistry_toolkit.route_planner import _step

DMF = "CN(C)C=O"
KETO = "CCOC(=O)CC(C)=O"
ENAMINE = "CCOC(=O)C(=CN(C)C)C(C)=O"
DIARYL = "CN(C)C=C(c1ccccc1)C(=O)c1ccc(F)cc1"


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def plan(target, feeds, **options):
    settings = dict(stock_only=True, carbon_stock=True, first_match=True,
                    strict_stereo=True, review_competition=True, forward_depth=0,
                    max_steps=1, max_nodes=30, show=False)
    return octk.plan_retrosynthesis(target, feeds, **(settings | options))


def atoms(items):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for item in items for a in Chem.AddHs(Chem.MolFromSmiles(item)).GetAtoms())


@pytest.mark.parametrize("name,left,right,products", [
    (f._DMA, KETO, "CO[13CH](OC)N(C)C", ("CCOC(=O)C(=[13CH]N(C)C)C(C)=O", "CO", "CO")),
    (f._DMA, "CC(=O)[13CH2]C(C)=O", f._DONOR, ("CC(=O)[13C](=CN(C)C)C(C)=O", "CO", "CO")),
    (f._GUAN, "CCOC(=O)C(=CN(C)C)C(C)=[18O]", "N=[13C](N)N1CCCC1",
     ("CCOC(=O)c1cn[13c](N2CCCC2)nc1C", "CNC", "[18OH2]")),
    (f._PYRIDONE, DIARYL, "[15NH2]C(=[18O])CC#N",
     ("N#Cc1cc(-c2ccccc2)c(-c2ccc(F)cc2)[15nH]c1=[18O]", "CNC", "O")),
])
def test_explicit_atoms_and_single_net_connectivity(name, left, right, products):
    report = octk.reaction_outcomes(left, name, right, explain=True)
    assert report["outcomes"] == [group(*products)]
    assert not report["major_outcomes"]
    assert atoms((left, right)) == atoms(products)
    refs = report["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
    assert Counter(ref for fragment in refs for ref in fragment) == Counter(
        (i, j) for i, x in enumerate((left, right)) for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))
    step, = plan(products[0], [left, right], final_reaction=name)["steps"].itertuples()
    assert step.coproducts == group(*products[1:])


@pytest.mark.parametrize("substrate", [
    "CCC(=O)c1ccccc1", "CC(=O)c1ccccc1", "COC(=O)CC(=O)OC", "CC(=O)C(C)C(C)=O",
    "CC(=O)CC(=O)O", "NC(=O)CC(C)=O", "O=C1CC(=O)CCC1", "CC(=O)CC(=O)CCBr",
    "CC(=O)CC(=O)CN", "CC(=O)CC#N",
])
def test_activation_boundaries(substrate):
    assert not octk.reaction_outcomes(substrate, f._DMA, f._DONOR)["outcomes"]


@pytest.mark.parametrize("name,left,wrong", [
    (f._DMA, KETO, DMF), (f._DMA, KETO, "COC(OC)NCC"),
    (f._GUAN, ENAMINE, "N=C(N)N"), (f._GUAN, DIARYL, "N=C(N)N(C)C"),
    (f._PYRIDONE, DIARYL, "NC(=O)CC"), (f._PYRIDONE, ENAMINE, "NC(=O)CC#N"),
    (b._FORMYL[0], "Brc1ccccc1", f._DONOR), (f._BROMINE, "Cc1ccccc1", "Br"),
])
def test_partners_are_not_interchangeable(name, left, wrong):
    assert not octk.reaction_outcomes(left, name, wrong)["outcomes"]


@pytest.mark.parametrize("substrate", [
    "Brc1ccc(N)cc1", "Brc1ccc(NC)cc1", "Brc1ccc(C=O)cc1", "Brc1ccc(N(C)C=O)cc1",
    "Brc1ccc(C=C)cc1", "Brc1ccc(C#C)cc1", "Brc1ccc(CO)cc1", "Brc1ccc(I)cc1",
])
def test_metal_exchange_incompatibilities(substrate):
    assert not octk.reaction_outcomes(substrate, b._FORMYL[0], DMF)["outcomes"]


@pytest.mark.parametrize("x,name", list(zip(("Br", "I"), b._FORMYL)))
def test_formyl_carbon_and_remote_stereo(x, name):
    feed = "C[C@@H](F)CN(C)c1ccc(" + x + ")cc1"
    donor = "C[15N](C)[13CH]=O"
    target = "C[C@@H](F)CN(C)c1ccc([13CH]=O)cc1"
    step, = plan(target, [feed, donor], final_reaction=name)["steps"].itertuples()
    assert step.coproducts == ("C[15NH]C",)
    assert sum(ref[1] == Chem.CanonSmiles(donor) for ref in step.route_origins.values()) == 1
    assert not plan(target.replace("@@", "@"), [feed, donor], final_reaction=name)["found"]
    assert not plan(target, [feed, DMF], final_reaction=name)["found"]


def test_bromination_positions_isotopes_and_free_amine():
    feeds = ["Cc1ccccc1", "[79Br][81Br]"]
    report = octk.reaction_outcomes(feeds[0], f._BROMINE, feeds[1])
    assert len(report["outcomes"]) == 6 and not report["major_outcomes"]
    assert all(atoms(feeds) == atoms(g) for g in report["outcomes"])
    step, = plan("Cc1ccc([79Br])cc1", feeds, final_reaction=f._BROMINE)["steps"].itertuples()
    assert step.coproducts == ("[81BrH]",) and len(step.other_products) == 5
    assert not _step(("CNCc1ccccc1",), "aromatic bromination", "CNCc1ccc(Br)cc1", "check")
    assert not octk.reaction_outcomes("CNCc1ccccc1", f._BROMINE, "BrBr")["outcomes"]


def test_tertiary_aniline_protection_is_conditional():
    assert octk.reaction_outcomes("CN(CCCO)c1ccccc1", thp._PROTECT, "C1=COCCC1")["outcomes"]
    assert not octk.reaction_outcomes("OCCCNc1ccccc1", thp._PROTECT, "C1=COCCC1")["outcomes"]


def test_two_step_carbon_accounting_and_no_invented_geometry():
    donor = "CO[13CH](OC)N(C)C"
    target = "CCOC(=O)c1[13cH]nc(N(C)C)nc1C"
    feeds = [KETO, donor, "N=C(N)N(C)C"]
    first, last = plan(target, feeds, max_steps=2)["steps"].itertuples()
    assert (first.reaction, last.reaction) == (f._DMA, f._GUAN)
    assert first.coproducts == ("CO", "CO") and last.coproducts == ("CNC", "O")
    assert Counter(ref[1] for ref in last.route_origins.values()) == {
        Chem.CanonSmiles(s): n for s, n in zip(feeds, (6, 1, 3))}
    for mark in ("/", "\\"):
        assert not plan("CCOC(=O)/C(=C" + mark + "N(C)C)C(C)=O", [KETO, f._DONOR])["found"]
