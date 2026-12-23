"""Phase 3.6: check exact inventory, local stereo and competing handles."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._ring_extensions import (
    _AMINOTHIAZOLE, _BROMINATE, _HALO_CLOSURE, _MITS_SECONDARY, _PYRIDINES,
)
from organic_chemistry_toolkit._thp_routes import _PROTECT


def test_diacid_reduction_is_joint_and_intramolecular():
    name = "LiAlH4 diacid reduction"
    feed = "O=[13C](O)CCC(=O)O"
    assert octk.reaction_outcomes(feed, name)["outcomes"] == [(Chem.CanonSmiles("O[13CH2]CCCO"),)]
    assert not octk.reaction_outcomes(feed, "carboxylic acid reduction")["outcomes"]
    for wrong in ("CC(=O)O.CC(=O)O", "CC(=O)O", "O=C(O)C(C#N)CC(=O)O",
                  "O=C(O)CC(C(=O)O)CC(=O)O"):
        assert not octk.reaction_outcomes(wrong, name)["outcomes"]


def plan(target, feeds, steps=2):
    return octk.plan_retrosynthesis(target, feeds, max_steps=steps, max_nodes=30,
                                    forward_depth=0, carbon_stock=True, first_match=True,
                                    strict_stereo=True, stock_only=True, show=False)


@pytest.mark.parametrize("before,after", [("@", "@@"), ("@@", "@"), ("", "")])
def test_remote_stereo_and_secondary_site(before, after):
    donor = "O=C1NC(=O)c2ccccc21"
    mol = Chem.MolFromSmiles(f"F[C@H](C)C[C{before}H]([18OH])C")
    expected = Chem.CanonSmiles(f"F[C@H](C)C[C{after}H](N1C(=O)c2ccccc2C1=O)C")
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert octk.reaction_outcomes(feed, _MITS_SECONDARY, donor)["outcomes"] == [(expected,)]


@pytest.mark.parametrize("halogen", ["Cl", "Br"])
def test_recover_real_haloamide(halogen):
    feed = Chem.CanonSmiles("OCCNC(=O)C" + halogen)
    step, = plan("O=C1COCCN1", [feed], 1)["steps"].itertuples()
    assert step.reaction == _HALO_CLOSURE and step.inputs == (feed,)
    assert list(step.coproducts) == [halogen]


def test_recover_exact_acyl_source_without_forward_index():
    target = "Nc1cc(C2CCCCC2)no1"
    feeds = ["CC#N", "CCOC(=O)C1CCCCC1", "NO"]
    first, last = plan(target, feeds)["steps"].itertuples()
    assert first.inputs == (feeds[1], feeds[0])
    assert list(first.coproducts) == ["CCO"]
    assert last.inputs == (first.product, "NO")
    assert not plan(target, ["CC#N", "CCO[13C](=O)C1CCCCC1", "NO"])["found"]


def test_explicit_bromine_and_thiourea():
    steps = plan("CNc1nc2c(s1)C(=O)CCC2", ["CNC(N)=S", "BrBr", "O=C1CCCC(=O)C1"])["steps"]
    first, last = steps.itertuples()
    assert first.reaction == _BROMINATE and "BrBr" in first.inputs
    assert last.reaction == _AMINOTHIAZOLE and sorted(last.coproducts) == ["Br", "O"]


@pytest.mark.parametrize("acyl", ["C", "c1ccccc1"])
def test_exchange_mask_before_oxidation(acyl):
    feeds = ["OCCCCOC(=O)" + acyl, "C1=COCCC1"]
    result = octk.plan_retrosynthesis("O=CCCCOC1CCCCO1", feeds, max_steps=3, forward_depth=1,
                                       max_nodes=30, stock_only=True, carbon_stock=True,
                                       first_match=True, show=False)
    first, middle, last = result["steps"].itertuples()
    assert first.reaction == _PROTECT
    assert middle.inputs == (first.product,) and middle.product == Chem.CanonSmiles("OCCCCOC1CCCCO1")
    assert last.inputs == (middle.product,)


@pytest.mark.parametrize("substrate,name,partner,count", [
    ("CCO", _PROTECT, "C1=COCCC1", 2),
    ("Cc1ccccn1", _PYRIDINES[0], None, 2),
    ("Cc1cccnc1", _PYRIDINES[1], None, 2),
    ("Cc1ccncc1", _PYRIDINES[2], None, 1),
    ("CCC(=O)CC(C)=O", _BROMINATE, "BrBr", 2),
])
def test_distinct_faces_only(substrate, name, partner, count):
    r = octk.reaction_outcomes(substrate, name, partner, enumerate_faces=True, explain=True)
    assert len(r["product_outcomes"]) == count
    if count == 2:
        assert not r["major_outcomes"]
        assert all(any("@" in s for s in group) for group in r["product_outcomes"])


@pytest.mark.parametrize("substrate,name,partner", [
    ("C=CC(O)C", _MITS_SECONDARY, "O=C1NC(=O)c2ccccc21"),
    ("ClCCNC(=O)CCl", _HALO_CLOSURE, None),
    ("N#Cc1cccnc1", _PYRIDINES[1], None),
    ("c1ccccc1-c1cccnc1", _PYRIDINES[1], None),
    ("CC(=O)CBr", _AMINOTHIAZOLE, "CNC(=S)NC"),
    ("CC(=O)CC(C)=O", _BROMINATE, "Br"),
    ("CCO", _PROTECT, "C1=COCCC1.C"),
])
def test_reject_competitors_or_wrong_partners(substrate, name, partner):
    assert not octk.reaction_outcomes(substrate, name, partner)["outcomes"]
