"""Transferable donor, competition, stereo and route-order contracts."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _transfer466 as t
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("entry", list(t._families()), ids=lambda entry: entry[0])
def test_exact_reversible_transfers(entry):
    name, _, _, _, feeds, expected = entry
    result = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    row, = result["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, expected))
    origins = row["why"]["changes"]["product_origins"]
    molecules = [Chem.MolFromSmiles(s) for s in feeds]
    assert Counter(ref for group in origins for ref in group) == Counter(
        (i, a.GetIdx()) for i, mol in enumerate(molecules) for a in mol.GetAtoms())
    for smiles, refs in zip(row["products"], origins, strict=True):
        for a, (slot, index) in zip(Chem.MolFromSmiles(smiles).GetAtoms(), refs, strict=True):
            assert a.GetAtomicNum() == molecules[slot].GetAtomWithIdx(index).GetAtomicNum()
    assert any(cut["forward_reaction"] == name and
               Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(expected[0], return_details=True))


@pytest.mark.parametrize("name,halide", [(t._NITRILE, "CCCI"), ("nitrile alpha alkylation", "CCCBr")])
def test_planar_nitrile_anion_only_loses_local_tag(name, halide):
    for parity in ("@", "@@"):
        mol = Chem.MolFromSmiles(f"C[C@@H](F)C[C{parity}H](CC)C#N")
        for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
            group, = octk.reaction_outcomes(feed, name, halide)["outcomes"]
            assert Chem.CanonSmiles("C[C@@H](F)CC(CC)(CCC)C#N") in group


@pytest.mark.parametrize("name,first,second", [
    (t._NITRILE, "CCC#N", "CC(I)C"), (t._NITRILE, "N#CCCO", "CI"),
    (t._NITRILE, "CCC#N", "CC(C)(C)CI"), (t._NITRILE, "CCC#N", "COCI"),
    (t._CYANO, "CC(=O)C", "CC(C)(O)C#N"), (t._CYANO, "CC=O", "CCC(O)C#N"),
    (t._AZINES[0], "Fc1cccnc1", "CCN"), (t._AZINES[1], "Brc1ccccc1", "CN"),
    (t._AZINES[2], "CSc1ncccc1", "CCN"), (t._AZINES[3], "Clc1ncccc1", "CC(=O)N"),
    (t._PHOSGENE, "CCNCC", "O=C(Cl)Cl"), (t._PHOSGENE, "NCCO", "O=C(Cl)Cl"),
    (t._UREA, "CCN=C=O", "CN(C)CCO"), (t._UREA, "CCN=C=O", "CNCCCO"),
])
def test_near_misses(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]


def test_activated_sites_compete_across_halides():
    step = _step(("Fc1cccc(Br)n1", "CCN"), t._AZINES[0], "CCNc1cccc(Br)n1", "")
    assert step["selectivity"] == "unranked"
    assert ("Br", "CCNc1cccc(F)n1") in step["other_products"]


def test_o_capture_is_not_a_selective_route():
    feeds = ("CCN=C=O", "CNCCO")
    step = _step(feeds, t._UREA, "CCNC(=O)N(C)CCO", "")
    assert ("CCNC(=O)OCCNC",) in step["other_products"]
    assert not _step(feeds, t._CARBAMATE, "CCNC(=O)OCCNC", "")


@pytest.mark.parametrize("name,goal", [
    (t._UREA, "CC[15NH][13C](=O)[15N](C)CC[18OH]"),
    (t._CARBAMATE, "CC[15NH][13C](=O)[18O]CC[15NH]C"),
])
def test_isotope_brackets_do_not_lock_proton_counts(name, goal):
    inputs = ["CC[15N]=[13C]=O", "C[15NH]CC[18OH]"]
    assert (Chem.CanonSmiles(goal),) in octk.reaction_outcomes(inputs[0], name, inputs[1])["outcomes"]
    assert any(c["forward_reaction"] == name and set(c["precursors"]) == set(map(Chem.CanonSmiles, inputs))
               for c in octk.retrosynthesis(goal, return_details=True))


def plan(goal, feeds):
    return octk.plan_retrosynthesis(goal, feeds, max_steps=3, max_nodes=30, forward_depth=1,
                                    strict_stereo=True, carbon_stock=True, first_match=True, show=False)


def test_acyl_halide_is_installed_last():
    target = "CCN(CC)CCC(=O)Cl"
    assert not _step(("CCNCCC(=O)Cl", "CC=O"), "secondary amine reductive amination", target, "")
    steps = plan(target, ["CCNCCC(=O)OCC", "CC=O", "O=S(Cl)Cl"])["steps"]
    assert steps.reaction.tolist().index("secondary amine reductive amination") < 2
    assert steps.iloc[-1].reaction in ("acid chloride formation", "carboxylic acid activation with thionyl chloride")


def test_cyanohydrin_keeps_donor_distinct():
    donor = "CC(C)([18OH])[13C]#[15N]"
    goal = "CC[C@H](F)C(O)[13C]#[15N]"
    feed = "CC[C@H](F)C=O"
    step, = plan(goal, [feed, donor])["steps"].itertuples()
    assert step.coproducts == ("CC(C)=[18O]",)
    assert sum(ref[1] == Chem.CanonSmiles(donor) for ref in step.route_origins.values()) == 1
    assert not plan(goal, [feed, "CC(C)(O)C#N"])["found"]


def test_boc_transfer_after_debenzylation():
    goal, start = "CC(C)(C)OC(=O)N1CCCC1", "c1ccccc1CN1CCCC1"
    assert plan(goal, [start, "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"])["steps"].reaction.tolist() == [
        "N-benzyl amine deprotection", "explicit Boc2O amine protection"]
    assert not plan(goal, [start])["found"]
