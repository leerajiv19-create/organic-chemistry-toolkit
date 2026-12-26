"""Independent transfer cases for C4 retention and removal of an alkyne mask."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


RING = "C4-substituted pyrazole formation from a 1,3-diketone"
RELEASE = "terminal alkyne retro-Favorskii deprotection"


def plan(target, stock, steps, **kwargs):
    return octk.plan_retrosynthesis(target, stock, max_steps=steps, max_nodes=30, forward_depth=1,
                                    carbon_stock=True, strict_stereo=True, first_match=True,
                                    show=False, **kwargs)


def test_c4_loses_local_hand_but_not_the_side_chain_or_oxygen_labels():
    side = "C[C@H](F)C"
    expected = {tuple(sorted((Chem.CanonSmiles(f"Cc1[13c]({side})c(CC){end}"), "[18OH2]", "O")))
                for end in ("n[nH]1", "[nH]n1")}
    for hand in ("@", "@@"):
        substrate = f"CC(=[18O])[13C{hand}H]({side})C(=O)CC"
        report = octk.reaction_outcomes(substrate, RING, "NN", explain=True)
        assert set(report["outcomes"]) == expected
        assert not report["major_outcomes"] and not report["invalid_outcomes"]
        for row in report["ranked_outcomes"]:
            refs = row["why"]["changes"]["product_origins"]
            assert sorted(r for group in refs for r in group) == [
                (slot, i) for slot, s in enumerate((substrate, "NN"))
                for i in range(Chem.MolFromSmiles(s).GetNumAtoms())]


@pytest.mark.parametrize("source", ["CC(=O)C(C)(C)C(C)=O", "CC(=O)C(F)C(C)=O",
                                    "CC(=O)C(CCBr)C(C)=O", "CC(=O)C(C(=O)OC)C(C)=O"])
def test_c4_rejects_wrong_center_and_competing_sites(source):
    assert not octk.reaction_outcomes(source, RING, "NN")["outcomes"]


def test_c4_requires_exact_hydrazine_and_traces_stock_substituent():
    source = "CCC(=O)C(c1ccccc1)C(=O)CC"
    target = "CCc1c(-c2ccccc2)c(CC)n[nH]1"
    result = plan(target, [source, "NN"], 1)
    step, = result["steps"].itertuples()
    assert step.reaction == RING and list(step.coproducts) == ["O", "O"]
    assert all(ref[1] == Chem.CanonSmiles(source) for ref in step.route_origins.values())
    for wrong in ("NN.C", "CNN", "NN(C)C"):
        assert not octk.reaction_outcomes(source, RING, wrong)["outcomes"]


def test_acetone_and_terminal_end_have_distinct_labelled_origins():
    source = "C[13C](C)([18OH])[13C]#CC[C@@H](F)C"
    target = Chem.CanonSmiles("[13CH]#CC[C@@H](F)C")
    report = octk.reaction_outcomes(source, RELEASE, explain=True)
    assert report["outcomes"] == [tuple(sorted((target, "C[13C](C)=[18O]")))]
    step, = plan(target, [source], 1)["steps"].itertuples()
    assert step.reaction == RELEASE and len(step.route_origins) == 5
    assert not plan(target, [source], 1, protection=False)["found"]


@pytest.mark.parametrize("wrong", ["CC(O)C#Cc1ccccc1", "CCC(C)(O)C#CC", "CC(C)(OC)C#CC",
                                   "CC(C)(O)C#CCC(=O)OC", "CC(C)(O)C#CC.C"])
def test_alkyne_release_requires_intact_mask_without_competitors(wrong):
    assert not octk.reaction_outcomes(wrong, RELEASE)["outcomes"]


@pytest.mark.parametrize("aryl", ["c1ccccc1", "c1ccc(C)cc1", "c1cccc(F)c1"])
def test_alkyne_bridge_requires_all_operations_and_does_not_invent_hand(aryl):
    stock = ["C#CC(C)(C)O", "Br" + aryl, "CCC=O"]
    target = "CCC(O)CC" + aryl
    result = plan(target, stock, 4)
    assert result["steps"]["reaction"].tolist() == [
        "Sonogashira coupling", RELEASE, "acetylide carbonyl addition", "alkyne complete hydrogenation"]
    assert not plan(target, stock, 3)["found"]
    assert not plan(target, stock, 4, exclude=[RELEASE])["found"]
    assert not plan("CC[C@H](O)CC" + aryl, stock, 4)["found"]
