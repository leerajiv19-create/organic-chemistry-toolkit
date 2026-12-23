"""Separate nucleophilic activation from electrophilic ring substitution."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


ALKOXY = "activated aryl fluoride substitution with an alcohol"
HYDRAZINE = "chloroazine substitution with hydrazine"


@pytest.mark.parametrize("acceptor", ["C#N", "C(=O)OC", "C(=O)C", "S(=O)(=O)C", "[N+](=O)[O-]"])
@pytest.mark.parametrize("hand", ["@", "@@"])
def test_only_activated_fluoride_replaced_with_intact_labelled_alcohol(acceptor, hand):
    substrate = Chem.MolFromSmiles(f"Fc1ccc({acceptor})cc1F")
    feed = f"C[C{hand}H]([18OH])[13CH2]C"
    expected = Chem.CanonSmiles(f"C[C{hand}H]([18O]c1ccc({acceptor})cc1F)[13CH2]C")
    for mol in (substrate, Chem.RenumberAtoms(substrate, list(reversed(range(substrate.GetNumAtoms()))))):
        report = octk.reaction_outcomes(mol, ALKOXY, feed, explain=True)
        assert report["outcomes"] == [(expected,)]
        assert not report["major_outcomes"]
        row, = report["ranked_outcomes"]
        refs, = row["why"]["changes"]["product_origins"]
        assert sorted(i for partner, i in refs if partner == 1) == list(range(5))


@pytest.mark.parametrize("substrate", [
    "Fc1ccccc1", "Fc1cccnc1", "N#Cc1cccc(F)c1", "N#CCc1ccc(F)cc1",
    "O=C([O-])c1ccc(F)cc1", "O=C(O)c1ccc(F)cc1", "NC(=O)c1ccc(F)cc1",
    "NS(=O)(=O)c1ccc(F)cc1", "COC(=O)c1ccc(Cl)cc1",
])
def test_no_activation_through_methylene_meta_or_wrong_group(substrate):
    assert not octk.reaction_outcomes(substrate, ALKOXY, "CO")["outcomes"]
    assert not octk.reaction_outcomes(substrate, "SNAr methoxylation")["outcomes"]


@pytest.mark.parametrize("feed", ["CO.C", "O", "C[O-]", "Oc1ccccc1", "OCCO", "NCCO", "CC(C)(C)O"])
def test_neutral_alcohol_slot_does_not_consume_mixtures_or_other_nucleophiles(feed):
    assert not octk.reaction_outcomes("Fc1ccncc1", ALKOXY, feed)["outcomes"]


def test_two_activated_fluorides_are_unranked_and_stock_must_supply_alcohol():
    aryl = "N#Cc1ccc(F)cc1F"
    alcohol = "[13CH3][18OH]"
    result = octk.reaction_outcomes(aryl, ALKOXY, alcohol)
    expected = {Chem.CanonSmiles(s) for s in (
        "N#Cc1ccc([18O][13CH3])cc1F", "N#Cc1ccc(F)cc1[18O][13CH3]")}
    assert set(result["outcomes"]) == {(s,) for s in expected}
    assert not result["major_outcomes"]
    for target in expected:
        options = dict(max_steps=1, forward_depth=0, stock_only=True, carbon_stock=True,
                       final_reaction=ALKOXY, show=False)
        step, = octk.plan_retrosynthesis(target, [aryl, alcohol], **options)["steps"].itertuples()
        assert step.alternatives == 1 and step.forward_product == target
        assert not octk.plan_retrosynthesis(target, [aryl, "CO"], **options)["found"]


def test_hydrazine_both_nitrogen_orientations_and_no_wrong_donor():
    aryl = "Clc1ccncc1"
    result = octk.reaction_outcomes(aryl, HYDRAZINE, "N[15NH2]")
    assert set(result["outcomes"]) == {("N[15NH]c1ccncc1",), ("[15NH2]Nc1ccncc1",)}
    assert not result["major_outcomes"]
    for wrong in ("N", "CNN", "NN.C", "N[NH3+]"):
        assert not octk.reaction_outcomes(aryl, HYDRAZINE, wrong)["outcomes"]
    for wrong in ("Clc1cccnc1", "Clc1ccc(C=O)nc1", "COC(=O)c1ccnc(Cl)c1"):
        assert not octk.reaction_outcomes(wrong, HYDRAZINE, "NN")["outcomes"]


@pytest.mark.parametrize("reaction", ["aromatic iodination", "aromatic nitration",
                                      "aromatic bromination", "aromatic chlorination"])
def test_generic_electrophilic_substitution_is_ring_local(reaction):
    assert not octk.reaction_outcomes("Clc1ccncc1", reaction)["outcomes"]
    assert not octk.reaction_outcomes("NNc1ccncc1", reaction)["outcomes"]
    assert octk.reaction_outcomes("COc1ccncc1", reaction)["outcomes"]
    result = octk.reaction_outcomes("c1ccc(-c2ccncc2)cc1", reaction)
    assert len(result["outcomes"]) == 3
    pyridine = Chem.MolFromSmarts("c1[cH][cH]n[cH][cH]1")
    assert all(Chem.MolFromSmiles(s).HasSubstructMatch(pyridine) for s, in result["outcomes"])


@pytest.mark.parametrize("last", ["LiAlH4 ester reduction", "aryl methyl ether cleavage"])
def test_actual_ester_can_be_reduced_before_or_after_cleavage(last):
    target = "OCc1ccc(O)cc1"
    ester = "[13CH3]COC(=O)c1ccc(OC)cc1"
    options = dict(max_steps=2, forward_depth=0, stock_only=True, carbon_stock=True,
                   final_reaction=last, show=False)
    plan = octk.plan_retrosynthesis(target, [ester], **options)
    first, second = plan["steps"].itertuples()
    assert second.reaction == last and second.forward_product == Chem.CanonSmiles(target)
    reduction = next(s for s in (first, second) if s.reaction == "LiAlH4 ester reduction")
    assert reduction.coproducts == (Chem.CanonSmiles("[13CH3]CO"),)
    assert {ref[1] for ref in second.route_origins.values()} == {Chem.CanonSmiles(ester)}
    assert not octk.plan_retrosynthesis(target, ["CCOC(=O)c1cc(OC)ccc1"], **options)["found"]
