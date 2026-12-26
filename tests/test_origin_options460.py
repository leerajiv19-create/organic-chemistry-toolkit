"""Origins are alternatives for a whole match, not independent atom choices."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._anhydride459 import _BASE, _WATER


@pytest.mark.parametrize("rule,donor", [(_BASE, "[OH-]"), (_WATER, "O")])
def test_reverse_input_order_preserves_both_oxygen_assignments(rule, donor):
    first = set()
    expected = {Chem.CanonSmiles(s) for s in (
        "O=C([17OH])c1cccnc1C(=O)[18OH]", "O=C([18OH])c1cccnc1C(=O)[17OH]")}
    for ring in ("O=C1OC(=O)c2ncccc21", "O=C1OC(=O)c2cccnc21"):
        result = octk.reaction_outcomes(ring, rule, donor, explain=True)
        row, = result["ranked_outcomes"]
        product, = row["products"]
        changes = row["why"]["changes"]
        other, = changes["alternative_product_origins"]
        labels = []
        for refs, in (changes["product_origins"], other):
            mol = Chem.MolFromSmiles(product)
            assert len(set(refs)) == mol.GetNumAtoms()
            mol.GetAtomWithIdx(refs.index((0, 2))).SetIsotope(17)
            mol.GetAtomWithIdx(refs.index((1, 0))).SetIsotope(18)
            labels.append(Chem.MolToSmiles(mol))
        assert set(labels) == expected
        first.add(labels[0])
    assert first == expected


def test_symmetry_keeps_leaving_chloride_paired_with_retained_chloride():
    rule = "carboxylic acid activation with thionyl chloride"
    row, = octk.reaction_outcomes("CC(=O)O", rule, "O=S(Cl)Cl", explain=True)["ranked_outcomes"]
    assert row["products"] == ("CC(=O)Cl", "Cl", "O=S=O")
    trace = row["why"]["changes"]
    other, = trace["alternative_product_origins"]
    assert {(acyl[-1], gas[0]) for acyl, gas, _ in (trace["product_origins"], other)} == {
        ((1, 2), (1, 3)), ((1, 3), (1, 2))}


def test_replay_retains_options_without_extra_routes_or_carbon_credit():
    plan = octk.plan_retrosynthesis(
        "COCc1cnc(C(=O)O)c(C(=O)O)c1", ["CO", "O=C1OC(=O)c2ncc(CCl)cc21", "[OH-]"],
        max_steps=2, max_nodes=30, stock_only=True, strict_stereo=True, carbon_stock=True,
        forward_depth=1, first_match=True, show=False)
    opening, ether = plan["steps"].itertuples()
    assert opening.reaction == _BASE and opening.forward_product in ether.inputs
    first, second = opening.atom_origin_options
    differing = [i for i, (a, b) in enumerate(zip(first, second)) if a != b]
    assert len(differing) == 2
    assert all(Chem.MolFromSmiles(opening.forward_product).GetAtomWithIdx(i).GetSymbol() == "O"
               for i in differing)
    assert all(first[i] == second[i] == origin for i, origin in opening.carbon_origins.items())
    assert len(ether.route_origins) == 9
    # Compose in generation order, without choosing a first witness from the key.
    final, = ether.atom_origin_options
    intermediate = ether.inputs.index(opening.forward_product)
    assignments = []
    for option in (first, second):
        product = Chem.MolFromSmiles(ether.forward_product)
        for atom, (slot, index) in zip(product.GetAtoms(), final, strict=True):
            if atom.GetAtomicNum() != 8:
                continue
            if slot != intermediate:
                atom.SetIsotope(16)
                continue
            feed, source = option[index]
            origin = Chem.MolFromSmiles(opening.inputs[feed]).GetAtomWithIdx(source)
            if origin.GetDegree() in (0, 2):
                atom.SetIsotope({0: 18, 2: 17}[origin.GetDegree()])
        assignments.append(Chem.MolToSmiles(product))
    assert assignments == [Chem.CanonSmiles(s) for s in (
        "C[16O]Cc1cnc(C(=O)[17OH])c(C(=O)[18OH])c1",
        "C[16O]Cc1cnc(C(=O)[18OH])c(C(=O)[17OH])c1")]
