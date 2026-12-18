"""Direct carbonyl replay checks against the supplied practice structures."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._carbonyl_flow import _carbonyl_path
from organic_chemistry_toolkit.electron_flow import _inventory, _transfer
from organic_chemistry_toolkit.prediction import predict_reaction
from organic_chemistry_toolkit.electron_flow import generate_mechanism


@pytest.mark.parametrize("start,paths,events", [
    ("CC(=O)CC(C)=O", 3, 2),  # meso and an enantiomer pair
    ("O=C1CCC(=O)CC1", 2, 2),
    ("O=C1CCC(CC=O)CC1", 2, 2),
    ("COC(=O)CCC(=O)CCC=O", 2, 2),
    ("O=CC[C@H](C)CC(C)=O", 2, 2),
    ("O=CCC(=O)CC(=O)CCC=O", 4, 4),
])
def test_excess_hydride_replay_preserves_every_fragment_and_configuration(start, paths, events):
    result = generate_mechanism(start, "NaBH4 (excess)", show=False, enumerate_faces=True)
    assert len(result["candidates"]) == paths
    assert result["steps"].groupby("path").size().tolist() == [2*events] * paths
    for number, steps in result["steps"].groupby("path"):
        assert steps.independent_electrons.eq("pass").all()
        assert steps.charge.eq(-events).all() and steps.electrons.nunique() == 1
        assert steps.after.tolist()[:-1] == steps.before.tolist()[1:]
        expected, = result["candidates"].iloc[number-1].products
        assert sorted(Chem.CanonSmiles(steps.after.iloc[-1]).split(".")) == sorted(
            [expected] + ["B", "[OH-]"] * events)


def test_single_site_and_complete_reduction_do_not_select_a_face():
    start = "COC(=O)CCC(=O)CCC=O"
    first = predict_reaction(start, "NaBH4", enumerate_faces=True)
    plan = first["carbonyl_selectivity"]
    assert plan["preferred_sites"] == [10] and plan["retained_esters"] == [2]
    assert first["favored"] == ("COC(=O)CCC(=O)CCCO",)
    full = predict_reaction(start, "NaBH4 (excess)", enumerate_faces=True)
    assert full["carbonyl_selectivity"]["preferred_sites"] == [6, 10]
    assert not full["favored_groups"]
    assert {p for p, in full["candidates"].products} == {
        Chem.CanonSmiles(f"COC(=O)CC[C{tag}H](O)CCCO") for tag in ("@", "@@")}
    assert all(check["expected_atom_delta"] == {"H": 4} for check in full["audit"]["independent"])


def test_crowded_aldehyde_or_nonstandard_conditions_do_not_force_a_winner():
    for substrate, options in [("CC(=O)C(C)(C)C=O", {}), ("CC(=O)CCC=O", {"temperature": 70}),
                               ("CC(=O)CCC=O", {"solvent": "DMF"})]:
        r = predict_reaction(substrate, "NaBH4", **options)
        assert len(r["candidates"]) == 2 and not r["favored_groups"]
        assert not r["carbonyl_selectivity"]["preferred_sites"]
    for substrate in ("O=C1OCCC1C(C)=O", "COC(=O)C(=O)C", "CC(=O)CCC(=O)O"):
        assert predict_reaction(substrate, "NaBH4 (excess)")["candidates"].empty


def test_oxygen_identity_and_dicarbonyl_activation_matter():
    anhydride = "O=CCCC(=O)OC(=O)CC(O)C(C)=O"
    assert not predict_reaction(anhydride, "NaBH4")["favored_groups"]
    assert predict_reaction(anhydride, "NaBH4 (excess)")["candidates"].empty
    vicinal = predict_reaction("CC(=O)C(=O)CCC=O", "NaBH4")
    assert len(vicinal["candidates"]) == 3 and not vicinal["favored_groups"]
    assert "Adjacent carbonyls" in vicinal["carbonyl_selectivity"]["reason"]


def test_relative_ring_pair_is_invariant_to_atom_order():
    expected = {Chem.CanonSmiles(f"OCC[C@H]1CC[C{tag}H](O)CC1") for tag in ("@", "@@")}
    for s in ("O=C1CCC(CC=O)CC1", "O=CCC1CCC(=O)CC1"):
        r = generate_mechanism(s, "NaBH4 (excess)", show=False, enumerate_faces=True)
        assert {product for product, in r["candidates"].products} == expected
        assert len(r["steps"]) == 8


@pytest.mark.parametrize("key", ["NaBH4", "NaBH4 (excess)"])
def test_opposite_ester_is_a_ring_reference_not_a_second_hydride_target(key):
    flow = generate_mechanism("COC(=O)C1CCC(=O)CC1", key, show=False, enumerate_faces=True)
    assert flow["steps"].groupby("path").size().tolist() == [2, 2]
    assert {p for p, in flow["candidates"].products} == {
        Chem.CanonSmiles(f"COC(=O)[C@H]1CC[C{tag}H](O)CC1") for tag in ("@", "@@")}
    assert flow["status"] == "unranked"


def _rows(s, key, second=None):
    return list(predict_reaction(s, key, second=second)["candidates"].itertuples())


def _run(s, key, row, second=None):
    steps = _carbonyl_path(Chem.MolFromSmiles(s), key, row,
                           Chem.MolFromSmiles(second) if second else None)
    initial = _inventory(steps[0][1])
    previous = steps[0][1]
    for title, before, moves, after in steps:
        assert title and before is previous
        assert _inventory(after) == initial
        replayed = _transfer(before, moves)
        # Geometry is supplied at bond formation; arrows alone must give the graph.
        assert Chem.MolToSmiles(replayed, False) == Chem.MolToSmiles(after, False)
        previous = after
    return steps


def _fragments(state):
    return sorted(Chem.MolToSmiles(Chem.RemoveHs(state)).split("."))


@pytest.mark.parametrize("s,second,expected", [
    ("O=C1CCC1", "C=C[Mg]Br", "C=CC1(O)CCC1"),
    ("O=C(c1ccccc1)c1ccccc1", "Br[Mg]C#Cc1ccccc1", "OC(C#Cc1ccccc1)(c1ccccc1)c1ccccc1"),
])
def test_grignard_carbon_transfer(s, second, expected):
    row, = _rows(s, "Grignard", second)
    addition, workup = _run(s, "Grignard", row, second)
    source, destination, _ = addition[2][0]
    assert [addition[1].GetAtomWithIdx(i).GetSymbol() for i in source] == ["C", "Mg"]
    assert destination == (source[0], 1)
    assert addition[-1].GetAtomWithIdx(0).GetFormalCharge() == -1
    assert _fragments(workup[-1]) == sorted([expected, "O", "[Mg+][Br]"])


def test_lactone_two_methyl_transfers_before_workup():
    s, key, second = "O=C1OCCCC1", "Grignard", "C[Mg]I"
    row, = _rows(s, key, second)
    first, collapse, second_add, quench, final = _run(s, key, row, second)
    assert first[-1].GetBondBetweenAtoms(1, 2)
    assert not collapse[-1].GetBondBetweenAtoms(1, 2)
    assert collapse[-1].GetBondBetweenAtoms(1, 0).GetBondTypeAsDouble() == 2
    assert all(second_add[-1].GetBondBetweenAtoms(1, i) for i in (7, 10))
    assert [second_add[-1].GetAtomWithIdx(i).GetFormalCharge() for i in (0, 2)] == [-1, -1]
    assert [quench[2][0][0], final[2][0][0]] == [0, 2]
    assert _fragments(final[-1]) == sorted(["CC(C)(O)CCCCO", "O", "O", "[Mg+][I]", "[Mg+][I]"])


def test_glycol_oxygen_origins():
    s, key = "O=C1CC(Br)CCC1", "ethylene glycol/H+"
    row, = _rows(s, key)
    steps = _run(s, key, row)
    assert len(steps) == 7
    product = steps[-1][-1]
    assert all(product.GetBondBetweenAtoms(i, 1) for i in (8, 11))
    assert product.GetAtomWithIdx(0).GetTotalNumHs(includeNeighbors=True) == 2
    assert _fragments(product) == ["BrC1CCCC2(C1)OCCO2", "O", "[OH3+]"]


@pytest.mark.parametrize("s", ["CCCC=O", "O=CCCC"])
def test_enamine_iminium_and_both_geometries(s):
    key, second = "secondary amine/H+", "CNC"
    products = set()
    for row in _rows(s, key, second):
        steps = _run(s, key, row, second)
        assert len(steps) == 6
        _, iminium, moves, final = steps[-1]
        assert iminium.GetAtomWithIdx(6).GetFormalCharge() == 1
        assert len(moves) == 3 and moves[-1][1] == 6
        product, water, acid = _fragments(final)
        assert (water, acid) == ("O", "[OH3+]")
        products.add(product)
    assert products == {"CC/C=C/N(C)C", r"CC/C=C\N(C)C"}


def test_hemiacetal_only_new_stereocenter_varies():
    s, key = "C[C@@H](O)CCCC=O", "TsOH (cat)"
    products = set()
    for row in _rows(s, key):
        activate, closure, final = _run(s, key, row)
        assert closure[-1].GetBondBetweenAtoms(6, 2)
        assert closure[-1].GetAtomWithIdx(6).GetChiralTag() == final[-1].GetAtomWithIdx(6).GetChiralTag()
        assert activate[1].GetAtomWithIdx(1).GetChiralTag() == final[-1].GetAtomWithIdx(1).GetChiralTag()
        product, acid = _fragments(final[-1])
        assert acid == "[OH3+]"
        products.add(product)
    assert products == {"C[C@@H]1CCC[C@H](O)O1", "C[C@@H]1CCC[C@@H](O)O1"}
    with pytest.raises(ValueError, match="stereoisomer"):
        _run(s, key, row._replace(products=("C[C@H]1CCC[C@H](O)O1",)))


@pytest.mark.parametrize("s,second", [
    ("O=C1CCC1", None), ("O=C1CCC1", "C=C[Mg]Br.O"), ("O=C1CCC1", "C=CBr"),
    ("O=C1CC(O)C1", "C=C[Mg]Br"), ("O=C1CC(=O)C1", "C=C[Mg]Br"),
    ("O=C1CCC1", "C#CC[Mg]Br"), ("O=C1CCC1", "[13CH2]=C[Mg]Br"),
])
def test_incompatible_grignard(s, second):
    row, = _rows("O=C1CCC1", "Grignard", "C=C[Mg]Br")
    with pytest.raises(ValueError):
        _run(s, "Grignard", row, second)


def test_reject_wrong_site_or_unspecified_enamine():
    s, key, second = "CCCC=O", "secondary amine/H+", "CNC"
    row = _rows(s, key, second)[0]
    with pytest.raises(ValueError, match="sites"):
        _run(s, key, row._replace(sites={**row.sites, 1: (0, 0)}), second)
    with pytest.raises(ValueError, match="explicit"):
        _run(s, key, row._replace(products=("CCC=CN(C)C",)), second)
