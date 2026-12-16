import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


PHOSPHONIUM = "[P+](c1ccccc1)(c1ccccc1)c1ccccc1"
ETHYLIDENE = "C[CH-]" + PHOSPHONIUM


@pytest.mark.parametrize("direction", ["/", "\\"])
def test_existing_geometry_and_canonical_atom_origins(direction):
    substrate = f"CC/C=C{direction}C=O"
    reactants = [Chem.MolFromSmiles(s) for s in (substrate, ETHYLIDENE)]
    report = k.reaction_outcomes(substrate, "Wittig reaction", ETHYLIDENE, explain=True)
    expected = {
        Chem.CanonSmiles(f"CC/C=C{direction}C=C{end}C")
        for end in ("/", "\\", "")
    }
    assert {group[0] for group in report["outcomes"]} == expected
    for row in report["ranked_outcomes"]:
        trace = row["why"]["changes"]
        assert trace["template_sites"] == {1: (0, 4), 2: (0, 5), 3: (1, 2), 4: (1, 1)}
        assert k.check_balance([substrate, ETHYLIDENE], row["products"])["balanced"]
        for smiles, origins in zip(row["products"], trace["product_origins"]):
            product = Chem.MolFromSmiles(smiles)
            assert len(origins) == product.GetNumAtoms()
            for i, (slot, idx) in enumerate(origins):
                source = reactants[slot].GetAtomWithIdx(idx)
                assert product.GetAtomWithIdx(i).GetSymbol() == source.GetSymbol()
            if (0, 4) in origins:
                bond = product.GetBondBetweenAtoms(origins.index((0, 4)), origins.index((1, 1)))
                assert bond.GetBondType() == Chem.BondType.DOUBLE
                old = product.GetBondBetweenAtoms(origins.index((0, 2)), origins.index((0, 3)))
                assert old.GetStereo() == reactants[0].GetBondBetweenAtoms(2, 3).GetStereo()
            else:
                assert product.GetBondBetweenAtoms(origins.index((0, 5)), origins.index((1, 2)))


@pytest.mark.parametrize("prefix", ["O=C[C-](C)", "C[C-](C=O)"])
def test_formyl_over_methyl_no_preference(prefix):
    result = k.predict_reaction("CCC=O", "Wittig", second=prefix + PHOSPHONIUM)
    assert result["favored"] is None and result["status"] == "unranked"
    assert len(result["candidates"]) == 2
    assert {r.stereo[0]: r.products[0] for r in result["candidates"].itertuples()} == {
        "E": Chem.CanonSmiles(r"CC/C=C(\C)C=O"),
        "Z": Chem.CanonSmiles("CC/C=C(/C)C=O"),
    }


@pytest.mark.parametrize("goal", ["CC=CC", "C/C=C/C", r"C/C=C\C"])
def test_exact_forward_target(goal):
    graph = k.plan_synthesis("CC=O", goal, reactions=["Wittig reaction"],
                             reagents=[ETHYLIDENE], max_steps=1, show=False)
    assert graph.graph["path"] == ["CC=O", goal]


def test_guided_replay_preserves_remote_chirality():
    selection = "C[C@H](F)/C=C/C"
    result = k.multistep_synthesis(
        "C[C@H](F)CO", ["primary alcohol to aldehyde", ("Wittig reaction", ETHYLIDENE)],
        select={2: selection}, return_details=True,
    )
    assert result["status"] == "complete"
    assert result["final_smiles"] == Chem.CanonSmiles(selection)


@pytest.mark.parametrize("substrate,prefix", [
    ("CC(C)=O", "C[CH-]"), ("CC=O", "[CH2-]"), ("CC=O", "c1ccccc1[CH-]"),
])
def test_outside_geometry_model(substrate, prefix):
    report = k.predict_reaction(substrate, "Wittig", second=prefix + PHOSPHONIUM)
    assert report["favored"] is None and len(report["candidates"]) == 1
    assert "/" not in report["candidates"].iloc[0].products[0]
