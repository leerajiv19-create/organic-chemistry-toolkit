from collections import Counter

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._route_view import _replay
from organic_chemistry_toolkit._scheme_graph import _solve
from organic_chemistry_toolkit._studio_examples import _advanced, _chain
from organic_chemistry_toolkit._studio_view import _review
from organic_chemistry_toolkit.electron_flow import _fragments, generate_mechanism


def _route(step):
    return dict(inputs=(step.substrate, step.partner), reaction=step.template,
                forward_product=step.product, conditions=step.reagent, settings=step.settings)


def test_double_grignard_a3_review_and_replay():
    _, board = _advanced()["Advanced · Double Grignard"]
    (_, path), = _solve(board)["answers"]
    step = path[2]
    assert step.edge == 2
    assert step.product == Chem.CanonSmiles("CC(O[Si](C)(C)C(C)(C)C)CC(O)(C)C")
    review = " ".join(_review(step)).lower()
    assert "tertiary alcohol" in review and "secondary alcohol" not in review
    replay = _replay(_route(step))
    assert replay.count("data:image/png;base64,iVBOR") == 2
    assert "Aqueous workup" in replay and "TBS ether" in replay
    prefix = _replay(_route(path[1]))
    assert prefix.count("data:image/png;base64,iVBOR") == 2
    assert "transient ketone" in prefix and "Aqueous workup protonates" not in prefix
    assert step.substrate in prefix
    assert "No arrow replay" in _replay(dict(_route(path[1]), forward_product=step.product))


def test_double_grignard_inventory_and_arrow_sites():
    _, board = _advanced()["Advanced · Double Grignard"]
    (_, (_, ester, ketone, _)), = _solve(board)["answers"]
    frames = generate_mechanism(ester.substrate, "Grignard", second=ester.partner, show=False)["steps"]
    assert len(frames) == 5 and frames.verified.all()
    assert set(frames.independent_electrons) == {"pass"}
    assert list(frames.mapped_before[1:]) == list(frames.mapped_after[:-1])
    assert frames.charge.tolist() == [2] * 5
    assert frames.electrons.nunique() == 1
    assert frames.transfers.tolist() == [
        [((15, 16), (15, 2)), ((2, 3), 3)],
        [(3, (3, 2)), ((2, 1), 1)],
        [((18, 19), (18, 2)), ((2, 3), 3)],
        [(3, (3, 23)), ((21, 23), 21)],
        [(1, (1, 26)), ((22, 26), 22)],
    ]
    assert [[(a, b) for a, b, _ in arrows] for arrows in frames.drawing_arrows] == [
        [((15, 16), 2), ((2, 3), 3)], [(3, (3, 2)), ((2, 1), 1)],
        [((18, 19), 2), ((2, 3), 3)], [(3, 23), ((21, 23), 21)], [(1, 26), ((22, 26), 22)],
    ]
    for i, expected in [
        (1, [ester.product, "C[O-]", "C[Mg]Br", "[Mg+]Br", "[OH3+]", "[OH3+]"]),
        (4, [ketone.product, "CO", "[Mg+]Br", "[Mg+]Br", "O", "O"]),
    ]:
        assert Counter(_fragments(_ledger_mol(frames.iloc[i].mapped_after))) == Counter(
            map(Chem.CanonSmiles, expected))


@pytest.mark.parametrize("substrate,expected,kind", [
    ("C=O", "CCCO", "primary"),
    ("CC=O", "CCC(O)C", "secondary"),
    ("O=C1CCCCC1", "CCC1(O)CCCCC1", "tertiary"),
])
def test_studio_grignard_class_follows_product(substrate, expected, kind):
    board = _chain(substrate, ("Grignard addition", "?", "CC[Mg]Br"))
    (_, (step,)), = _solve(board)["answers"]
    assert step.product == Chem.CanonSmiles(expected)
    assert f"{kind} alcohol" in _review(step)[-1]


def test_protected_aldehyde_preserves_remote_stereo_and_rejects_false_matches():
    substrate = "O=CC[C@H](C)O[Si](C)(C)C(C)(C)C"
    target = Chem.CanonSmiles("CCC(O)C[C@H](C)O[Si](C)(C)C(C)(C)C")
    step = dict(inputs=(substrate, "Br[Mg]CC"), reaction="Grignard addition",
                conditions="1. RMgX, dry ether/THF; 2. H3O+ workup", forward_product=target)
    assert _replay(step).count("data:image/png;base64,iVBOR") == 2
    faces = generate_mechanism(substrate, "Grignard", second="Br[Mg]CC", enumerate_faces=True, show=False)
    assert set(faces["candidates"].products) == {
        (Chem.CanonSmiles(f"CC[C{face}H](O)C[C@H](C)O[Si](C)(C)C(C)(C)C"),) for face in ("@", "@@")
    }
    assert faces["steps"].groupby("path").size().to_dict() == {1: 2, 2: 2}
    for edits in (
        dict(forward_product=Chem.CanonSmiles("CCC(O)C[C@@H](C)O[Si](C)(C)C(C)(C)C")),
        dict(forward_product=Chem.CanonSmiles("CC[C@H](O)C[C@H](C)O[Si](C)(C)C(C)(C)C")),
        dict(inputs=(substrate, "C[Mg]Br")), dict(inputs=(substrate,)),
        dict(inputs=(substrate, "CC[Mg]Br.C")), dict(conditions="NaBH4"),
        dict(settings={"solvent": "water"}), dict(reaction="ester Grignard acyl substitution"),
    ):
        assert "No arrow replay" in _replay(dict(step, **edits))


@pytest.mark.parametrize("substrate", [
    "CC(=O)CC(C)O[Si](C)(C)C", "CC(=O)CC(C)[Si](C)(C)C(C)(C)C",
    "CC(=O)CC(O)CO[Si](C)(C)C(C)(C)C",
])
def test_protected_replay_does_not_generalize_to_arbitrary_si_or_free_oh(substrate):
    assert generate_mechanism(substrate, "Grignard", second="CC[Mg]Br", show=False)["steps"].empty


def test_ester_replay_tracks_exact_alkoxy_loss_and_reordered_partner():
    step = dict(inputs=("CCOC(=O)c1ccccc1", "Cl[Mg]CC"), reaction="ester Grignard acyl substitution",
                conditions="Formal ketone intermediate only; follow with Grignard addition using the same partner",
                forward_product=Chem.CanonSmiles("CCC(=O)c1ccccc1"))
    assert _replay(step).count("data:image/png;base64,iVBOR") == 2
    assert "No arrow replay" in _replay(dict(step, forward_product="CC(=O)c1ccccc1"))
    assert "No arrow replay" in _replay(dict(step, inputs=("CCOC(=O)c1ccccc1", "C[Mg]Cl")))
