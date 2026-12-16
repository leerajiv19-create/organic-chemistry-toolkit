"""Check the fused-ring rules independently of search ordering and registry setup."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from organic_chemistry_toolkit import reaction_outcomes, retrosynthesis
from organic_chemistry_toolkit._advanced_cuts import (
    _ADVANCED_CUTS,
    _AROMATIZATION,
    _aromatized_product,
)


def _products(rule, substrate, *, aromatize=False):
    reaction = rdChemReactions.ReactionFromSmarts(rule)
    products = set()
    for (product,) in reaction.RunReactants((Chem.MolFromSmiles(substrate),)):
        if aromatize:
            _aromatized_product(product)
        Chem.SanitizeMol(product)
        products.add(Chem.MolToSmiles(product))
    return products


def test_dehydrogenation_erases_only_local_stereo_and_requires_four_hydrogens():
    rule = _AROMATIZATION[1]
    assert _products(rule, "C[C@H](O)c1ccc2c(c1)CCCC2", aromatize=True) == {
        "C[C@H](O)c1ccc2ccccc2c1"
    }
    for tag in ("@", "@@"):
        assert _products(rule, f"CC1CC[C{tag}H](C)c2ccccc21", aromatize=True) == {
            "Cc1ccc(C)c2ccccc12"
        }
    assert not _products(rule, "CC1(C)CCCc2ccccc21", aromatize=True)
    assert not _products(rule, "c1ccc2ccccc2c1", aromatize=True)


def test_fused_arene_cut_retains_both_ring_choices_and_replays():
    aromatization, closure = _ADVANCED_CUTS
    target = "Cc1cccc2ccccc12"
    precursors = _products(aromatization[1], target)
    assert precursors == {"CC1CCCc2ccccc21", "Cc1cccc2c1CCCC2"}
    for precursor in precursors:
        assert _products(_AROMATIZATION[1], precursor, aromatize=True) == {target}
    assert not _products(aromatization[1], "Cc1ccccc1")
    assert _products(closure[1], "CC1CCCc2ccccc21") == {"C=CCCCc1ccccc1"}
    assert ("CC1CCCc2ccccc21",) in reaction_outcomes("C=CCCCc1ccccc1", closure[2])["outcomes"]


def test_distinct_junctions_restore_distinct_arenes_neither_replays():
    for target, acid in (
        ("C1C=CCC2C1(C(=O)O)C=Cc1ccccc12", "O=C(O)c1ccc2ccccc2c1"),
        ("C1C=CCC2C1(C(=O)O)c1ccccc1C=C2", "O=C(O)c1cccc2ccccc12"),
    ):
        cuts = [r for r in retrosynthesis(target, return_details=True)
                if r["forward_reaction"] == "Diels-Alder"]
        assert any(r["precursors"] == ("C=CC=C", acid) and
                   r["forward_status"] == "connectivity_mismatch" for r in cuts)
        assert not reaction_outcomes("C=CC=C", "Diels-Alder", acid)["outcomes"]
