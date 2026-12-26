"""A charged explicit iodine source is required for traced substitution."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit._iodide_exchange import _STEPS
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("name,halide", tuple(zip(_STEPS, ("Cl", "Br"))))
@pytest.mark.parametrize("group", ["C", "CCCC", "c1ccccc1C", "C[C@H](F)CC"])
def test_exchange_with_explicit_iodine(name, halide, group):
    pair = (group + halide, "[127I-]")
    target = Chem.CanonSmiles(group + "[127I]")
    step = _step(pair, name, target, "test")
    assert origins.verify(step, pair, target)
    assert step["coproducts"] == (f"[{halide}-]",)
    assert not _step(pair, name, Chem.CanonSmiles(group + "I"), "test")
    cut = [x for x in octk.retrosynthesis(target, return_details=True) if x["forward_reaction"] == name]
    assert any(tuple(map(Chem.CanonSmiles, pair)) == x["precursors"] and x["forward_status"] == "exact_match"
               for x in cut)


@pytest.mark.parametrize("source, donor", [
    ("CCBr", "I"), ("CCBr", "II"), ("CCBr", "[Cl-]"), ("CCBr", "[Na+].[I-]"),
    ("CC(C)Br", "[I-]"), ("CC(C)(C)CBr", "[I-]"), ("C=CCBr", "[I-]"),
    ("C#CCBr", "[I-]"), ("Brc1ccccc1", "[I-]"), ("BrCCCCl", "[I-]"),
    ("NCCBr", "[I-]"), ("CC(=O)Br", "[I-]"), ("BrCC1CO1", "[I-]"),
])
def test_exchange_scope(source, donor):
    assert not octk.reaction_outcomes(source, _STEPS[1], donor)["outcomes"]
