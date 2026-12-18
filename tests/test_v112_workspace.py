"""Constrained planning, condition-specific replay and textbook transfer checks."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._route_view import _replay


def test_protection_requires_all_three_profiles():
    keys = ["ethylene glycol/H+", "NaBH4", "H2O/H+"]
    substrate = "CC(=O)CCC=O"

    def search(profiles, **options):
        return kit.plan_retrosynthesis("CC(O)CCC=O", [substrate], stock_only=True,
                                       reagents=profiles, show=False, **options)

    result = search(keys, required_start="O=CCCC(C)=O")
    assert result["steps"].reagent_profile.tolist() == keys
    assert result["steps"].check.eq("exact_match").all()
    assert result["steps"].iloc[0].profile_alternatives
    assert any("hemiacetal" in note for note in result["steps"].iloc[-1].cautions)
    for missing in keys:
        assert not search([k for k in keys if k != missing])["found"]
    assert not search(keys, protection=False)["found"]
    assert not search(keys, exclude="cyclic acetal deprotection")["found"]
    with pytest.raises(ValueError, match="reagent"):
        search(["unknown"])


def test_require_real_start_not_just_available_stock():
    options = dict(stock_only=True, show=False, max_steps=1, reagents=["NaCN"])
    args = ("CCC#N", ["CCBr", "CBr"])
    assert not kit.plan_retrosynthesis(*args, required_start="CBr", **options)["found"]
    with pytest.raises(ValueError, match="stock"):
        kit.plan_retrosynthesis(*args, required_start="CCI", **options)
    step = kit.plan_retrosynthesis(*args, required_start="BrCC", **options)["steps"].iloc[0].to_dict()
    assert "data:image/png;base64,iVBOR" in _replay(step)
    assert "No arrow replay" in _replay(dict(step, forward_product="CC#N"))


@pytest.mark.parametrize("source,expected", [
    ("c1ccc2c(c1)CCCC2", "C1=CCC2=C(C1)CCCC2"),
    ("Cc1ccccc1C", "CC1=C(C)CC=CC1"),
])
def test_adjacent_alkyl_donors_stay_unsaturated(source, expected):
    result = kit.predict_reaction(source, "Na/NH3", solvent="methanol")
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles(expected),)]
    assert not result["favored_groups"]
    for control in ("Cc1ccc(C)cc1", "Cc1ccccc1C=O", "ClCc1ccccc1C", "c1ccc2ccccc2c1"):
        assert kit.predict_reaction(control, "Na/NH3")["candidates"].empty


# Bruice 8e, ch. 14 problem 47 (PDF p. 704). Ideal counts in achiral
# solution with fast conformational averaging and no accidental overlap.
@pytest.mark.parametrize("source,integrals,carbon", [
    ("Cc1ccc(OC(C)C)cc1", [1, 2, 2, 3, 6], 7),
    ("CCOC(=O)c1ccccc1", [1, 2, 2, 2, 3], 7),
    ("O=C1CCCCO1", [2, 2, 2, 2], 5),
    ("C1COC1", [2, 4], 2),
    ("ClC1CC1", [1, 2, 2], 2),
    ("CC(C)=CC=C(C)C", [2, 6, 6], 4),
    # Symmetric negative controls
    ("C=C(C)C", [2, 6], 3),
    ("CC(C)=C(C)C", [12], 2),
    ("C1CC1", [6], 1),
])
def test_rigid_and_averaged_nmr(source, integrals, carbon):
    m = Chem.MolFromSmiles(source)
    for s in (source, Chem.MolToSmiles(m, doRandom=True)):
        assert sorted(kit.predict_h_nmr(s).H) == integrals
        table = kit.predict_c_nmr(s)
        assert len(table) == carbon
        assert sum(table.C) == sum(a.GetAtomicNum() == 6 for a in m.GetAtoms())


def test_synthetic_joint_nmr_observations():
    target = "CC(C)=CC=C(C)C"
    assert CalcMolFormula(Chem.MolFromSmiles(target)) == "C8H14"
    answer = kit.solve_spectra("C8H14", h_nmr=[(5.9, "s", 2), (1.8, "s", 6), (1.7, "s", 6)],
                               c_nmr=[133, 125, 25, 18], candidates=[target, "C=CCCCCC=C"])
    assert answer["leaders"] == [Chem.CanonSmiles(target)]
    with pytest.raises(ValueError, match="face"):
        kit.predict_h_nmr("ClC1CC1", couplings=[(1, 2, 5)])
