"""Transfer across substrates, donor wording and medium changes."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _condition_products as net
from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("label", ["Lindlar catalyst, excess hydrogen", "H2 (excess), Lindlar's catalyst"])
def test_excess_does_not_change_syn_geometry(label):
    assert predict_reaction("CCC#CCCC", label)["candidates"].products.tolist() == [
        (Chem.CanonSmiles(r"CCC/C=C\CC"),)]


@pytest.mark.parametrize("label", [
    "Pd° excess H₂", "excess hydrogen, palladium(0)", "excess H2 Pd/C",
    "palladium on charcoal + hydrogen (excess)",
])
def test_excess_hydrogen_preserves_mild_surface_scope(label):
    result = predict_reaction("C=CCC(=O)CCC=C", label)
    assert result["reagent"] == "H2/Pd-C (excess)"
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles("CCCC(=O)CCCC"),)]
    assert any("support unspecified" in note for note in result["notes"]) == (
        "charcoal" not in label and "/C" not in label)


@pytest.mark.parametrize("label", ["excess H2 Pd(II)", "excess H2 then Pd", "excess H2 Pd° Pt"])
def test_hydrogenation_requires_one_simultaneous_supported_catalyst(label):
    with pytest.raises(ValueError):
        predict_reaction("C=CCC=C", label)


def test_aryl_alkene_transfer():
    label = "zinc-copper couple, diiodomethane"
    result = generate_mechanism("C=Cc1ccccc1", label, show=False)
    step, = result["steps"].itertuples()
    assert step.verified
    assert set(step.after.split(".")) == {Chem.CanonSmiles("C1CC1c1ccccc1"), Chem.CanonSmiles("I[Zn]I")}
    for substrate in ("c1ccccc1", "C=Cc1ccc(C=C)cc1", "C=CC#C"):
        assert predict_reaction(substrate, label)["candidates"].empty
    assert predict_reaction("C=Cc1ccccc1", label, solvent="water")["candidates"].empty


def test_water_only_at_oxidation():
    for chain in (4, 7, 10):
        substrate = "C=" + "C" * (chain - 1) + "OC(C)(C)C"
        product = Chem.CanonSmiles("O" + "C" * chain + "OC(C)(C)C")
        result = predict_reaction(substrate, "BH3·THF then water, KOH, hydrogen peroxide")
        assert result["candidates"].products.tolist() == [(product,)]
    for bad in ("BH3, H2O then H2O2, KOH", "BH3 then H2O, NaOH", "CH2I2, Zn-Cu, H2O"):
        with pytest.raises(ValueError):
            predict_reaction("C=CCC", bad)


@pytest.mark.parametrize("source,label,product,key", [
    ("C[C@H](CC)CCBr", "CaC2 (1 eq.)", "C[C@H](CC)CCC#[C-]", net._CARBIDE),
    ("BrCCCC", "1 equivalent calcium carbide", "[C-]#CCCCC", net._CARBIDE),
    ("N#Cc1ccccc1", "NaOH, heat, water", "[O-]C(=O)c1ccccc1", net._NITRILE),
    ("C[C@@H](CC)CC#N", "KOH, H2O, reflux", "C[C@@H](CC)CC(=O)[O-]", net._NITRILE),
])
def test_ionic_endpoints(source, label, product, key):
    mol = Chem.MolFromSmiles(source)
    for text in (source, Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms())))),
                                          canonical=False)):
        result = predict_reaction(text, label)
        row, = result["candidates"].itertuples()
        assert row.products == (Chem.CanonSmiles(product),)
        check, = result["audit"]["independent"]
        assert check["mechanism"] == check["net_balance"] == check["charge"] == "pass"
        for change in ({"anion_site": (-1, -1)}, {"coproducts": ()}):
            altered = SimpleNamespace(sites=row.sites, changes={**row.changes, **change})
            assert net._endpoint(Chem.MolFromSmiles(text), altered, key)[0] is None


def test_competing_and_incompatible_inputs():
    for start in ("CC(C)Br", "CC(C)(C)CBr", "BrCCBr", "OCCBr"):
        assert predict_reaction(start, "1 eq. CaC2")["candidates"].empty
    assert predict_reaction("CCBr", "1 eq. CaC2", solvent="water")["candidates"].empty
    for start in ("N#CCC#N", "CC(=O)OCCC#N", "N#CCC1CO1", "CC(O)C#N"):
        assert predict_reaction(start, "water, heat, NaOH")["candidates"].empty
    with pytest.raises(ValueError, match="temperature"):
        predict_reaction("CCC#N", "water, heat, NaOH", temperature=0)
