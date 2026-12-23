"""Transfer the same named electrophile between distinct drawn donor classes."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("name", ["methanal", "formaldehyde", "HCHO"])
def test_named_transfer_solvent_and_workup(name):
    label = f"1) {name} in tetrahydrofuran 2) dilute aqueous acid"
    r = kit.predict_reaction("CC[Mg]Cl", label, "THF, 45 min", enumerate_faces=True)
    assert r["candidates"].products.tolist() == [("CCCO",)]
    assert r["context"]["components"] == ("thf",) and r["context"]["duration"] == "45 min"
    with pytest.raises(ValueError, match="Conflicting solvent"):
        kit.predict_reaction("CC[Mg]Cl", label, "water")
    with pytest.raises(ValueError):
        kit.predict_reaction("CC[Mg]Cl", label.replace(" in ", ", HCl in "))


@pytest.mark.parametrize("donor,group", [("CC[Mg]Cl", "CC"), ("[Li]CC", "CC"), ("CC#[C-]", "C#CC")])
@pytest.mark.parametrize("name,product", [
    ("pentan-2-one", "CCC[C@](O)(C)"), ("2-pentanone", "CCC[C@](O)(C)"),
    ("cyclopentanecarbaldehyde", "C1CCCC1[C@H](O)"), ("hexanal", "CCCCC[C@H](O)"),
])
def test_transfer(donor, group, name, product):
    label = f"1) {name} 2) H3O+"
    r = kit.predict_reaction(donor, label, enumerate_faces=True)
    expected = {Chem.CanonSmiles(s + group) for s in (product, product.replace("@", "@@"))}
    assert {p for p, in r["candidates"].products} == expected
    assert [v["stereo"] for v in r["audit"]["independent"]] == ["pass"] * 2
    f = kit.generate_mechanism(donor, label, show=False, enumerate_faces=True)
    assert len(f["steps"]) == 4 and f["steps"].independent_electrons.eq("pass").all()
    assert all(g.iloc[0].mapped_after == g.iloc[1].mapped_before for _, g in f["steps"].groupby("path"))


def test_face_is_local_and_remote_configuration_is_retained():
    for tag in ("@", "@@"):
        m = Chem.MolFromSmiles(f"CC[C{tag}H](C)CC=O")
        for order in (list(range(7)), list(reversed(range(7)))):
            substrate = Chem.RenumberAtoms(m, order)
            r = kit.predict_reaction(substrate, "MeLi", enumerate_faces=True)
            assert not r["favored_groups"]
            assert {p for p, in r["candidates"].products} == {
                Chem.CanonSmiles(f"CC[C{tag}H](C)C[C{new}H](O)C") for new in ("@", "@@")}
            r["candidates"].at[0, "products"] = r["candidates"].at[1, "products"]
            assert _verify(r, [substrate, Chem.MolFromSmiles("C[Li]")])[0]["stereo"] == "fail"


def test_equivalent_ligands_and_invalid_names():
    r = kit.predict_reaction("CC[Mg]Br", "propanal then water", enumerate_faces=True)
    assert r["candidates"].products.tolist() == [("CCC(O)CC",)]
    for name in ("pentanone", "pentan-1-one", "hexan-8-one", "pentan-2-one, HCl"):
        with pytest.raises(ValueError):
            kit.predict_reaction("CC[Mg]Br", name + " then H3O+")
    with pytest.raises(ValueError):
        kit.predict_reaction("CC[Mg]Br", "pentanal then H3O+", second="CCCC=O")


@pytest.mark.parametrize("donor", ["EtMgBr", "EtLi"])
def test_tertiary_amino_ether_is_not_an_acyl_leaving_group(donor):
    report = kit.generate_mechanism("CN(C)CCOc1ccc(C(C)=O)cc1", donor, show=False, enumerate_faces=True)
    assert len(report["steps"]) == 4 and report["steps"].independent_electrons.eq("pass").all()
    assert any("free base" in text for text in report["notes"])
    assert kit.predict_reaction("CNCCOc1ccc(C(C)=O)cc1", donor)["candidates"].empty
