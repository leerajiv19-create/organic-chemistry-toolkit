"""Independent chemical checkpoints for the two newly mapped course paths."""
from collections import Counter
from xml.etree.ElementTree import fromstring

from rdkit import Chem

from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._lecture_view import _chapters, _lectures, _flow
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml


def _parts(smiles):
    return Counter(Chem.CanonSmiles(s) for s in smiles.split("."))


def test_sandmeyer_radical_release_transfer_and_catalyst_return():
    row, = (r for r in _lectures["2"] if r[0] == "43–44")
    report = _flow(row[3:])
    steps = report["steps"]
    assert steps.electrons_per_arrow.tolist() == [2]*9 + [1, 1, 2]
    assert "N#[O+]" in _parts(steps.iloc[2].after)
    assert Chem.CanonSmiles("N#[N+]c1ccccc1") in _parts(steps.iloc[8].after)
    assert _parts(steps.iloc[9].after) == _parts("[c]1ccccc1.N#N.[Cu+]Cl.[Cl-].O.O.O.O")
    assert _parts(steps.iloc[-1].after) == _parts("Clc1ccccc1.N#N.[Cu]Cl.O.O.O.O")
    final = _ledger_mol(steps.iloc[-1].mapped_after)
    assert final.GetBondBetweenAtoms(1, 13) and final.GetBondBetweenAtoms(12, 14)
    assert not final.GetBondBetweenAtoms(1, 14)
    curves = fromstring(_cdxml(report, 1)).findall(".//curve")
    assert [c.get("CurveType") for c in curves][-7:] == ["32"]*6 + ["8"]


def test_fumarase_water_oxygen_and_supplied_l_face():
    row, = (r for r in _chapters["6"] if r[0] == "47–48")
    first, capture, last = _flow(row[3:])["steps"].itertuples()
    assert _parts(first.before) == _parts("OC(=O)/C=C/C(O)=O.O.N.[NH4+]")
    assert _parts(last.after) == _parts("OC(=O)C[C@H](O)C(O)=O.N.[NH4+]")
    mol = _ledger_mol(last.mapped_after)
    assert mol.GetBondBetweenAtoms(4, 8)
    assert [mol.GetAtomWithIdx(i).GetFormalCharge() for i in (9, 10)] == [0, 1]
    assert _parts(capture.after) == _parts(last.after)
    centers = Chem.FindMolChiralCenters(Chem.MolFromSmiles(last.after))
    assert [label for _, label in centers] == ["S"]
