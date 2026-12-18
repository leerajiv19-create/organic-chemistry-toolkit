import numpy as np
import pytest
from rdkit import Chem

from organic_chemistry_toolkit._jcamp import _read_jcamp
from organic_chemistry_toolkit._local_shifts import _keys, _refine
from organic_chemistry_toolkit._overlay import _compare, _match, _positions
from organic_chemistry_toolkit._spin_lab import _gissmo
from organic_chemistry_toolkit import predict_h_nmr


def test_overlapping_positions_are_not_reused():
    assert _match([1, 1.2], [1.14, 1.32], .15) == {0: 0, 1: 1}
    assert _match([1, 1.1], [1.08], .2) == {1: 0}
    assert not _match([1], [], .2)
    with pytest.raises(ValueError):
        _match([1], [np.nan], .2)
    mol = Chem.MolFromSmiles("CCO")
    _, report, extra = _compare(_positions(mol, "EI"), [31, 45, 46], "EI", .5)
    assert extra == [45] and report.observed.count() == 2


def test_pair_estimates_conserve_protons_and_require_fixed_stereo():
    mol = Chem.MolFromSmiles("C[C@H](O)CC")
    key = _keys(mol)[3][0]
    model = {"P" + key: [[1.3, 1.6], 12]}
    frame = _refine(mol, predict_h_nmr(mol), model)
    assert frame.H.sum() == 10
    assert frame.loc[frame.method == "CH₂ pair", "ppm"].tolist() == [1.6, 1.3]
    Chem.RemoveStereochemistry(mol)
    assert "CH₂ pair" not in _refine(mol, predict_h_nmr(mol), model).method.values


def test_transmittance_minimum_and_file_integrity(tmp_path):
    path = tmp_path / "ir.jdx"
    data = """##XUNITS=1/CM
##YUNITS=TRANSMITTANCE
##FIRSTX=1718
##LASTX=1710
##DELTAX=-2
##NPOINTS=5
##XYDATA=(X++(Y..Y))
1718 99 97 15
1712 90 99
##END="""
    path.write_text(data)
    assert _read_jcamp(path, "IR")[-1] == [1714]
    path.write_text(data.replace("1712", "1714"))
    with pytest.raises(ValueError, match="spacing"):
        _read_jcamp(path, "IR")


def test_spin_matrix_keeps_sign_and_index_order(tmp_path):
    file = tmp_path / "fit.xml"
    xml = """<spin_simulation><coupling_matrix>
    <chemical_shifts_ppm><cs index="2" ppm="3.9"/><cs index="1" ppm="3.8"/></chemical_shifts_ppm>
    <couplings_Hz><coupling from_index="2" to_index="1" value="-12"/></couplings_Hz>
    </coupling_matrix></spin_simulation>"""
    file.write_text(xml)
    assert _gissmo(file)[1:] == ([3.8, 3.9], [(0, 1, -12)])
    file.write_text(xml.replace('to_index="1"', 'to_index="2"'))
    with pytest.raises(ValueError):
        _gissmo(file)


def test_synthesis_to_overlay_and_stale_results():
    import ipywidgets as w
    import organic_chemistry_toolkit as kit

    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)

    ui = kit.dashboard("Reactions")
    next(x for x in walk(ui) if getattr(x, "description", "") == "Use").value = "Named template"
    controls = {x.description: x for x in walk(ui) if hasattr(x, "description")}
    controls["Run template"].click()
    selected = controls["Product or intermediate"].value
    assert selected
    controls["Predict spectra"].click()
    tab = next(x for x in walk(ui) if isinstance(x, w.Tab) and "Overlay" in x.titles)
    assert tab.titles[tab.selected_index] == "Overlay"
    fields = {x.description: x for x in walk(tab.children[tab.selected_index]) if hasattr(x, "description")}
    assert fields["Compare molecule"].value == selected and not fields["Observed positions"].value
    assert not fields["Export HTML"].disabled
    fields["Method"].value = "IR"
    assert fields["Export HTML"].disabled
    fields["Observed positions"].value = "1715"
    fields["Compare positions"].click()
    assert not fields["Export HTML"].disabled
