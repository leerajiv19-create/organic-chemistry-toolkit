import numpy as np
import pytest

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._spin_lab import _abx_lines, _diastereotopic_sites


@pytest.mark.parametrize("smiles,expected", [
    ("CCO", []), ("CCC(O)C", []), ("C[C@H](O)CC", [3]), ("C[C@@H](O)CC", [3]),
    ("C[C@@H]1[C@H](O)[C@@H](O)[C@H](CO)N1", [7]),
])
def test_ch2_replacement_screen(smiles, expected):
    assert _diastereotopic_sites(kit.molecule(smiles)) == expected


def test_abx_conserves_area_and_relabeling():
    a = _abx_lines([3.68, 3.76, 3.01], [-11.5, 6.4, 4.9], 400)
    b = _abx_lines([3.76, 3.68, 3.01], [-11.5, 4.9, 6.4], 400)
    assert np.allclose(a, b)
    assert sum(w for _, w in a) == pytest.approx(3)
    assert sum(x*w for x, w in a) == pytest.approx(3.68 + 3.76 + 3.01)
    assert len(_abx_lines([3, 3, 3], [-10, 5, 6], 400)) == 1
    with pytest.raises(ValueError):
        _abx_lines([3, 4, 5], [np.nan, 5, 6], 400)


def test_fragment_controls_clear_stale_export_and_reset():
    import ipywidgets as w

    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)

    ui = kit.dashboard("Spectroscopy")
    tabs = next(t for t in walk(ui) if isinstance(t, w.Tab) and "Coupled CH₂" in t.titles)
    fields = {t.description: t for t in walk(tabs.children[tabs.titles.index("Coupled CH₂")])
              if hasattr(t, "description")}
    fields["Simulate fragment"].click()
    assert not fields["Export HTML"].disabled
    fields["Field (MHz)"].value = 100
    assert fields["Export HTML"].disabled
    fields["Reset"].click()
    assert fields["Field (MHz)"].value == 400
