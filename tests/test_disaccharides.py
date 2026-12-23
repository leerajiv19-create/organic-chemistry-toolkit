"""Read the actual bonds in the drawings, including both ends of the shared oxygen."""

import pytest

from organic_chemistry_toolkit import _plots, carbohydrates as sugars


@pytest.fixture
def figures(monkeypatch):
    result = []
    monkeypatch.setattr(sugars, "_show", result.append)
    with _plots._inline_plots():
        yield result


@pytest.mark.parametrize("name,notation,carbon,faces", [
    ("Sucrose", "α(1↔2)β", "C2", (-1, 1)),
    ("Trehalose", "α(1↔1)α", "C1", (-1, -1)),
    ("Lactose", "β(1→4)", "C4", (1, -1)),
    ("Maltose", "α(1→4)", "C4", (-1, -1)),
    ("Cellobiose", "β(1→4)", "C4", (1, -1)),
])
def test_bridge_and_free_end(figures, name, notation, carbon, faces):
    sugars.compare_anomers(name)
    assert len(figures) == (2 if carbon == "C4" else 1)
    for index, fig in enumerate(figures):
        ax = fig.axes[0]
        assert notation in ax.get_title()
        labels = {t.get_position(): t.get_text() for t in ax.texts}
        assert list(labels.values()).count("O") == 3
        assert list(labels.values()).count("OH") + list(labels.values()).count("CH₂OH") == 8
        for line, atom, face in zip(ax.lines[-2:], ("C1", carbon), faces, strict=True):
            start, end = line.get_xydata()
            assert labels[tuple(start)] == atom and labels[tuple(end)] == "O"
            assert (end[1] - start[1]) * face > 0
        if carbon == "C4":
            x, y = max(pos for pos, label in labels.items() if label == "C1")
            oh, = [b for (a, b), label in labels.items() if a == x and label == "OH"]
            assert (oh > y) == bool(index)
            # Lactose has galactose, not glucose, on the donor side.
            x, y = min(pos for pos, label in labels.items() if label == "C4")
            oh, = [b for (a, b), label in labels.items() if a == x and label == "OH"]
            assert (oh > y) == (name == "Lactose")


@pytest.mark.parametrize("name", ["lactose", "maltose", "cellobiose"])
def test_reducing_end_opens_with_c4_oxygen_on_right(figures, name):
    sugars.fischer_projection(name)
    ax = figures[0].axes[0]
    assert sum(t.get_text() == "CHO" for t in ax.texts) == 1
    start, end = ax.lines[-1].get_xydata()
    assert tuple(start) == (0, 2) and end[0] > 0 and end[1] == 2
    assert any(t.get_text() == "H" and t.get_position() == (-1.05, 2) for t in ax.texts)


@pytest.mark.parametrize("name,aldehydes", [("sucrose", 1), ("trehalose", 2)])
def test_no_fictitious_open_chain(figures, name, aldehydes):
    sugars.carbohydrate(name)
    linked, products = figures
    assert "nonreducing" in linked.axes[0].get_title()
    assert "after hydrolysis" in products._suptitle.get_text()
    assert sum(t.get_text() == "CHO" for ax in products.axes for t in ax.texts) == aldehydes
    with pytest.raises(ValueError, match="auto"):
        sugars.haworth_projection(name, ring="furanose")
