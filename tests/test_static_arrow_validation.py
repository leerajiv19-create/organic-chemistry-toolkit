import pytest

from organic_chemistry_toolkit import mechanisms


@pytest.mark.parametrize("arrow", [
    ((0, "x"), 1, .3), ([0, 1], 1, .3), (True, 1, .3), (0, (1, 1), .3),
    ((0, 2), 1, .3), (2, (0, 2), float("nan")), (0, -1, .2),
])
def test_library_and_rendering_agree(monkeypatch, arrow):
    # A bond between hydroxide and methyl carbon may be formed, not donated.
    step = mechanisms.mechanism_step("CBr.[OH-]", [(2, (0, 2), .3), ((0, 1), 1, -.3), arrow], "")
    monkeypatch.setattr(mechanisms, "mechanism_library", {"example": [step]})
    error, = mechanisms.validate_mechanisms()
    assert "step 1, arrow 3" in error
    with pytest.raises(ValueError, match="Arrow 3:"):
        mechanisms.draw_mechanism(step["smiles"], arrows=step["arrows"])
