from organic_chemistry_toolkit._pubchem_spectra import _spectra, _peak_figure


def test_name_lookup_requires_unique_cid(monkeypatch):
    import pytest
    from organic_chemistry_toolkit import _pubchem_spectra as pc

    class Response:
        status_code = 200

        def raise_for_status(self):
            pass

        def json(self):
            return {"IdentifierList": {"CID": [10, 11]}}

    monkeypatch.setattr(pc.requests, "get", lambda *args, **kwargs: Response())
    assert pc._resolve_cid(" 702 ") == 702
    with pytest.raises(ValueError, match="unique"):
        pc._resolve_cid("ambiguous")


def _field(ref, name, *values):
    return {"ReferenceNumber": ref, "Name": name,
            "Value": {"StringWithMarkup": [{"String": s} for s in values]}}


def test_numeric_records_keep_conditions_separate_and_missing_heights_unknown():
    record = {"RecordNumber": 123, "Reference": [{"ReferenceNumber": 2, "SourceName": "example"}],
              "Section": [{"TOCHeading": "1H NMR Spectra", "Information": [
                  _field(1, "Solvent", "D2O"), _field(2, "Solvent", "CDCl3"),
                  _field(1, "Shifts [ppm]:Intensity", "1.10:15, 1.12:30"),
                  _field(2, "Shifts [ppm]", "1.20, 3.40"), _field(3, "Thumbnail", "1.45"),
                  _field(4, "Shifts [ppm]", "NaN, 1.5")]}]}
    a, b = _spectra(record)
    assert a["solvent"] == "D2O" and a["peaks"] == [(1.1, 15), (1.12, 30)]
    assert b["solvent"] == "CDCl3" and b["source"] == "example" and b["peaks"] == [(1.2,), (3.4,)]
    assert _peak_figure(b).axes[0].get_ylabel() == "Positions only"


def test_cross_peaks_and_mass_lists_keep_distinct_coordinates():
    record = {"RecordNumber": 123, "Section": [
        {"TOCHeading": "1H-13C NMR Spectra", "Information": [
            _field(1, "Shifts [ppm] (F2:F1):Intensity", "1.3:20.2:-1, 4:60:1")]},
        {"TOCHeading": "MALDI", "Information": [_field(2, "Top 5 Peaks", "105 999", "77 500")]}]}
    nmr, ms = _spectra(record)
    assert nmr["peaks"][0] == (1.3, 20.2, -1)
    assert _peak_figure(nmr).axes[0].yaxis_inverted()
    assert ms["peaks"] == [(105, 999), (77, 500)]
    assert not _peak_figure(ms).axes[0].xaxis_inverted()
