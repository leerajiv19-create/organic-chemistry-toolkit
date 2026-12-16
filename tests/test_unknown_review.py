from organic_chemistry_toolkit import solve_spectra
from organic_chemistry_toolkit._unknown_review import _review


def test_generated_tie_and_hidden_leader():
    data = dict(formula="C3H8O", c_nmr=[65], dept135=[-1], partial=True)
    table, experiments = _review(solve_spectra(**data))
    assert table["rank"].tolist() == [1, 1, 3]
    assert table.smiles.tolist() == ["CCCO", "CCOC", "CC(C)O"]
    assert "DEPT-135 -1" in table.evidence_for[0]
    assert "expected DEPT-135 +1" in table.conflicts_or_uncertainties[2]
    assert "O–H" in experiments[0] and "only in CCCO" in experiments[0]
    short, checks = _review(solve_spectra(**data, top=1))
    assert len(short) == 1 and checks == experiments
    assert all(s in short.scope[0] for s in ("1 shown of 3", "No stereoisomer", "Tie: 2"))
    assert "Unlisted" in short.attrs["note"]


def test_proposed_cosy_is_discriminating_under_assignments():
    data = dict(candidates=["CCCO", "CCOC"], h_nmr=[(3.5, "?", 2), (1.1, "t", 3)], partial=True)
    table, checks = _review(solve_spectra(**data))
    assert table["rank"].tolist() == [1, 1]
    assert "COSY H#1–H#2" in checks[0] and "only CCOC" in checks[0]
    updated = solve_spectra(**data, correlations=[("COSY", 1, 2)])
    assert updated["leaders"] == ["CCOC"]
    table, checks = _review(updated)
    assert "unsupported cross-peak" in table.conflicts_or_uncertainties[1]
    assert all("COSY H#1–H#2" not in s for s in checks)


def test_ethylic_ester_combined_evidence():
    result = solve_spectra(
        candidates=["CCOC(C)=O"], mass=88.05243, ir=[1735],
        h_nmr=[(1.25, "t", 3), (2.05, "s", 3), (4.12, "q", 2)], c_nmr=[21, 18, 60, 171],
        correlations=[("HSQC", 1, 2), ("HMBC", 2, 4), ("COSY", 3, 1)],
    )
    table, _ = _review(result)
    for text in ("4.12 ppm (q, 2 H)", "171 ppm", "HSQC H#1–C#2", "HMBC H#2–C#4",
                 "COSY H#1–H#3", "Ester C=O", "88.052429 Da", "-0.01 ppm"):
        assert text in table.evidence_for[0]


def test_conflicts_and_empty_search():
    table, _ = _review(solve_spectra(candidates=["CCCO"], mass=88, ir=[1735], absent=["broad_oh"],
                                     c_nmr=[65]))
    for issue in ("outside mass tolerance", "unassigned band", "broad_oh", "missing peak"):
        assert issue in table.conflicts_or_uncertainties[0]
    empty, checks = _review(solve_spectra("C3H8O", candidates=["CCOC(C)=O"], ir=[1735]))
    assert empty.empty and "rank" in empty and checks


def test_enantiomers_do_not_get_spurious_achiral_contrast():
    table, checks = _review(solve_spectra(candidates=["C[C@H](O)CC", "C[C@@H](O)CC"], ir=[3400]))
    assert table["rank"].tolist() == [1, 1]
    assert len(checks) == 1 and "chiral chromatography" in checks[0]
