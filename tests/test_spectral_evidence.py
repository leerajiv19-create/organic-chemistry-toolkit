import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


def test_missing_ir_evidence_is_not_negative_evidence():
    options = ["CCCCO", "C=CCCO"]
    bands = [3320, 2950, 1050]
    assert k.solve_spectra(candidates=options, ir=bands)["status"] == "tie"
    r = k.solve_spectra(candidates=options, ir=bands, absent=["terminal_alkene"])
    assert r["leaders"] == ["CCCCO"] and r["searched"] == 2
    conflict, = r["assignments"].query("spectrum == 'IR absent'").itertuples()
    assert conflict.smiles == "C=CCCO" and conflict.atoms == (0, 1)
    assert k.solve_spectra(candidates=["CCO", "COC"], absent=["broad_oh"])["leaders"] == ["COC"]


def test_mass_is_neutral_and_does_not_identify_isomers():
    data = dict(candidates=["CCCl", "CCCCl", "CC(Cl)C"], mass=78.023628)
    r = k.solve_spectra(**data)
    assert r["leaders"] == ["CC(C)Cl", "CCCCl"]
    assert r["assignments"].query("smiles == 'CCCl'").iloc[0].issue == "outside mass tolerance"
    identified = k.solve_spectra(**data, h_nmr=[(1.5, "d", 6)], partial=True)
    assert identified["leaders"] == ["CC(C)Cl"]


def test_partial_dept_phases_distinguish_two_alcohols():
    kwargs = dict(formula="C3H8O", candidates=["CCCO", "CC(C)O"], c_nmr=[65], partial=True)
    assert k.solve_spectra(**kwargs)["status"] == "tie"
    assert k.solve_spectra(**kwargs, dept135=[-1])["leaders"] == ["CCCO"]
    assert k.solve_spectra(**kwargs, dept135=[1])["leaders"] == ["CC(C)O"]
    assert k.solve_spectra(**kwargs, dept135=[None])["status"] == "tie"
    assert k.solve_spectra(**kwargs, dept135=[0])["candidates"].conflicts.min() > 0


def test_cross_peaks_can_reassign_ambiguous_methyl_shifts():
    data = dict(candidates=["CCOC(C)=O"], h_nmr=[(1.25, "t", 3), (2.05, "s", 3), (4.12, "q", 2)])
    for acyl, terminal in [(1, 2), (2, 1)]:
        links = [("HSQC", 1, terminal), ("HSQC", 2, acyl), ("HMBC", 2, 4), ("COSY", 3, 1)]
        r = k.solve_spectra(**data, c_nmr=[21, 18, 60, 171], correlations=links + [("COSY", 1, 3)])
        assert r["status"] == "best fit"
        rows = r["assignments"]
        assert len(rows) == 11
        sites = {(x.spectrum, x.peak): x.atoms for x in rows.itertuples()}
        assert sites["1H", 1] == sites["13C", terminal] == (0,)
        assert sites["1H", 2] == sites["13C", acyl] == (4,)
    impossible = k.solve_spectra(**data, correlations=[("COSY", 1, 2)])
    assert impossible["status"] == "conflicts"
    assert impossible["assignments"].penalty.sum() > 0


def test_exchangeable_protons_are_not_vicinal_cosy_partners_by_default():
    r = k.solve_spectra(candidates=["CCO"], h_nmr=[(3.5, "q", 2), (2, "exchange", 1)],
                        partial=True, correlations=[("COSY", 1, 2)])
    assert r["status"] == "conflicts"


@pytest.mark.parametrize("options", [
    {"dept135": [1, -1]}, {"dept135": [True]}, {"mass": float("nan")}, {"mass": 44, "ppm": 0},
    {"correlations": [("HSQC", 1, 0)]}, {"correlations": [("COSY", 1, 1)]},
    {"correlations": [("HMBC", 2, 1)]}, {"correlations": [("bad", 1, 1)]}, {"partial": "yes"},
])
def test_bad_observations(options):
    with pytest.raises(ValueError):
        k.solve_spectra("C2H6O", h_nmr=[(3.3, "s", 6)], c_nmr=[58], **options)


@pytest.mark.parametrize("s,counts", [
    ("CC(C)(C)[C@H]1O[C@@H](C)C(=O)[C@@H](C)O1", [1, 2, 6, 9]),
    ("CC(C)(C)C1O[C@@H](C)C(=O)[C@H](C)O1", [1, 1, 1, 3, 3, 9]),
    ("CC(C)(C)[C@H]1O[C@@H]([13CH3])C(=O)[C@@H](C)O1", [1, 1, 1, 3, 3, 9]),
])
def test_acetal_equivalence_is_independent_of_numbering_and_hand(s, counts):
    m = Chem.MolFromSmiles(s)
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        before = Chem.MolToSmiles(mol)
        assert sorted(k.predict_h_nmr(mol).H) == counts
        assert Chem.MolToSmiles(mol) == before
        for a in mol.GetAtoms():
            a.InvertChirality()
        assert sorted(k.predict_h_nmr(mol).H) == counts


def test_envelope_is_not_an_extra_equivalence_class():
    s = "CC1(C)OC(c2ccccc2)=CC1=O"
    assert len(k.predict_h_nmr(s)) == 5
    h = [(1.43, "s", 6), (5.82, "s", 1), (7.35, "m", 3), (7.68, "m", 2)]
    r = k.solve_spectra(candidates=[s, "CC1(C)OC=C(c2ccccc2)C1=O"], h_nmr=h)
    assert r["status"] == "tie" and r["candidates"].penalty.max() == 0
    envelopes = r["assignments"].query("smiles == @s and environment == 'aromatic envelope'")
    assert envelopes.envelope_partitions.tolist() == [2, 2]
    assert len(set().union(*envelopes.atoms)) == 5
    assert k.solve_spectra(candidates=[s], h_nmr=h[:-1])["status"] == "conflicts"


def test_supplied_couplings_are_reciprocal_and_conditional():
    s = r"CC(=O)SC/C=C\O"
    links = [(4, 5, 8), (5, 6, 6), (6, 7, 6)]
    measured = k.predict_h_nmr(s, couplings=links)
    assert {r.atoms[0]: r.splitting for r in measured.itertuples()} == {0: "s", 4: "d", 5: "td", 6: "t", 7: "d"}
    unequal = k.predict_h_nmr(s, couplings=links[:2] + [(6, 7, 2)])
    assert unequal.query("environment == 'vinyl'").splitting.tolist() == ["dd", "td"]
    assert k.predict_h_nmr(s).query("environment == 'enol OH'").iloc[0].splitting == "exchange"
    for bad in [[(0, 4, 7)], [(4, 5, 6), (5, 4, 6)], [(4, 5, -1)], [(4, 5, True)]]:
        with pytest.raises(ValueError):
            k.predict_h_nmr(s, couplings=bad)
