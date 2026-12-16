import pytest

from organic_chemistry_toolkit import molecule, predict_h_nmr
from organic_chemistry_toolkit._aromatic_nmr import _ring_lines, _transitions


def test_ab_roof_effect_against_two_spin_solution():
    # Δν = 6 Hz, J = 8 Hz: sqrt(Δν² + J²) = 10 Hz.
    lines = _transitions([6.97, 7.03], [(0, 1, 8)], 100)
    assert [(x - 7) * 100 for x, _ in lines] == pytest.approx([-9, -1, 1, 9])
    assert [w for _, w in lines] == pytest.approx([.1, .9, .9, .1])
    assert _transitions([7, 7], [(0, 1, 8)], 400) == [(7, 2)]


def test_dibenzodioxin_two_independent_four_spin_rings():
    mol = molecule("c1ccc2c(c1)Oc1ccccc1O2")
    table = predict_h_nmr(mol)
    assert table.H.tolist() == [4, 4] and table.ppm.nunique() == 2
    lines = _ring_lines(mol, table.itertuples(), 400)
    assert sum(w for _, w in lines) == pytest.approx(8)
    assert len({round(x, 6) for x, _ in lines}) > 8
    assert sum(x*w for x, w in lines) / 8 == pytest.approx(table.ppm.mean())


def test_donor_and_acceptor_have_opposite_ortho_effects():
    def shift(smiles, atom):
        return next(r.ppm for r in predict_h_nmr(smiles).itertuples() if atom in r.atoms)
    assert shift("COc1ccccc1", 3) < shift("COc1ccccc1", 4)
    assert shift("O=[N+]([O-])c1ccccc1", 4) > shift("O=[N+]([O-])c1ccccc1", 5)


@pytest.mark.parametrize("smiles", ["c1ccccc1", "c1ccncc1", "c1ccc2ccccc2c1", "Fc1ccccc1"])
def test_no_spurious_ring_expansion(smiles):
    assert not _ring_lines(molecule(smiles), predict_h_nmr(smiles).itertuples(), 400)


def test_equivalent_protons_do_not_split_each_other():
    assert predict_h_nmr("C=C").splitting.tolist() == ["s"]
    assert predict_h_nmr("c1ccccc1.COc1ccccc1").query("H == 6").splitting.tolist() == ["s"]


def test_formaldehyde_and_pyrrole_have_no_missing_plot_positions():
    row, = predict_h_nmr("C=O").itertuples()
    assert row.H == 2 and row.splitting == "s" and 9 <= row.ppm <= 10.5
    pyrrole = predict_h_nmr("c1cc[nH]c1")
    assert pyrrole.dropna(subset=["ppm"]).H.sum() == 5
    assert pyrrole.query("environment == 'NH'").splitting.tolist() == ["exchange"]
    assert pyrrole.query("environment == 'aromatic'").ppm.nunique() == 2
