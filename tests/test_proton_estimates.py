import pytest

import organic_chemistry_toolkit as octk


def _site(smiles, atom):
    row, = [r for r in octk.predict_h_nmr(smiles).itertuples() if atom in r.atoms]
    assert row.ppm_range[0] <= row.ppm <= row.ppm_range[1]
    return row


def test_exchange_class_and_acyl_precedence():
    alkyl = _site("CCN", 2)
    aryl = _site("Nc1ccc(C)cc1", 0)
    amide = _site("CC(=O)Nc1ccccc1", 3)
    assert alkyl.ppm < aryl.ppm < amide.ppm
    assert aryl.H == 2 and amide.H == 1
    assert all(r.splitting == "exchange" for r in (alkyl, aryl, amide))
    assert _site("CC[NH3+]", 2).ppm > alkyl.ppm
    assert _site("Nc1ccc([N+](=O)[O-])cc1", 0).environment != aryl.environment
    assert _site("Nc1ccccn1", 0).environment != aryl.environment
    assert _site("CCO", 2).ppm < _site("Oc1ccccc1", 0).ppm < _site("OC(C)=O", 0).ppm


def test_methyl_and_oxygen_environments():
    assert _site("CC=C", 0).ppm < _site("Cc1ccccc1", 0).ppm < _site("CC(=O)c1ccccc1", 0).ppm
    assert _site("COC", 0).ppm < _site("COC(C)=O", 0).ppm
    assert _site("CCOCC", 1).ppm < _site("CCOC(C)=O", 1).ppm < _site("c1ccccc1COC(C)=O", 6).ppm
    assert _site("COC(OC)C", 2).environment == "acetal carbon"
    assert _site("C1CO1", 0).environment == "epoxide carbon"


@pytest.mark.parametrize("smiles", ["CCOC(C)=O", "CCN(CC)CC", "CC(C)=O", "CCO"])
def test_cdcl3_reference_positions(smiles):
    # Gottlieb et al., Table 1, DOI 10.1021/jo971176v.
    measured = {"CCOC(C)=O": (4.12, 2.05, 1.26), "CCN(CC)CC": (2.53, 1.03),
                "CC(C)=O": (2.17,), "CCO": (3.72, 1.25)}
    rows = octk.predict_h_nmr(smiles)
    assert rows[rows.splitting != "exchange"].ppm.tolist() == pytest.approx(measured[smiles], abs=0.1)
