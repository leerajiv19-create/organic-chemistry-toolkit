import pytest
from organic_chemistry_toolkit import predict_h_nmr


@pytest.mark.parametrize("smiles,shift", [
    ("CC#N", 2.10), ("ClCCl", 5.30), ("ClC(Cl)Cl", 7.26), ("CS(C)=O", 2.62), ("c1ccccc1", 7.36)
])
def test_reference_singlets_in_chloroform(smiles, shift):
    row, = predict_h_nmr(smiles).itertuples()
    assert row.splitting == "s"
    assert row.ppm_range[0] <= shift <= row.ppm_range[1]
