"""Manual label transcription, not an image-reader test or blind identification."""

from rdkit import Chem

from organic_chemistry_toolkit import solve_spectra
from organic_chemistry_toolkit._overlay import _match, _positions


if __name__ == "__main__":
    # Labelled para compound, meta and ortho isomers, and O-acetyl alternative.
    pool = ["CC(=O)Nc1ccc(O)cc1", "CC(=O)Nc1cccc(O)c1",
            "CC(=O)Nc1ccccc1O", "CC(=O)Oc1ccc(N)cc1"]
    # Assumed counts from the drawing, not measured integrals (0.96, 1.97, 1.77, 2.30).
    # Exclude labelled water and DMSO. Leave the weak ~9.55 ppm feature unassigned.
    h = [(9.02, "exchange", 1), ((7.36 + 7.20)/2, "d", 2),
         ((6.68 + 6.53)/2, "d", 2), (1.92, "s", 3)]
    # Separate scan, identity unconfirmed. Rounded approximate label positions.
    ir = [3158, 1650, 1609, 1561, 1504, 1435, 1369, 1325,
          1224, 1013, 967, 835, 805, 680, 601, 501]
    for label, protons, bands in [
        ("Nonexchangeable only", h[1:], None), ("Including 9.02", h, None),
        ("IR alone", None, ir), ("If same compound", h, ir),
    ]:
        result = solve_spectra(h_nmr=protons, ir=bands, candidates=pool, partial=True)
        print(label, result["status"], result["leaders"])
        if protons == h:
            assert result["leaders"] == [pool[0]]
    positions = _positions(Chem.MolFromSmiles(pool[0]), "IR").position.tolist()
    print("IR overlay matches at ±25 cm⁻¹:", len(_match(positions, ir, 25)), "of", len(ir))
