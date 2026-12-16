"""Selected D₂O alkaloid assignments. See README for assumptions and source."""

from statistics import mean

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

import organic_chemistry_toolkit as kit


# Table 2-1-2: H1..H5, H6a, H6b. Do not assign pro-R/pro-S by ppm order.
CASES = {
    "2-1-1": ("C[C@@H]1[C@H](O)[C@@H](O)[C@H](CO)N1", (1.16, 3.32, 3.96, 3.88, 3.01, 3.68, 3.76)),
    "2-1-2": ("C[C@@H]1[C@H](O)[C@H](O)[C@H](CO)N1", (1.19, 3.53, 4.02, 4.27, 3.60, 3.69, 3.81)),
    "2-1-3": ("C[C@@H]1[C@@H](O)[C@H](O)[C@@H](CO)N1", (1.20, 2.97, 3.62, 3.83, 3.19, 3.68, 3.63)),
}
ATOMS = (0, 1, 2, 4, 6, 7, 7)


def evaluate(model=None):
    try:
        from organic_chemistry_toolkit._spin_lab import _diastereotopic_sites
    except ImportError:  # released versions prior to the screen
        _diastereotopic_sites = None
    errors = []
    hits = patterns = resolved = flagged = 0
    for case, (structure, observed) in CASES.items():
        mol = Chem.MolFromSmiles(structure)
        assert CalcMolFormula(mol) == "C6H13NO3"
        assert len(Chem.FindMolChiralCenters(mol)) == 4
        if _diastereotopic_sites:
            flagged += _diastereotopic_sites(mol) == [7]
        table = kit.predict_h_nmr(mol)
        if model:
            from organic_chemistry_toolkit._local_shifts import _model, _refine
            table = _refine(mol, table, _model(model))
        carbon_h = table[table.splitting != "exchange"]
        assert carbon_h.H.sum() == 9
        shifts = []
        for atom in sorted(set(ATOMS)):
            rows = [r for r in carbon_h.itertuples() if atom in r.atoms]
            expected = sorted(v for i, v in zip(ATOMS, observed) if i == atom)
            if atom == 7:
                resolved += len(rows) == 2 and all(r.H == 1 for r in rows)
                if len(rows) == 1:
                    rows *= 2  # score the one estimate against both observed positions
            assert len(rows) == len(expected)
            for r, value in zip(sorted(rows, key=lambda x: x.ppm), expected):
                shifts.append(r.ppm)
                hits += r.ppm_range[0] <= value <= r.ppm_range[1]
                errors.append(abs(value - r.ppm))
                if atom == 7:
                    patterns += r.splitting == "dd"
        print(case, len(carbon_h), "carbon-bound groups; predicted H6:", shifts[-2:])
    print(f"{kit.__version__}: {hits}/{len(errors)} in range; MAE {mean(errors):.3f} ppm; "
          f"H6 pairs separated {resolved}/3; H6 dd labels {patterns}/6")
    if _diastereotopic_sites:
        print(f"Separate structural screen: {flagged}/3 H6 pairs flagged")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--model")
    evaluate(parser.parse_args().model)
