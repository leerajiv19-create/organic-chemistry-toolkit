"""Selected CDCl3 assignments, Gottlieb et al., DOI 10.1021/jo971176v, Tables 1 and 2."""
import organic_chemistry_toolkit as kit

# Input SMILES atom index, measured ppm, multiplicity. Count equivalent sites once.
CASES = {
    "CC(=O)O": [(0, 2.10, "s")],
    "CC(C)=O": [(0, 2.17, "s")],
    "CC#N": [(0, 2.10, "s")],
    "c1ccccc1": [(0, 7.36, "s")],
    "CC(C)(C)O": [(0, 1.28, "s")],
    "ClC(Cl)Cl": [(1, 7.26, "s")],
    "C1CCCCC1": [(0, 1.43, "s")],
    "ClCCCl": [(1, 3.73, "s")],
    "ClCCl": [(1, 5.30, "s")],
    "CCOCC": [(0, 1.21, "t"), (1, 3.48, "q")],
    "CS(C)=O": [(0, 2.62, "s")],
    "O1CCOCC1": [(1, 3.71, "s")],
    "CCO": [(0, 1.25, "t"), (1, 3.72, "q")],
    "CCOC(C)=O": [(0, 1.26, "t"), (1, 4.12, "q"), (4, 2.05, "s")],
    "CCC(C)=O": [(0, 1.06, "t"), (1, 2.46, "q"), (3, 2.14, "s")],
    "CO": [(0, 3.49, "s")],
    "C[N+](=O)[O-]": [(0, 4.33, "s")],
    "CC(C)O": [(0, 1.22, "d"), (1, 4.04, "sept")],
    "Cc1ccccc1": [(0, 2.36, "s")],
    "CCN(CC)CC": [(0, 1.03, "t"), (1, 2.53, "q")],
}


CARBONS = {
    "CC(=O)O": {0: 20.81, 1: 175.99},
    "CC(C)=O": {0: 30.92, 1: 207.07},
    "CC#N": {0: 1.89, 1: 116.43},
    "c1ccccc1": {0: 128.37},
    "CC(C)(C)O": {0: 31.25, 1: 69.15},
    "ClC(Cl)Cl": {1: 77.36},
    "C1CCCCC1": {0: 26.94},
    "ClCCCl": {1: 43.50},
    "ClCCl": {1: 53.52},
    "CCOCC": {0: 15.20, 1: 65.91},
    "CS(C)=O": {0: 40.76},
    "O1CCOCC1": {1: 67.14},
    "CCO": {0: 18.41, 1: 58.28},
    "CCOC(C)=O": {0: 14.19, 1: 60.49, 3: 171.36, 4: 21.04},
    "CCC(C)=O": {0: 7.86, 1: 36.89, 2: 209.56, 3: 29.49},
    "CO": {0: 50.41},
    "C[N+](=O)[O-]": {0: 62.50},
    "CC(C)O": {0: 25.14, 1: 64.50},
    "Cc1ccccc1": {0: 21.46, 1: 137.89, 2: 129.07, 3: 128.26, 4: 125.33},
    "CCN(CC)CC": {0: 11.61, 1: 46.25},
}


def evaluate():
    errors, hits, splits = [], 0, 0
    for smiles, assignments in CASES.items():
        rows = list(kit.predict_h_nmr(smiles).itertuples())
        for atom, shift, split in assignments:
            row, = [r for r in rows if atom in r.atoms]
            lo, hi = row.ppm_range
            errors.append(abs(row.ppm - shift))
            hits += int(lo <= shift <= hi)
            splits += int(row.splitting == split)
            if not lo <= shift <= hi or row.splitting != split:
                print(smiles, atom, shift, split, row.ppm_range, row.splitting)
    print(f"{kit.__version__}: {len(errors)} shifts, {hits} in range, {splits} splitting matches, "
          f"midpoint MAE {sum(errors)/len(errors):.3f} ppm")
    carbon_errors = []
    covered = 0
    for smiles, assignments in CARBONS.items():
        rows = list(kit.predict_c_nmr(smiles).itertuples())
        for atom, shift in assignments.items():
            row, = [r for r in rows if atom in r.atoms]
            lo, hi = row.ppm_range
            carbon_errors.append(abs(row.ppm - shift))
            covered += int(lo <= shift <= hi)
            if not lo <= shift <= hi:
                print(smiles, atom, shift, row.ppm_range)
    print(f"{len(carbon_errors)} carbon shifts, {covered} in range, "
          f"midpoint MAE {sum(carbon_errors)/len(carbon_errors):.3f} ppm")


if __name__ == "__main__":
    evaluate()
