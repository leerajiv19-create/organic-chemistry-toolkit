"""Offline manual probes, separate from the original paired and extension panels."""

import argparse
from collections import Counter
from contextlib import redirect_stdout
import csv
from io import StringIO
from inspect import signature
from importlib import import_module
from pathlib import Path

import organic_chemistry_toolkit as k
from rdkit import Chem
from panels import PANELS


ROOT = Path(__file__).resolve().parent


def measure(metric, s):
    if metric in ("allowed", "motion"):
        return k.pericyclic_rules(*s)[metric]
    if metric == "radical site":
        name, atom = s
        with redirect_stdout(StringIO()):
            sites = k.radical_sites(name)
        return next((row.site for row in sites.itertuples() if atom in row.atoms), None)
    if metric == "isomer count":
        from run import count_stereo
        return count_stereo(s)
    if metric == "enantiomer pairs":
        with redirect_stdout(StringIO()):
            return len(k.stereoisomers(s, return_details=True)["enantiomer_pairs"])
    if metric == "rotation":
        if not hasattr(k, "optical_rotation"):
            return None
        return [k.optical_rotation(x, 1, 0.5) for x in s]
    if metric == "distinct readings":
        angles, fraction = s
        return len({k.optical_rotation(x, 1, fraction) % 360 for x in angles})
    if metric == "CIP":
        with redirect_stdout(StringIO()):
            return k.chirality(s, return_details=True)["centres"]
    if metric == "meso":
        return k.meso_check(s)
    if metric == "chair":
        try:
            table = k.chair_analysis(s, 80)
        except ValueError as exc:
            if "No opposite chair" not in str(exc):
                raise
            if "require_pair" not in signature(k.chair_analysis).parameters:
                return "no opposite chair sampled"
            with redirect_stdout(StringIO()):
                table = k.chair_analysis(s, 80, require_pair=False)
        return table.query("element != 'H' and relative_kcal_mol == 0").sort_values("substituent").position.tolist()
    if metric == "anti":
        from rdkit.Chem.rdMolTransforms import GetDihedralDeg
        from organic_chemistry_toolkit.stereochemistry import _ensemble
        mol, energies = _ensemble(s[0], 30)
        conf = mol.GetConformer(energies[0][0])
        return any(abs(GetDihedralDeg(conf, *ids)) >= 145
                   for ids in mol.GetSubstructMatches(Chem.MolFromSmarts(s[1])))
    if metric == "integrals":
        return sorted(k.predict_h_nmr(s).H.tolist())
    if metric == "nonexchangeable integrals":
        return sorted(k.predict_h_nmr(s).query("splitting != 'exchange'").H.tolist())
    if metric == "aromatic H":
        return int(k.predict_h_nmr(s).query("environment == 'aromatic'").H.sum())
    if metric in ("splitting", "equal J", "H range", "C range"):
        name, atom, *value = s
        if metric == "equal J":
            table = k.predict_h_nmr(name, equal_j=True)
        else:
            table = k.predict_c_nmr(name) if metric == "C range" else k.predict_h_nmr(name)
        row = next(r for r in table.itertuples() if atom in r.atoms)
        if value:
            return bool(row.ppm_range and row.ppm_range[0] <= value[0] <= row.ppm_range[1])
        return row.splitting
    if metric == "guided":
        from run import guided
        return guided(*s)
    if metric == "guided exclusion":
        return not measure("guided", s)
    if metric == "favored":
        return list(k.predict_reaction(*s[:2], second=s[2])["favored"] or ())
    if metric == "aromatic atoms":
        return k.aromaticity(s, return_details=True)["aromatic_atoms"]
    if metric == "connectivity":
        return sorted({Chem.CanonSmiles(p, useChiral=False) for p in measure("candidate", s)})
    if metric == "blocked":
        return k.predict_reaction(*s[:2], second=s[2])["status"] == "no prediction"
    if metric == "dominant":
        return k.protonation_states(*s).iloc[0].SMILES
    if metric == "acid order":
        return k.compare_acidity(s).groupby("compound").midpoint.min().reindex(s).diff().iloc[1:].gt(0).all()
    if metric == "base sites":
        return sorted(k.basic_sites(s).atom.tolist())
    if metric == "aromaticity":
        return k.aromaticity(s, return_details=True)["classification"]
    if metric == "conjugated spans":
        with redirect_stdout(StringIO()):
            return sorted(len(group) for group in k.conjugation(s, return_details=True)["systems"])
    if metric in ("tautomer inclusion", "retained tautomer"):
        options = {}
        if metric == "retained tautomer" and "retain_stereo" in signature(k.tautomers).parameters:
            options["retain_stereo"] = True
        with redirect_stdout(StringIO()):
            return k.tautomers(s, return_details=True, **options)["smiles"]
    if metric == "resonance count":
        with redirect_stdout(StringIO()) as output:
            k.resonance(s)
        return int(output.getvalue().splitlines()[0].split(":")[-1])
    if metric in ("electrophile", "nucleophile"):
        with redirect_stdout(StringIO()) as output:
            k.reactive_sites(s)
        return sorted({int(line.split()[-1]) for line in output.getvalue().splitlines()
                       if line.startswith("Potential " + metric + ":")})
    if metric == "arrows":
        with redirect_stdout(StringIO()):
            return list(k.mechanism_arrows(*s, show=False).itertuples(index=False, name=None))
    if metric == "candidate":
        return sorted({p for group in k.predict_reaction(*s[:2], second=s[2])["candidates"].products
                       for p in group})
    if metric == "two-pass reductions":
        def reduce(x):
            return {p for group in k.predict_reaction(x, "NaBH4")["candidates"].products for p in group}
        first = reduce(s)
        return sorted(first.union(*(reduce(x) for x in first)))
    if metric == "carbon range includes 110":
        return any(lo <= 110 <= hi for lo, hi in k.predict_c_nmr(s).ppm_range)
    if metric == "groups":
        with redirect_stdout(StringIO()) as output:
            k.functional_groups(s)
        return sorted(line.split(":")[0] for line in output.getvalue().splitlines())
    if metric == "carbon signals":
        return len(k.predict_c_nmr(s))
    if metric == "vinyl doublets":
        return len(k.predict_h_nmr(s).query("environment == 'vinyl' and splitting == 'd' and H == 1"))
    if metric == "carbon-bound H":
        return int(k.predict_c_nmr(s).eval("C * attached_H").sum())
    if metric == "name":
        return k.structure_name(s)["name"]
    if metric == "nominal mass":
        return round(k.verify_smiles(s)["exact_mass"])
    if metric == "derived reduced mass":
        a, b = [round(k.verify_smiles(x)["exact_mass"]) for x in s]
        return round(a*b/(a+b), 2)
    if metric in ("formula", "valence_electrons"):
        return k.verify_smiles(s)[metric]
    if metric == "balanced":
        return k.check_balance(*s)["balanced"]
    if metric == "hybridization" or metric == "lone_pairs" or metric == "hetero_bond_order":
        return [a[metric] for a in k.hybridization(s, return_details=True)["atoms"]]
    raise KeyError(metric)


def run(batch="phase2"):
    rows = []
    with (ROOT / "manual-index.csv").open(encoding="utf8") as stream:
        pages = {f"{r['chapter']}.{r['problem']}": r["pdf_start"] for r in csv.DictReader(stream)}

    def check(problem, metric, s, expected):
        if metric == "guided" and any(op not in k.reaction_registry for op, _ in s[1]):
            rows.append([f"S{pages[problem]} {problem}", metric, s, expected, "missing template", "unsupported"])
            return
        try:
            actual = measure(metric, s)
            passed = set(expected) <= set(actual) if metric == "groups" else expected == actual
            if metric in ("candidate", "guided", "connectivity", "tautomer inclusion", "retained tautomer", "favored"):
                passed = Chem.CanonSmiles(expected) in actual
            if metric == "dominant":
                passed = Chem.CanonSmiles(expected) == Chem.CanonSmiles(actual)
            status = "match" if passed else "review"
            if metric == "rotation" and actual is None:
                status = "unsupported"
        except TypeError as exc:
            if not any(f"unexpected keyword argument '{key}'" in str(exc) for key in ("return_details", "equal_j")):
                raise
            actual, status = "option unavailable" if metric == "equal J" else "image only", "unsupported"
        rows.append([f"S{pages[problem]} {problem}", metric, s, expected, actual, status])

    if batch not in PANELS:
        raise ValueError(f"Unknown panel: {batch}")
    if batch.startswith("chapters"):
        import_module(batch.replace("-", "_")).cases(check)
        return rows
    if batch == "carbonyl":
        check("5.1", "electrophile", "O=C1CCC1", [1])
        check("5.1", "electrophile", "CO[CH+]OC", [2])
        check("5.1", "electrophile", "CSCl", [1])
        check("5.2", "nucleophile", "CC#[C-]", [2])
        check("5.2", "nucleophile", "NN", [0, 1])
        check("5.2", "nucleophile", "COP(OC)OC", [2])
        check("5.3", "balanced", (["[OH-]", "CC(O)(Cl)C"], ["O", "CC(C)=O", "[Cl-]"]), True)
        check("5.4", "balanced", (["[O-]C(O)c1ccccc1", "O=Cc1ccccc1"],
                                  ["O=C(O)c1ccccc1", "[O-]Cc1ccccc1"]), True)
        check("5.5", "arrows", ("CCCI.[OH-]", "SN2"), [(4, 2, 2), ((2, 3), 3, 2)])
        check("5.5", "candidate", ("CCCI", "NaOH", None), "CCCO")
        check("5.6", "electrophile", "CC(=[NH2+])C", [1])
        check("5.7", "nucleophile", "Nc1ccccc1", [0])
        check("5.7", "nucleophile", "CSC", [1])
        check("5.7", "electrophile", "CI", [0])
        check("5.8", "lone_pairs", "CSC", [0, 2, 0])
        check("5.9", "balanced", (["O=C([O-])C(Br)C(Br)c1ccccc1"],
                                  ["BrC=Cc1ccccc1", "[Br-]", "O=C=O"]), True)
        check("6.2", "hybridization", "O=C1CC1", ["SP2", "SP2", "SP3", "SP3"])
        check("6.2", "hybridization", "OC1(O)CC1", ["SP3"] * 5)
        check("6.3", "arrows", ("CC=O.[C-]#N", "carbonyl addition"), [(3, 1, 2), ((1, 2), 2, 2)])
        check("6.4", "two-pass reductions", "CC(=O)c1ccc(CCC=O)cc1",
              sorted(Chem.CanonSmiles(x) for x in ("CC(O)c1ccc(CCC=O)cc1", "CC(=O)c1ccc(CCCO)cc1",
                                                    "CC(O)c1ccc(CCCO)cc1")))
        check("6.5", "balanced", (["O=C1C(=O)C(=O)c2ccccc21", "O"], ["O=C1C(O)(O)C(=O)c2ccccc21"]), True)
        check("6.6", "groups", "CC1(O)CC(C)(C)CO1", ["Hemiacetal"])
        check("6.6", "carbon range includes 110", "CC1(O)CC(C)(C)CO1", True)
        check("6.7", "groups", "OC1CCCCO1", ["Hemiacetal"])
        check("6.7", "groups", "OC1(OC2CCCCC2)CCCCC1", ["Hemiacetal"])
        check("6.8", "candidate", ("O=CC(Cl)(Cl)Cl", "NaBH4", None), "OCC(Cl)(Cl)Cl")
        check("6.9", "balanced", (["CC=O", "Cl"], ["CC(O)Cl"]), True)
        check("6.10", "candidate", ("CCC(C)=O", "Grignard", "CC[Mg]Br"), "CCC(C)(O)CC")
        return rows

    # Supplied structures, including representative fragments and valid alternatives.
    check("2.1", "groups", "CC(=O)CCCCC(=O)O", ["Carboxylic acid", "Ketone"])
    check("2.2", "groups", "CCOC(=O)C1=CC(OC(CC)CC)C(NC(C)=O)C(N)C1",
          ["Alkene", "Amide", "Amine", "Ester", "Ether"])
    check("2.3", "groups", "COC1OCCC1", ["Acetal"])
    check("2.3", "groups", "OC1OCCC1", ["Hemiacetal"])
    check("2.4", "hybridization", "CC#CC=C", ["SP3", "SP", "SP", "SP2", "SP2"])
    check("2.5", "name", "C1=CC=CC=C1", "benzene")
    check("2.6", "name", "O1CCOCC1", "1,4-dioxane")
    check("2.7", "hetero_bond_order", "O1CCOCC1", [None, 1, 1, None, 1, 1])
    check("2.8", "groups", "C=CC(=O)NCCC#N", ["Alkene", "Amide", "Nitrile"])
    for s, group in [("CCOC(C)=O", "Ester"), ("COCCl", "Ether"), ("CCCCC#N", "Nitrile"),
                     ("CC(=O)Nc1ccc(O)cc1", "Phenol")]:
        check("2.9", "groups", s, [group])
    for s in ["O=C1CCCN1", "CCOCC#N", "CC(O)CC#N", "C#CC(O)CN", "C=CC(=O)NC", "CC=CC(N)=O"]:
        check("2.10", "formula", s, "C4H7NO")
    check("3.2", "carbon signals", "CCOC(=O)c1ccccc1", 7)
    check("3.3", "carbon-bound H", "O=C(O)c1cc(C(=O)O)c2c(n1)C(=O)C(=O)c1cc(C(=O)O)[nH]c1-2", 2)
    for pair, mass in [(("[O]", "[H]"), 0.94), (("[O]", "[2H]"), 1.78), (("[S]", "[H]"), 0.97)]:
        check("3.5", "derived reduced mass", pair, mass)
    check("3.6", "groups", "OCCC#N", ["Alcohol", "Nitrile"])
    check("3.6", "groups", "C=CC(N)=O", ["Alkene", "Amide"])
    check("3.8", "carbon signals", "CC(=O)NC(C)(C)C", 4)
    check("3.8", "nominal mass", "CC(=O)NC(C)(C)C", 115)
    for s, n in [("C1C2CC3CC1CC(C2)C3", 2), ("O=C1C=CC(=O)C=C1", 2),
                 ("c1ccc2ccccc2c1", 3), ("OCCN(CCO)CCO", 2),
                 ("O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O", 3)]:
        check("3.9", "carbon signals", s, n)
    for s, mass in [("CC(C)(C)c1ccc(C(C)(C)C)cc1", 190),
                    ("CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1", 246)]:
        check("3.10", "carbon signals", s, 4)
        check("3.10", "nominal mass", s, mass)
    check("4.1", "balanced", (["[Na]", "[Na]", "ClCl"], ["[Na+]", "[Na+]", "[Cl-]", "[Cl-]"]), True)
    check("4.2", "lone_pairs", "O", [2])
    check("4.3", "valence_electrons", "[He].[He+]", 3)
    check("4.4", "valence_electrons", "[Li+].[H-]", 2)
    check("4.5", "hybridization", "C1CCC=C1C#N", ["SP3", "SP3", "SP3", "SP2", "SP2", "SP", "SP"])
    check("4.5", "hybridization", "CC=C=O", ["SP3", "SP2", "SP", "SP2"])
    check("4.5", "hybridization", "CC(C)=CC(C)=O", ["SP3", "SP2", "SP3", "SP2", "SP2", "SP3", "SP2"])
    check("4.6", "hybridization", "C=C=C", ["SP2", "SP", "SP2"])
    check("4.6", "hybridization", "O=C=O", ["SP2", "SP", "SP2"])
    check("4.7", "hybridization", "[N-]=[N+]=[N-]", ["SP2", "SP", "SP2"])
    for s, pairs in [("O", [2]), ("CC(C)=O", [0, 0, 0, 2]), ("N#N", [1, 1])]:
        check("4.8", "lone_pairs", s, pairs)
    check("40.9", "vinyl doublets", "O=C1C=CC(C)(C)C1", 2)
    return rows


def compare_snapshot(path, rows):
    """Reject changed questions; count improvements and identify lost matches."""
    with path.open(encoding="utf8", newline="") as stream:
        saved = list(csv.DictReader(stream))
    if len(saved) != len(rows):
        raise ValueError(f"{path.name}: {len(saved)} saved checks, {len(rows)} now. Use a new panel label.")
    gained, lost = 0, []
    for line, (old, new) in enumerate(zip(saved, rows), 2):
        for field, value in zip(("reference", "metric", "input", "expected"), new[:4]):
            if old[field] != str(value):
                raise ValueError(f"{path.name}:{line}: {field} changed. Use a new panel label.")
        if old["status"] == "match" and new[-1] != "match":
            lost.append(f"{path.name}:{line} {new[0]} {new[1]}")
        if old["status"] != "match" and new[-1] == "match":
            gained += 1
    print(f"{path.name}: {gained} gained, {len(lost)} lost")
    return lost


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--baseline", action="store_true")
    mode.add_argument("--verify", action="store_true", help="Compare with saved results without writing CSVs.")
    parser.add_argument("--batch", choices=PANELS)
    args = parser.parse_args()
    if args.verify:
        losses = []
        for batch in ([args.batch] if args.batch else PANELS):
            losses.extend(compare_snapshot(ROOT / f"{PANELS[batch]}-results.csv", run(batch)))
        if losses:
            raise SystemExit("Lost matches:\n" + "\n".join(losses))
        raise SystemExit(0)
    batch = args.batch or "phase2"
    rows = run(batch)
    label = PANELS[batch]
    path = ROOT / (label + ("-baseline.csv" if args.baseline else "-results.csv"))
    if not args.baseline:
        for snapshot in (ROOT / f"{label}-baseline.csv", path):
            if snapshot.exists():
                losses = compare_snapshot(snapshot, rows)
                if losses:
                    raise SystemExit("Results not overwritten. Lost matches:\n" + "\n".join(losses))
    with path.open("x" if args.baseline else "w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["reference", "metric", "input", "expected", "actual", "status"])
        writer.writerows(rows)
    print(Counter(r[-1] for r in rows))
    for row in rows:
        if row[-1] != "match":
            print(row)
