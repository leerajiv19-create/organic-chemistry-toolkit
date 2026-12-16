"""Secondary comparison on BMRB metabolomics assignments. Possible database overlap."""

import argparse
from collections import defaultdict, Counter
import csv
import math
from pathlib import Path

from rdkit import Chem, rdBase

from organic_chemistry_toolkit import predict_c_nmr, predict_h_nmr
from organic_chemistry_toolkit._local_shifts import _model, _refine


def _tables(folder, table):
    grouped = defaultdict(list)
    with (folder / (table + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            grouped[row["Entry_ID"], row["Comp_ID"]].append(row)
    return grouped


def _structure(atoms, bonds, smiles):
    # Join by deposited atom names, never by SMILES order.
    rw = Chem.RWMol()
    ids = {}
    for row in atoms:
        label = row["Atom_ID"]
        if label in ids or row["Charge"] not in ("", "0", "1", "-1"):
            return
        atom = Chem.Atom(row["Type_symbol"].capitalize())
        atom.SetFormalCharge(int(row["Charge"] or 0))
        atom.SetProp("_label", label)
        ids[label] = rw.AddAtom(atom)
    orders = dict(SING=Chem.BondType.SINGLE, DOUB=Chem.BondType.DOUBLE,
                  TRIP=Chem.BondType.TRIPLE, AROM=Chem.BondType.AROMATIC)
    for row in bonds:
        rw.AddBond(ids[row["Atom_ID_1"]], ids[row["Atom_ID_2"]], orders[row["Value_order"]])
    Chem.SanitizeMol(rw)
    mol = Chem.RemoveHs(rw)
    if len(Chem.GetMolFrags(mol)) != 1:
        return
    for row in smiles:
        reference = Chem.MolFromSmiles(row["String"])
        if reference and Chem.MolToSmiles(reference, False) == Chem.MolToSmiles(mol, False):
            # No arbitrary stereo transfer between equivalent atoms.
            return rw, mol, ids


def evaluate(folder, model):
    tables = [_tables(folder, name) for name in ("Chem_comp_atom", "Chem_comp_bond", "Chem_comp_SMILES")]
    stats = Counter()
    with rdBase.BlockLogs():
        for key, rows in _tables(folder, "Atom_chem_shift").items():
            stats["components"] += 1
            try:
                result = _structure(*(t[key] for t in tables))
            except (KeyError, ValueError, RuntimeError):
                continue
            if not result:
                continue
            stats["verified graphs"] += 1
            raw, mol, ids = result
            for kind, isotope, predict in (("H", "1", predict_h_nmr), ("C", "13", predict_c_nmr)):
                observed = []
                for r in rows:
                    if (r["Atom_type"] != kind or r["Atom_isotope_number"] != isotope
                            or r["Ambiguity_code"] != "1" or not r["Val"] or r["Atom_ID"] not in ids):
                        continue
                    atom = raw.GetAtomWithIdx(ids[r["Atom_ID"]])
                    if atom.GetSymbol() != kind or not math.isfinite(float(r["Val"])):
                        continue
                    if kind == "H":
                        if atom.GetDegree() != 1:
                            continue
                        atom = atom.GetNeighbors()[0]
                    if atom.GetSymbol() == "C":
                        observed.append((atom.GetProp("_label"), float(r["Val"])))
                if not observed:
                    continue
                stats[kind + " components"] += 1
                frame = predict(mol)
                for name, table in (("rule", frame), ("local", _refine(mol, frame, model))):
                    pred = {mol.GetAtomWithIdx(i).GetProp("_label"): row.ppm
                            for row in table.itertuples() for i in row.atoms}
                    k = kind + " " + name
                    for atom, value in observed:
                        if atom in pred and math.isfinite(pred[atom]):
                            stats[k + " n"] += 1
                            stats[k + " total"] += abs(value - pred[atom])
                        else:
                            stats[k + " missing"] += 1
    print(stats)
    for k in ("H rule", "H local", "C rule", "C local"):
        if stats[k + " n"]:
            print(k, "MAE", round(stats[k + " total"]/stats[k + " n"], 4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("model")
    args = parser.parse_args()
    evaluate(args.folder, _model(args.model))
