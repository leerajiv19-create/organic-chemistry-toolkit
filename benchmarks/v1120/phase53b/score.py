"""Score only the locked exam 2 predictions. One row per retained subpart."""
import csv
import json
import sys

from rdkit import Chem

from freeze import HERE, digest, verify

LOCK = "b8a469aa1a40ecb6594c3564627915b2bb739add2a09176461d45e6891c22a00"
# Outer tuple: alternative stereoisomers. Inner tuple: simultaneous products.
KEY = {
    "5a": (("O=CCC(=O)C(=O)CC=O", "O=C1CCCC1", "C=O"),),
    "5b": (("c1ccccc1CC(=O)C",),),
    "6b": (("CC[C@H](C)C[C@]1(C)[C@@H](CC)O1",),
           ("CC[C@H](C)C[C@@]1(C)[C@H](CC)O1",)),
    "7b": (("C[C@H]1[C@@H](C)CCC1",),),
    "7c": (("CC(C)(C)[C@H]1C[C@@H](O)[C@H](C)CC1",),),
}


def groups(rows, stereo):
    return {tuple(sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=stereo)
                         for s in row)) for row in rows}


def grade():
    if digest(HERE / "lock.json") != LOCK:
        raise ValueError("Lock changed")
    first = verify()
    held = json.loads((HERE / "screen.json").read_text())["hold"]
    if set(first) - set(held) != KEY.keys():
        raise ValueError("Cohort mismatch")
    for item, rows in KEY.items():
        stereo = not item.startswith("5")
        expected = groups(rows, stereo)
        row = first[item]
        candidates = groups(row["candidates"], stereo)
        favored = groups(row["favored"], stereo)
        major = item.startswith("7")
        yield (item, row["status"], int(expected <= candidates),
               "" if major else int(expected == candidates),
               int(expected == favored) if major else "")


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["item", "status", "all_key_groups_included", "complete_set", "sole_major"])
    writer.writerows(grade())
