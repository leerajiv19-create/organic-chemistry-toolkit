"""Score the locked feature products against the separate instructor key."""
import csv
import json
import sys

from rdkit import Chem

from freeze import HERE, MAJOR, REQUESTS, STEREO, digest, verify

LOCK = "e2c1c1e5c755193edec194536572c60b1b95152ef4a0a0e6b087d940192bb15b"
KEY = {
    "3e": "OCCC(C)CCO",
    "10c": "OCCCC(O)C",
    "16a": "COC(=O)C1CC(O)CCC1",
    "16d": "C1CCCC1C(O)(CC)CC",
    "16e": "CC(C)CC(=O)O",
    "16g": "C[C@H]1C[C@H](Br)CCC1",
    "62e": "CCCC=O",
    "68c": "O=C1CCCC1",
    "78b": "CC1(C)CCCC(Br)(Br)C1=O",
    "78c": "CCCCC=O",
    "78g": "COC(=O)C1CCCCC12OCCO2",
    "81b": "O=C(O)CCCNc1ccccc1",
    "81g": "O=C1C(C)CCC(C)O1",
    "87c": "O=C(O)CC[C@H](c1ccccc1)CO",
    "87f": "O1C[C@@H](c2ccccc2)CCC1=O",
    "88i": "CC(C)C(=O)N(C)C",
    "88k": "O=C(O)CC(c1ccccc1)CC(=O)O",
    "94b": "O=C(OCc1ccccc1)c1ccccc1",
    "95a": "O1CC(C)(C)[C@H](C)C1=O",
    "95b": "c1ccc2c(c1)C[N+](CC)(CC)C2",
    "101c": "O=CCc1cccc(C(O)CC)c1",
    "101g": "COC(=O)C(C(C)C)C(=O)CC(C)C",
    "102m": "OC/C(C)=C\\C(C=O)CCO",
}


def groups(rows, stereo=False):
    return {tuple(sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=stereo)
                         for s in row)) for row in rows}


def grade():
    if digest(HERE / "lock.json") != LOCK:
        raise ValueError("Lock changed")
    first = verify()
    held = json.loads((HERE / "screen.json").read_text())["hold"]
    if first.keys() != REQUESTS.keys() or set(first) - set(held) != KEY.keys():
        raise ValueError("Cohort mismatch")
    for item, answer in KEY.items():
        row = first[item]
        expected = [(answer,)]
        stereo = item in STEREO
        candidates = row["candidates"]
        yield (item, row["trace"][-1].get("status", "error"),
               int(groups(expected) <= groups(candidates)),
               int(groups(expected, True) <= groups(candidates, True)) if stereo else "",
               int(groups(expected, stereo) == groups(row["favored"], stereo)) if item[:-1] in MAJOR else "")


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["item", "status", "connectivity_included", "exact_stereo_included", "sole_favored"])
    rows = list(grade())
    writer.writerows(rows)
    for col in list(zip(*rows))[2:]:
        valid = [x for x in col if x != ""]
        print(f"{sum(valid)}/{len(valid)}", file=sys.stderr)
