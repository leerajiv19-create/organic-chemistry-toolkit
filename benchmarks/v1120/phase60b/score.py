"""Compare locked answers with independently encoded product graphs."""
import csv
import json
import sys

from rdkit import Chem

from freeze import HERE, base, digest

LOCK = "d4078ffb08b481ebbe19cb76206bf1b9f28f907fd097e36f04d7add5a054bd17"
# Q13: test only the condition with a drawn product (0 EtOH; 1 KI).
KEY = {
    "III.13b": (0, "CCOC(C)(C)C"),
    "III.13e": (1, "ICCC(C)(C)C"),
    "III.13h": (1, "ICCC=C"),
    "F.1b": (0, "[O-]C(=O)CCCCC=O"),
    "F.1d": (0, "O=[N+]([O-])c1ccc(NCc2ccccc2)c([N+](=O)[O-])c1"),
    "F.1f": (0, "CCCC(C(C)C)C(=O)C(C)(C)C"),
}
EXCLUDED = {"III.13a": "disputed bridgehead ionization", "III.13g": "no reaction"}


def groups(rows):
    return {tuple(sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)
                         for s in row)) for row in rows}


def grade():
    if digest(HERE / "lock.json") != LOCK:
        raise ValueError("Changed lock")
    first = base.verify()
    held = json.loads((HERE / "screen.json").read_text())["hold"]
    if set(first) - set(held) != KEY.keys() | EXCLUDED.keys():
        raise ValueError("Changed cohort")
    for item, (condition, product) in KEY.items():
        row = first[item][condition]
        expected = groups([[product]])
        yield (item, row["status"], int(expected <= groups(row["candidates"])),
               int(expected == groups(row["favored"])) if item.startswith("F.") else "")


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["item", "status", "included", "sole_major"])
    out.writerows(grade())
