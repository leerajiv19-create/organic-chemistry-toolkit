"""Check the frozen first run and optionally compare the post-review reader."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem


ROOT = Path(__file__).parent
ARCHIVE = Path("test problems + data/Exams/CU3451")
FROZEN = "142a8677616f475377a8db206dab9f06b1760cd7ca66e742826e433a60cbca3f"

# Mappings from visual review. Missing rows are misses, not supplied inputs.
BLANKS = {1: ("8A", "8B", "10A"), 2: ("4B", "6A", "6B", "6C"),
          3: ("3", "5A", "5B", "5C", "5D", "5E", "5F"), 4: ("3a", "4a", "4c", "4e", "4g")}
ROWS = {(2, 8): ["6A", "6B", "6C"], (3, 3): [None, None], (3, 4): ["3"],
        (4, 5): ["4a", "4c", "4e", "4g"]}
INPUTS = {(2, "6A"): "C=CCCCCCC", (2, "6B"): "CC=C(C)C", (2, "6C"): "CC=C(C)C",
          (3, "5A"): "CC(C)(C)Br", (3, "5B"): "CI", (3, "5C"): "CCC(C)(C)Br",
          (3, "5D"): "C1=CCC(OS(=O)(=O)c2ccc(C)cc2)C1", (3, "5E"): "CCCCCBr", (3, "5F"): "CC(I)C",
          (4, "4a"): "C=CC(C)(C)C", (4, "4c"): "CC=C1CCCC1"}
ANSWERS = {
    (2, "6A"): ("O3/Me2S", "CH2Cl2", [("CCCCCCC=O", "C=O")]),
    (2, "6B"): ("O3/Me2S", "CH2Cl2", [("CC=O", "CC(=O)C")]),
    (2, "6C"): ("O3/H2O2", "CH2Cl2", [("CC(=O)O", "CC(=O)C")]),
    (3, "5A"): ("NaOEt", "EtOH", [("C=C(C)C",)]),
    (3, "5B"): ("KOtBu", "tBuOH", [("COC(C)(C)C",)]),
    (3, "5C"): ("EtOH", "EtOH", [("CCOC(C)(C)CC",), ("CC=C(C)C",), ("C=C(C)CC",)]),
    (3, "5D"): ("KCN", "ethanol-water", [("N#CC1CC=CC1",)]),
    (3, "5E"): ("KOtBu", "tBuOH", [("C=CCCC",), ("CCCCCOC(C)(C)C",)]),
    (3, "5F"): ("NaOEt", "EtOH", [("C=CC",), ("CCOC(C)C",)]),
    (4, "4c"): ("BH3", "", [("C[C@H](O)C1CCCC1",), ("C[C@@H](O)C1CCCC1",)]),
}


def groups(values):
    return {tuple(sorted(map(Chem.CanonSmiles, group))) for group in values}


def score(papers, *, current=False):
    mapped, filled, exact = set(), set(), set()
    unmatched = 0
    for i, paper in enumerate(papers, 1):
        assert paper["paper"] == f"51HYF10ex{i}"
        for page in paper["pages"]:
            rows = [r for r in page["entries"] if r["label"].startswith("Reaction row ")]
            labels = ROWS.get((i, page["page"]), [])
            if current and (i, page["page"]) == (3, 6):
                labels = BLANKS[3][1:]
            assert len(labels) == len(rows), "New row layout: review manually"
            for label, row in zip(labels, rows):
                if label is None:
                    unmatched += 1
                    continue
                case = i, label
                assert label in BLANKS[i] and case not in mapped
                mapped.add(case)
                data = dict(line.split(": ", 1) for line in row["draft"].splitlines())
                if data["Substrate"]:
                    assert case in INPUTS, ("Review new fill", case)
                    assert Chem.CanonSmiles(data["Substrate"]) == Chem.CanonSmiles(INPUTS[case])
                    filled.add(case)
                if "products" not in row:
                    continue
                assert case in filled
                reagent, solvent, expected = ANSWERS[case]
                assert (data["Reagent"], data.get("Solvent", "")) == (reagent, solvent)
                assert groups(row["products"]) == groups(row["displayed"]) == groups(expected)
                if i == 3:
                    assert data.get("Temperature") == {"5C": "25", "5F": "55"}.get(label)
                    assert data["Request"] == "major product"
                    assert row["replay"] == "complete"
                    supported = label in {"5A", "5B", "5D"}
                    assert groups(row["favored"]) == (groups(expected) if supported else set())
                    assert row["state"] == ("Calculated" if supported else "Limited")
                else:
                    assert not row["favored"]
                exact.add(case)
    print(sum(map(len, BLANKS.values())), "blanks;", len(mapped), "detected;", unmatched,
          "off-target;", len(filled), "exact substrates; exact full and displayed:", sorted(exact))
    return exact


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--current", action="store_true")
    args = parser.parse_args()
    raw = (ROOT / "f10_first.json").read_bytes()
    assert sha256(raw).hexdigest() == FROZEN
    papers = json.loads(raw)["papers"]
    files = []
    with (ROOT / "archive-inventory.csv").open(encoding="utf8") as stream:
        for row in csv.DictReader(stream):
            if row["paper"].startswith("51HYF10"):
                file, = (ARCHIVE / row["role"]).glob(row["paper"] + "*.pdf")
                assert sha256(file.read_bytes()).hexdigest() == row["sha256"]
                files.append(file)
                if row["role"] == "Papers":
                    paper, = (p for p in papers if p["paper"] == row["paper"])
                    assert paper["sha256"] == row["sha256"] and len(paper["pages"]) == int(row["pages"])
    assert len(files) == 8 and score(papers) == {(4, "4c")}
    if args.current:
        from blind_f10 import scan
        assert score([scan(ARCHIVE / "Papers" / (p["paper"] + ".pdf")) for p in papers],
                     current=True) == set(ANSWERS)
