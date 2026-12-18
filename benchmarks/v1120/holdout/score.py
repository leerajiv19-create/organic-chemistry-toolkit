"""Score saved groups against manual key transcriptions; RDKit only."""
import csv
import hashlib
import json
from pathlib import Path
import sys

from rdkit import Chem

HERE = Path(__file__).resolve().parent
# Alternatives separated by |, co-products within one outcome by a dot.
KEY = {
    "B9.22a": "CC(C)=CC",
    "B9.22b": "CC(C)=CC",
    "B9.22c": "CCC(C)(C)C=C",
    "B9.23a": "CC=CC",
    "B9.23b": "CC(C)=CCC",
    "B9.23c": "CC=CC=C",
    "B9.23d": "C=CCC",
    "B9.23e": "C1=CC=CCC1",
    "B9.23f": "CC(C)C=CC",
    "B10.31a": "CC(C)(O)C(O)CC",
    "B10.31b": "OCC1(O)CCCCC1",
    "B15.23a": "O=C(O)c1ccccc1.CCO",
    "B15.23c": "O=C(O)CCCCO",
    "B15.25a": "CC(C)OC(=O)c1ccccc1",
    "B15.25b": "CC(=O)OCC",
    "B16.5a": "CC(O)CC",
    "B16.5b": "CC(C)(O)CCC",
    "B16.5c": "CC1(O)CCCCC1",
    "B16.20a": "CC(C)CO",
    "B16.20b": "OC1CCCCC1",
    "B16.20c": "CC(C)(C)C1CCC(O)CC1",
    "B16.20d": "CC(O)c1ccccc1",
    # Literal key: H instead of methyl. Report the carbon-conserving reading separately.
    "S15.1a": "CC[C@H](O)c1ccccc1|CC[C@@H](O)c1ccccc1",
    "S15.1b": "c1ccccc1[C@@](C)([2H])[C@H]([2H])C|c1ccccc1[C@](C)([2H])[C@@H]([2H])C",
    "S15.1c": "O=CC(=O)CCCCC(=O)CCC=O",
    "S15.1d": "CC[C@](C)(O)c1ccccc1|CC[C@@](C)(O)c1ccccc1",
    "S15.1e": "c1ccccc1[C@H](C)[C@H](O)C|c1ccccc1[C@@H](C)[C@@H](O)C",
    "F17.2a": "CC1OCCCC1(C)C",
    "F17.2b": "C=CC(C)(C)CCCO",
    "F17.6a": "COC1(C)CCCCC1|CC1=CCCCC1",
    "F17.6b": "CC1(C)C=CCCC1",
    "F17.6c": "ClC1(C)CCCCC1|CC1=CCCCC1",
    "F17.6d": "C[C@H]1C=CCCC1",
    "F17.6e": "CC1=CCCCC1|C[C@H]1[C@H](OCCC)CCCC1",
}


def canonical(smiles, stereo):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(smiles)
    if not stereo:
        Chem.RemoveStereochemistry(mol)  # preserve isotope labels
    return Chem.MolToSmiles(mol)


def score(row, key):
    def normalize(groups, stereo=False):
        return {canonical(".".join(group), stereo) for group in groups}

    targets = [[s] for s in key.split("|")]
    expected = normalize(targets)
    actual = normalize(row["candidates"])
    favored = normalize(row["favored"])
    case = row["case"]
    result = dict(case=case, key=key, included=expected <= actual,
                  set_equal=expected == actual, favored_alkene=None,
                  stereo_included=None, stereo_set=None)
    if case.startswith(("B9.", "F17.6")):
        # Both prompts specify major elimination product only within alkenes.
        alkene = Chem.MolFromSmarts("[C]=[C]")
        def alkenes(products):
            return {s for s in products if Chem.MolFromSmiles(s).HasSubstructMatch(alkene)}
        target = alkenes(expected)
        if len(target) != 1:
            raise ValueError(case)
        result["favored_alkene"] = alkenes(favored) == target
    if "@" in key:
        exact, found = normalize(targets, True), normalize(row["candidates"], True)
        result.update(stereo_included=exact <= found, stereo_set=exact == found)
    return result


def main():
    manifest = json.loads((HERE / "sha256.json").read_text())
    for filename, digest in manifest["files"].items():
        if hashlib.sha256((HERE / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Frozen input mismatch: {filename}")
    rows = json.loads((HERE / "predictions.json").read_text())
    if [r["case"] for r in rows] != list(KEY):
        raise ValueError("Case mismatch")
    results = [score(r, KEY[r["case"]]) for r in rows]
    if "--save" in sys.argv:
        with (HERE / "scores.csv").open("x", newline="", encoding="utf8") as f:
            writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    for prefix in ("B", "S15", "F17", ("S15", "F17"), ""):
        subset = [r for r in results if r["case"].startswith(prefix)]
        for field in list(results[0])[2:]:
            values = [r[field] for r in subset if r[field] is not None]
            if values:
                print(prefix or "All", field, f"{sum(values)}/{len(values)}")
    disputed = next(r for r in rows if r["case"] == "S15.1a")
    print("Sensitivity only, retained methyl:", score(disputed, KEY["S15.1d"]))


if __name__ == "__main__":
    main()
