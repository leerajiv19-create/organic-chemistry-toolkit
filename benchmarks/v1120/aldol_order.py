"""Generated metamorphic checks, not blind or independently keyed questions."""
import random
import sys
from pathlib import Path

from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from organic_chemistry_toolkit import generate_mechanism, predict_reaction, reaction_outcomes


def main():
    rng = random.Random(67)
    count = paths = transfers = 0
    for key, starts in {
        "intramolecular aldol": [
            "O=C[C@H](C)CCCC=O", "CC(=O)CCC[C@H](C)C=O", "CCC(=O)CCCC(=O)C",
            "O=CCCCCCC=O", "CC(C)C(=O)CCCCCC=O", "CC(=O)CCC(=O)CC",
            "CC(=O)CCC1(C)C(=O)CCCC1=O", "CC(=O)C(C(=O)OCC)CCC(C)=O",
            "CC(=O)C(C(=O)OCC)C(c1ccccc1)CC(=O)c1ccccc1",
        ],
        "NaNH2": [f"CCC[C{a}H]({x})[C{b}H](C)C(=O)CC"
                  for a in ("@", "@@") for b in ("@", "@@") for x in ("Cl", "Br", "I")],
        "DCl": ["C=C/C=C/CC", "C1=CC=CCC1", r"C/C=C/C=C\C", "C=C(C)C=CC(C)C"],
        "HOAc": ["CC(C)C(C)(Br)CC", "CC(C)(C)[C@](C)(OS(=O)(=O)c1ccc(C)cc1)/C=C/C(C)(C)C"],
    }.items():
        for start in starts:
            m = Chem.MolFromSmiles(start)
            order = list(range(m.GetNumAtoms()))
            for trial in range(5):
                s = Chem.MolToSmiles(Chem.RenumberAtoms(m, order), canonical=False)
                report = predict_reaction(s, key)
                rows = report["candidates"]
                assert len(rows) and not report["excluded"] and not report["favored_groups"], s
                results = (set(zip(rows.template, rows.products)), set(report["preferred_elimination"]))
                if not trial:
                    reference = results
                assert results == reference, (s, reference, results)
                for e in report["audit"]["independent"]:
                    assert e["mechanism"] == "pass" and e["status"] != "fail", (s, e)
                if key == "intramolecular aldol":
                    for stage in (" addition", " condensation"):
                        expected = set(reaction_outcomes(s, key + stage)["outcomes"])
                        assert expected == set(rows[rows.template == key + stage].products), s
                steps = generate_mechanism(s, key, show=False)["steps"]
                assert steps.path.nunique() == len(rows) and steps.independent_electrons.eq("pass").all(), s
                for _, group in steps.groupby("path"):
                    assert group.before.tolist()[1:] == group.after.tolist()[:-1], s
                count += 1
                paths += len(rows)
                transfers += len(steps)
                rng.shuffle(order)
    print(f"{count} requests; {paths} paths; {transfers} checked steps")


if __name__ == "__main__":
    main()
