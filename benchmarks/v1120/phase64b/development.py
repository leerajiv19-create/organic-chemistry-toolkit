"""Post-key source rerun; verify the archived lock before comparing groups."""
import runpy
import sys
from pathlib import Path

from score import EXPECTED, group, main

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from organic_chemistry_toolkit import predict_reaction


if __name__ == "__main__":
    main()
    base = runpy.run_path(str(Path(__file__).with_name("freeze.py")))["base"]

    print("Post-key development:")
    for item, expected in EXPECTED.items():
        substrate, reagent = base.REQUESTS[item]
        report = predict_reaction(substrate, reagent, enumerate_faces=True)
        candidates = list(map(group, report["candidates"].products))
        favorites = list(map(group, report["favored_groups"]))
        target = group(expected)
        print(item, "included:", target in candidates, "equal:", candidates == [target],
              "sole favored:", favorites == [target] if item.startswith("F") else "N/A")
