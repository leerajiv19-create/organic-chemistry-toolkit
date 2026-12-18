"""Post-key source replay. No expected structures supplied to the predictor."""
import runpy
import sys
from pathlib import Path

from score import EXPECTED, GEOMETRY, identities, score, verify

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
from organic_chemistry_toolkit import generate_mechanism, predict_reaction


if __name__ == "__main__":
    verify()
    requests = runpy.run_path(str(HERE / "freeze.py"))["base"].REQUESTS
    results = {}
    checked = conditional = 0
    for k in EXPECTED:
        start, spec = requests[k]
        reagent, solvent = (spec, "") if isinstance(spec, str) else spec
        try:
            report = predict_reaction(start, reagent, solvent, enumerate_faces=True)
        except ValueError as error:
            print(k, error)
            results[k] = {"candidates": []}
        else:
            results[k] = {"candidates": report["candidates"].products.tolist()}
            if k in GEOMETRY:
                conditional += identities(report["preferred_elimination"], True) == identities([EXPECTED[k]], True)
            for i, group in enumerate(results[k]["candidates"], 1):
                if not identities([group], k in GEOMETRY) <= identities([EXPECTED[k]], k in GEOMETRY):
                    continue
                e = report["audit"]["independent"][i-1]
                assert all(e[x] == "pass" for x in ("atoms", "charge", "skeleton", "mechanism"))
                if k in GEOMETRY:
                    assert e["stereo"] == "pass"
                steps = generate_mechanism(start, reagent, solvent=solvent, enumerate_faces=True,
                                           path_number=i, show=False)["steps"]
                assert len(steps) and steps.independent_electrons.eq("pass").all()
                assert steps.before.tolist()[1:] == steps.after.tolist()[:-1]
                checked += len(steps)
    print("Post-key source:")
    score(results)
    print("Conditional anti preferences:", conditional, "checked keyed steps:", checked)
