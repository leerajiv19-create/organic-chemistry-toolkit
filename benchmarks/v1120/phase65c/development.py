"""Post-key development only. Replay the original inputs without supplying intermediate products."""
import runpy
import sys
from pathlib import Path

from score import EXPECTED, organic_group, score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
from organic_chemistry_toolkit import generate_mechanism, predict_reaction


if __name__ == "__main__":
    runpy.run_path(str(HERE / "score.py"), run_name="__main__")
    requests = runpy.run_path(str(HERE / "freeze.py"))["base"].REQUESTS
    results = {}
    print("Post-key source results:")
    for k, target in EXPECTED.items():
        start, spec = requests[k]
        reagent, medium, partner = (spec, "", None) if isinstance(spec, str) else spec
        args = dict(substrate=start, reagent=reagent, solvent=medium, second=partner, enumerate_faces=True)
        report = predict_reaction(**args)
        results[k] = {"candidates": report["candidates"].products.tolist()}
        for i, products in enumerate(results[k]["candidates"], 1):
            if organic_group(products) != organic_group(target):
                continue
            evidence = report["audit"]["independent"][i-1]
            assert all(evidence[x] == "pass" for x in ("atoms", "charge", "skeleton", "mechanism"))
            steps = generate_mechanism(**args, path_number=i, show=False)["steps"]
            assert not steps.empty and steps.independent_electrons.eq("pass").all()
            assert steps.after.tolist()[:-1] == steps.before.tolist()[1:]
            print(k, "checked steps:", len(steps), "conditional closure:", report["preferred_closure"])
    score(results)
