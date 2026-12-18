"""Post-key replay from source with the original request."""
import runpy
import sys

from score import HERE, score, verify

sys.path.insert(0, str(HERE.parents[2] / "src"))
from organic_chemistry_toolkit import predict_reaction


if __name__ == "__main__":
    verify()
    requests = runpy.run_path(str(HERE / "freeze.py"))["base"].REQUESTS
    results = {}
    for key, (start, conditions) in requests.items():
        reagent, solvent, second, temperature = conditions
        try:
            r = predict_reaction(start, reagent, solvent, temperature, second, enumerate_faces=True)
        except ValueError as error:
            print(key, error)
            results[key] = dict(candidates=[], favored=[])
        else:
            results[key] = dict(candidates=list(r["candidates"].products), favored=r["favored_groups"])
    print("Post-key source:")
    score(results)
