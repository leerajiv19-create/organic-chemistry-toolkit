"""Post-key source rerun using the frozen requests and singleton scoring rules."""
import sys

from freeze import ROOT, REQUESTS, STEREO, MAJOR
from score import KEY, grade, groups

sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import predict_reaction


def run(item):
    start, *requests = REQUESTS[item]
    candidates = favored = [(start,)]
    for request in requests:
        for step in request.split("|") if isinstance(request, str) else [request]:
            before, selected = candidates, favored
            candidates, favored = [], []
            for substrate, in before:
                reagent, solvent, partner, temp = ((step, "", None, None) if isinstance(step, str)
                                                  else (*step, None, None)[:4])
                if partner and partner.startswith("*"):
                    substrate, partner = partner[1:], substrate
                try:
                    result = predict_reaction(substrate, reagent, solvent, temp, partner, enumerate_faces=True)
                except ValueError as exc:
                    if not str(exc).startswith("Unsupported reagent"):
                        raise
                    continue
                candidates.extend(result["candidates"].products)
                if (substrate,) in selected:
                    favored.extend(result["favored_groups"])
                for check in result["audit"]["independent"]:
                    if check["status"] == "fail":
                        print(item, "endpoint discrepancy", check)
    expected = [(KEY[item],)]
    stereo = item in STEREO
    return (int(groups(expected) <= groups(candidates)),
            int(groups(expected, True) <= groups(candidates, True)) if stereo else "",
            int(groups(expected, stereo) == groups(favored, stereo)) if item[:-1] in MAJOR else "")


if __name__ == "__main__":
    rows = []
    for item, _, *old in grade():
        current = run(item)
        print(item, old, "->", current)
        rows.append(current)
    for col in zip(*rows):
        values = [v for v in col if v != ""]
        print(f"{sum(values)}/{len(values)}")
