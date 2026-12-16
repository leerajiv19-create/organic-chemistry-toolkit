"""Trace local Chemistry Steps strict endpoint RDKit warnings without writing scores."""
import logging
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "benchmarks/chemistry_steps")]
import run
from rdkit import Chem, rdBase
from organic_chemistry_toolkit import reactions


def baseline(rule, name):
    """Restore the three original queries in memory for a controlled comparison."""
    if name in ("Lindlar reduction", "dissolving metal reduction"):
        return rule.replace("[CH;!r3;", "[C;!r3;").replace("=[CH:3]", "=[C:3]")
    if name == "Michael addition":
        return rule.replace("[CX4:4][CX4;!H0:5]", "[C:4][C:5]")
    return rule


class Trace(logging.Handler):
    def emit(self, record):
        message = record.getMessage()
        if "Explicit valence" not in message:
            print(message)
            return
        frame = sys._getframe(1)
        stack = []
        while frame and len(stack) < 4:
            if "organic_chemistry_toolkit" in frame.f_code.co_filename:
                stack.append(frame)
            frame = frame.f_back
        site = tuple((f.f_code.co_name, f.f_lineno) for f in stack)
        scope = stack[0].f_locals if stack else {}
        rule = next((f.f_locals["smarts"] for f in stack if "smarts" in f.f_locals), None)
        key = labels.get(rule, rule or scope.get("reaction_name"))
        counts[key] += 1
        if counts[key] <= 2:
            details = {"inputs": tuple(Chem.MolToSmiles(m) for m in scope.get("mols", ()))}
            if "product" in scope:
                idx = int(message.split("#")[1].split()[0])
                atom = scope["product"].GetAtomWithIdx(idx)
                details["atom"] = (atom.GetPropsAsDict(), atom.GetNumExplicitHs(),
                                   [b.GetBondTypeAsDouble() for b in atom.GetBonds()])
            print(key, message, site, rule, details, flush=True)


if __name__ == "__main__":
    print(run.octk.__file__, rdBase.rdkitVersion)
    if "--baseline" in sys.argv:
        sys.argv.remove("--baseline")
        reactions._RETRO_TEMPLATES = [(d, baseline(r, n), n, c) for d, r, n, c in reactions._RETRO_TEMPLATES]
    labels = {r: n for _, r, n, _ in reactions._RETRO_TEMPLATES}
    rdBase.LogToPythonLogger()
    logging.getLogger("rdkit").handlers = [Trace()]
    for line in (run.HERE / "cases.txt").read_text(encoding="utf8").splitlines():
        if not line.startswith("0|") or "-endpoint|" not in line:
            continue
        page, case, _, inputs, operation, expected = line.split("|")
        if sys.argv[1:] and case.split("-")[0] not in sys.argv[1:]:
            continue
        row = dict(page=page, case=case, inputs=inputs, operation=operation, expected=expected)
        counts = Counter()
        run.evaluate(row)
        print(case, row["result"], row["expanded"], row["limited"], counts, flush=True)
