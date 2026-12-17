"""Frozen structural challenges. Run with --output NEW.csv; see challenges.md."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase

import organic_chemistry_toolkit as kit


# In guided checks each operation consumes the preceding structure and optionally
# a stock partner by zero-based index. The final expected product is the target.
# The autonomous search gets only the target, stock and step budget.
ALK = "acetylide alkylation"
METAL = "Grignard formation"
ADD = "Grignard addition"
MASK = "cyclic acetal protection"
FREE = "cyclic acetal deprotection"
P = "CC(O[Si](C)(C)C(C)(C)C)CC"
AR = "CC1(c2cccc({})c2)OCCO1"
HAND = "C[C@H](F)C/C=C\\CC"
CASES = (
    ("B7.28b", 3, "CC/C=C\\CC", ("C#C", "CCBr"),
     ((ALK, "C#CCC", 1), (ALK, "CCC#CCC", 1), ("Lindlar reduction",))),
    ("B7.28c", 2, "C=CC", ("C#C", "CBr"),
     ((ALK, "C#CC", 1), ("alkyne partial hydrogenation",))),
    ("B7.28e", 2, "CCCCC=O", ("C#C", "CCCBr"),
     ((ALK, "C#CCCC", 1), ("terminal alkyne hydroboration",))),
    ("B7.28f", 3, "CC(Br)C", ("C#C", "CBr"),
     ((ALK, "C#CC", 1), ("alkyne partial hydrogenation", "C=CC"),
      ("alkene hydrohalogenation",))),
    ("B9.66a", 2, "C1CC[C@H]2O[C@H]2C1", ("BrC1CCCCC1",),
     (("dehydrohalogenation", "C1=CCCCC1"), ("epoxidation",))),
    ("B9.66c", 2, "O=CCC1CCCCC1", ("C=CC1CCCCC1",),
     (("terminal alkene hydroboration", "OCCC1CCCCC1"), ("PCC primary alcohol oxidation",))),
    ("B9.66d", 3, "CCCCC1CCCCC1", ("C=CC1CCCCC1", "C#C"),
     (("anti-Markovnikov HBr addition", "BrCCC1CCCCC1"),
      (ALK + ":reverse", "C#CCCC1CCCCC1", 1), ("alkyne complete hydrogenation",))),
    ("B16.93a", 4, "CC(O)CC(C)(C)O", ("CC(O)CC(=O)OC", "C[Mg]Br"),
     (("TBS alcohol protection", P + "(=O)OC"),
      ("ester Grignard acyl substitution", P + "(=O)C", 1),
      (ADD, P + "(C)(C)O", 1), ("TBS deprotection",))),
    ("B16.93c", 4, "CC(=O)c1cccc(CCO)c1", ("CC(=O)c1cccc(Br)c1", "C1CO1"),
     (("cyclic ketal protection", AR.format("Br")), (METAL, AR.format("[Mg]Br")),
      ("Grignard epoxide opening", AR.format("CCO"), 1), ("cyclic ketal deprotection",))),
    ("mask-ester", 3, "O=Cc1ccc(CO)cc1", ("CCOC(=O)c1ccc(C=O)cc1",),
     ((MASK, "CCOC(=O)c1ccc(C2OCCO2)cc1"),
      ("LiAlH4 ester reduction", "OCc1ccc(C2OCCO2)cc1"), (FREE,))),
    ("mask-ketone", 3, "O=Cc1cccc(C(C)O)c1", ("CC(=O)c1cccc(C=O)c1",),
     ((MASK, "CC(=O)c1cccc(C2OCCO2)c1"),
      ("NaBH4 ketone reduction", "CC(O)c1cccc(C2OCCO2)c1"), (FREE,))),
    ("retain-hand", 2, HAND, ("C[C@H](F)CC#C", "CCBr"),
     ((ALK, "C[C@H](F)CC#CCC", 1), ("Lindlar reduction",))),
    ("missing-ethyl", 3, "CC/C=C\\CC", ("C#C",), ()),
    ("wrong-position", 4, "CC(=O)c1cccc(CCO)c1", ("CC(=O)c1ccc(Br)cc1", "C1CO1"), ()),
    ("wrong-hand", 2, HAND, ("C[C@@H](F)CC#C", "CCBr"), ()),
    ("missing-methyl", 4, "CC(O)CC(C)(C)O", ("CC(O)CC(=O)OC",), ()),
)


def guided(stock, target, guide):
    current = stock[0]
    labels = []
    for op, *args in guide:
        reaction, _, reverse = op.partition(":")
        inputs = [current] + [stock[i] for i in args[1:]]
        if reverse:
            inputs.reverse()
        current = Chem.CanonSmiles(args[0]) if args else target
        try:
            report = kit.reaction_outcomes(inputs[0], reaction, *inputs[1:], explain=True)
        except ValueError as error:
            labels.append(f"error: {error}")
            continue
        matches = [row["label"] for row in report["ranked_outcomes"] if current in row["products"]]
        if report["hit_match_cap"] or report["invalid_outcomes"]:
            labels.append("incomplete")
        elif report["blocked"]:
            labels.append("blocked")
        else:
            labels.append(matches[0] if len(matches) == 1 else "ambiguous" if matches else "miss")
    return labels


def carbons(smiles):
    return {a.GetIdx() for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomicNum() == 6}


def exact_route(route, steps, inventory, target, budget):
    if not 0 < len(steps) == route.steps <= budget or steps[-1].product != target:
        return False
    available = set(inventory)
    for i, step in enumerate(steps, 1):
        if (step.step != i or not set(step.inputs) <= available or step.product in available
                or step.product != step.forward_product):
            return False
        available.add(step.product)
    needed = {target}
    for step in reversed(steps):
        if step.product not in needed:
            return False
        needed.remove(step.product)
        needed.update(step.inputs)
    if needed != set(route.starting_materials) or not needed <= set(inventory):
        return False
    sources = {s: carbons(s) for s in needed}
    origins = steps[-1].route_origins
    return set(origins) == carbons(target) and all(
        ref and ref[0] == "starting material" and ref[2] in sources.get(ref[1], ())
        for ref in origins.values()
    )


def evaluate(case, budget, target, inventory, guide):
    options = dict(max_steps=budget, max_nodes=100, forward_depth=1, top=10,
                   search="guided", stock_only=True, carbon_stock=True, strict_stereo=True,
                   protection=True, allow_target_variants=False, ai_assist=False,
                   review_competition=True, show=False)
    result = kit.plan_retrosynthesis(target, list(inventory), **options)
    stock = tuple(map(Chem.CanonSmiles, inventory))
    goal = Chem.CanonSmiles(target)
    exact = replayed = preferred = 0
    counts = Counter()
    paths = []
    for route in result["routes"].itertuples():
        table = result["steps"]
        steps = list(table[table.route == route.route].itertuples())
        review = result["competition"]
        rows = list(review[review.route == route.route].itertuples())
        valid = exact_route(route, steps, stock, goal, budget)
        replay = valid and len(rows) == len(steps) and all(
            r.status == "reproduced" and r.exact_match and r.step == s.step
            and s.product in r.intended_set for r, s in zip(rows, steps)
        )
        exact += int(valid)
        replayed += int(replay)
        if replay:
            counts.update(r.preference for r in rows)
            preferred += int(all(r.preference == "major" for r in rows))
        paths.append(("ok: " if replay else "check: ") + " > ".join(
            f"{s.reaction} [{r.preference}]" for s, r in zip(steps, rows)))
    labels = guided(stock, goal, guide)
    return dict(case=case, expected=int(bool(guide)), version=kit.__version__, rdkit=rdBase.rdkitVersion,
                target=target, stock=";".join(inventory), **options,
                status=result["status"], limited=int(result["limited"]), expanded=result["expanded"],
                found=result["found"], displayed=len(paths), exact_hit=int(exact > 0), exact_routes=exact,
                replay_hit=int(replayed > 0), replayed_routes=replayed, all_major_routes=preferred,
                major=counts["major"], disfavored=counts["disfavored"], unranked=counts["unranked"],
                guided_hit=int(all(x in {"major", "minor", "unranked"} for x in labels)) if guide else "",
                guided_labels=";".join(labels), paths=" | ".join(paths))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.output.open("x", encoding="utf-8", newline="") as stream:
        for i, case in enumerate(CASES):
            row = evaluate(*case)
            if i == 0:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            print(row["case"], row["exact_hit"], row["replay_hit"], row["guided_labels"], flush=True)


if __name__ == "__main__":
    main()
