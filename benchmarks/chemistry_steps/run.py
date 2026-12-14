"""Offline challenge benchmark. Run with the installed distribution, no website access."""

import csv
import io
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path

import organic_chemistry_toolkit as octk
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
# Expected pathway presence, independent of the toolkit's major-product labels.
MECHANISMS = {
    "E2": "0:1-B 0:4-B 0:6-H 0:SN-c 0:SN-e 0:SN-u 5:worked-bulky 5:worked-small 6:worked-elimination 8:wheel-A 8:wheel-B 9:7-Hofmann 9:9-Zaitsev",
    "SN2": "0:1-D 0:SN-a 0:SN-b 0:SN-d 0:SN-n 0:SN-q 0:SN-w 0:SN-x 3:1-6 3:2-a 3:2-c 3:2-g 3:2-i",
    "SN1": "0:SN-f 0:SN-j 3:1-4 9:13-solvolysis",
    "polar addition": "0:4-A 4:wheel-hydration 4:wheel-Markovnikov 5:worked-polar",
    "imine hydrolysis": "0:hydrolysis-a",
    "enamine hydrolysis": "0:hydrolysis-d",
}
EXPECTED_FLOW = {case: family for family, cases in MECHANISMS.items() for case in cases.split()}


def key(s, stereo=True):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError(f"Bad benchmark structure: {s}")
    if not stereo:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def matches(group, target, stereo):
    required = Counter(key(x, stereo) for x in target.split("."))
    return required <= Counter(key(x, stereo) for x in group)


def predict(s, action):
    label, _, other = action.partition("+") if action != "@H3O+" else (action, "", "")
    if not label.startswith("@"):
        r = octk.reaction_outcomes(s, label, other or None)
        scored = [g for g in r["ranked_outcomes"] if g["score"] is not None]
        top = [g["products"] for g in scored if g["score"] == max(x["score"] for x in scored)]
        return (
            r["outcomes"],
            r["major_outcomes"],
            r["hit_match_cap"] or bool(r["invalid_outcomes"]),
            "",
            top,
        )
    name, temp, solvent = (label[1:].split(":") + ["", ""])[:3]
    args = dict(temperature=int(temp) if temp else None, solvent=solvent)
    r = octk.predict_reaction(s, name, second=other or None, **args)
    mech = ""
    if name in {
        "NaOEt",
        "NaOH",
        "NaSH",
        "NaOMe",
        "NaOAc",
        "NaCN",
        "NaN3",
        "H2O",
        "water",
        "KOtBu",
        "HBr",
        "H3O+",
    }:
        flow = octk.generate_mechanism(s, name, show=False, **args)
        if flow["steps"].empty:
            mech = "none"
        else:
            mech = ",".join(sorted(set(flow["steps"].mechanism)))
    return list(r["candidates"].products), r["favored_groups"], r["status"] == "incomplete", mech, []


def evaluate(row):
    inputs, action, target = row["inputs"].split(","), row["operation"], row["expected"]
    stereo = any(c in target for c in "@/\\")
    row.update(
        mode="",
        result="",
        rank="",
        stereo="",
        mechanisms="",
        limited=False,
        observed="",
        highest_score="",
        expected_flow=EXPECTED_FLOW.get(row["page"] + ":" + row["case"], ""),
        event="",
        expanded="",
        compatible_cuts="",
        status="",
    )
    if action.startswith("~"):
        row.update(mode="coverage", result="no template")
        return
    if action.startswith("?"):
        row["mode"] = "retro"
        cuts = octk.retrosynthesis(target, return_details=True)
        row["compatible_cuts"] = sum(bool(c["forward_compatible"]) for c in cuts)
        r = octk.plan_retrosynthesis(
            target,
            inputs,
            max_steps=int(action[1:]),
            max_nodes=500 if row["page"] == "0" else 45,
            stock_only=True,
            show=False,
        )
        row.update(expanded=r["expanded"], status=r["status"])
        row.update(
            limited=r["limited"],
            result="found" if r["found"] else "not found",
            observed="; ".join(r["steps"].query("route == 1").reaction) if r["found"] else r["status"],
        )
        return
    if action.startswith(">"):
        row["mode"] = "forward"
        with redirect_stdout(io.StringIO()):
            g = octk.plan_synthesis(
                inputs[0],
                target,
                max_steps=int(action[1:]),
                max_nodes=150,
                reagents=inputs[1:] or None,
                show=False,
            )
        status = g.graph["status"]
        row["status"] = status
        row.update(
            limited=status in ("limit_reached", "found_partial"),
            result="found" if g.graph["path"] else "not found",
            observed="; ".join(g.graph["routes"][0]["steps"]) if g.graph["path"] else status,
        )
        return
    negative = action.startswith("!")
    steps = action.lstrip("!").split(";")
    row["mode"] = (
        "negative"
        if negative
        else "sequence" if len(steps) > 1 else "profile" if action.startswith("@") else "template"
    )
    if stereo:
        row["stereo"] = "not reproduced"
    if action == "sulfonate to nitrile":
        events = octk.stereochemical_pathway(inputs[0], [action])
        row["event"] = ",".join(events.event)
    current = {inputs[0]}
    for i, operation in enumerate(steps, 1):
        groups = set()
        major = set()
        for s in sorted(current):
            outcomes, favored, limited, mech, top = predict(s, operation)
            if len(steps) == 1 and top:
                row["highest_score"] = "yes" if any(matches(g, target, stereo) for g in top) else "no"
            row["limited"] |= limited
            row["mechanisms"] = mech
            groups.update(map(tuple, outcomes))
            major.update(map(tuple, favored))
        if not groups:
            row.update(
                result="withheld" if negative else "no candidate",
                observed=f"stopped at {i}: {operation}",
            )
            return
        current = {x for group in groups for x in group}
    row["observed"] = "; ".join(".".join(g) for g in sorted(groups))
    hit = any(matches(g, target, False) for g in groups)
    if negative:
        row["result"] = "false positive" if hit else "excluded"
        return
    row["result"] = "match" if hit else "miss"
    if stereo:
        row["stereo"] = "match" if any(matches(g, target, True) for g in groups) else "not reproduced"
    if len(steps) == 1:
        row["rank"] = (
            "unranked"
            if not major
            else (
                "outside"
                if not any(matches(g, target, stereo) for g in major)
                else "unique" if len(major) == 1 else "shared"
            )
        )


def supplemental(rows):
    """Revisit historical gaps with new template names, keeping the fixed panel intact."""
    panel = {(r["page"], r["case"]): r for r in rows}
    extra = []
    for line in (HERE / "extensions.txt").read_text(encoding="utf8").splitlines():
        if not line or line.startswith("#"):
            continue
        page, case, inputs, operation = line.split("|")
        original = panel[page, case]
        probe = dict(original, inputs=inputs or original["inputs"], operation=operation)
        for s in probe["inputs"].split(","):
            key(s)
        evaluate(probe)
        extra.append(probe)
    print("Supplemental (separate):", Counter(r["result"] for r in extra))
    with (HERE / f"extensions-{octk.__version__}.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(extra[0]))
        writer.writeheader()
        writer.writerows(extra)


def main():
    rows = []
    for line in (HERE / "cases.txt").read_text(encoding="utf8").splitlines():
        if not line or line.startswith("#"):
            continue
        page, case, basis, inputs, operation, expected = line.split("|")
        assert basis in {"D", "I", "S"}
        assert not any((x["page"], x["case"]) == (page, case) for x in rows)
        for s in inputs.split(",") + expected.split("."):
            key(s)
        for step in operation.split(";"):
            if "+" in step and step != "@H3O+":
                key(step.split("+", 1)[1])
        row = dict(
            page=page, case=case, basis=basis, inputs=inputs, operation=operation, expected=expected
        )
        try:
            evaluate(row)
        except Exception as exc:
            row.update(result="error", observed=f"{type(exc).__name__}: {exc}")
            print(page, case, row["observed"])
        rows.append(row)
    assert set(EXPECTED_FLOW) == {r["page"] + ":" + r["case"] for r in rows if r["mechanisms"]}
    assert len({(r["inputs"], r["operation"], r["expected"]) for r in rows}) == len(rows)
    with (HERE / f"results-{octk.__version__}.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(
        octk.__version__,
        rdBase.rdkitVersion,
        len(rows),
        "rows",
        len(set(r["page"] for r in rows)),
        "pages",
    )
    for mode in sorted(set(r["mode"] for r in rows)):
        subset = [r for r in rows if r["mode"] == mode]
        print(
            mode,
            Counter(r["result"] for r in subset),
            Counter(r["rank"] for r in subset if r["rank"]),
            sum(r["limited"] for r in subset),
            "limited",
        )
    print("stereo", Counter(r["stereo"] for r in rows if r["stereo"]))
    if any(r["result"] == "error" for r in rows):
        raise SystemExit(1)
    if "Gilman" in set(octk.reagent_reference().reagent):
        supplemental(rows)


if __name__ == "__main__":
    main()
