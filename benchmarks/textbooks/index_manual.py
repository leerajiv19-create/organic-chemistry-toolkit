"""Optional: rebuild the page/coverage index from the supplied PDF using Poppler."""

import csv
from collections import Counter, defaultdict
from pathlib import Path
import re
import subprocess
import sys


_marker = re.compile(r"^\s*P\s*R\s*O\s*B\s*L\s*E\s*M\s*(\d[ \t]*\d?)", re.M)


def index(text):
    chapter = None
    entries = {}
    for page, content in enumerate(text.split("\f"), 1):
        heading = re.search(r"Suggested solutions for Chapter\s*(\d+)", content, re.I)
        if heading:
            chapter = int(heading[1])
        for marker in _marker.finditer(content):
            number = int("".join(marker[1].split()))
            key = chapter, number
            if not chapter or key in entries or number > 1 and (chapter, number-1) not in entries:
                raise ValueError(f"Check problem marker on PDF page {page}")
            entries[key] = page
    if len(entries) != 444 or set(c for c, _ in entries) != set(range(2, 43)):
        raise ValueError("Different edition or extraction: inspect numbering before updating.")
    return entries


def triage(text):
    """Flag prompt cues, never using the solution or treating a cue as a pass."""
    cues = {
        "spectra": r"\b(?:nmr|ir|infrared|infra.red|ppm|spectr\w*|m/z)\b",
        "stereo": r"stereo|enantio|chiral|racem|conformat|geometr",
        "mechanism": r"mechanis|curly|curved arrow|electron flow|arrow pushing",
        "synthesis": r"synth|prepar|starting material|disconnection|route|reagent",
        "prediction": r"product|predict|outcome|what (?:will|would) happen",
        "acid-base": r"acidit|basicit|p\s*k\s*a\b|acidic|basic\b|protonat",
        "structure": r"structure|formula|isomer|functional group|hybrid|bond angle",
        "reasoning": r"explain|why\b|rationali[sz]|account for",
    }
    for block in _marker.split(text.replace("\f", "\n"))[2::2]:
        prompt, _ = re.split(r"Purpose\s+of\s+the\s+problem", block, maxsplit=1, flags=re.I)
        prompt = " ".join(prompt.split())
        yield ";".join(k for k, p in cues.items() if re.search(p, prompt, re.I)) or "inspect manually"


def evidence(metric):
    """Describe what was tested, independently of whether it matched."""
    if metric.startswith("guided"):
        return "guided"
    if metric in ("candidate", "two-pass reductions", "face candidates, not ranking"):
        return "candidate"
    if metric in ("favored", "unique favored"):
        return "favored"
    if "connectivity" in metric:
        return "connectivity"
    if metric in ("arrows", "verified path endpoint"):
        return "arrows"
    if metric == "stock plan and exact replay":
        return "stock plan"
    if metric in ("automatic sole leader", "missing reagent"):
        return "inference"
    if metric == "balanced":
        return "balance"
    if metric == "blocked":
        return "abstention"
    return "supplied input"


def counts(file, modes):
    counter = Counter()
    with file.open(encoding="utf8") as stream:
        for row in csv.DictReader(stream):
            if row["reference"].startswith("S") and row["status"] in ("match", "review"):
                m = re.match(r"S[\d-]+ (\d+)\.(\d+)", row["reference"])
                key = int(m[1]), int(m[2])
                counter[key] += 1
                modes[key].add(evidence(row["metric"]))
    return counter


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    manual = here.parents[1] / "test problems + data" / "CHMC42 Text Solutions Manual.pdf"
    pdf = sys.argv[1] if len(sys.argv) > 1 else manual
    text = subprocess.check_output(["pdftotext", "-layout", "-enc", "UTF-8", str(pdf), "-"]).decode("utf8")
    problems = index(text)
    modes = defaultdict(set)
    paired, extra = counts(here / "results.csv", modes), counts(here / "extension.csv", modes)
    from panels import PANELS
    new = sum((counts(here / f"{label}-results.csv", modes) for label in PANELS.values()), Counter())
    sampled = paired | extra | new
    if not sampled.keys() <= problems.keys():
        raise ValueError(f"Unknown manual problems: {sampled.keys() - problems.keys()}")
    with (here / "phase2-index.csv").open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["chapter", "problem", "pdf_start", "paired_checks", "extension_checks",
                         "phase2_checks", "coverage", "prompt_cues", "evidence"])
        for (key, page), tags in zip(problems.items(), triage(text), strict=True):
            writer.writerow([*key, page, paired[key], extra[key], new[key],
                             "selected probes" if sampled[key] else "not tested", tags,
                             ";".join(sorted(modes[key]))])
    print(len(sampled), "of", len(problems), "problems sampled")
    for kind in ("balance", "supplied input", "guided"):
        print(kind, "only:", sum(modes[key] == {kind} for key in sampled))
