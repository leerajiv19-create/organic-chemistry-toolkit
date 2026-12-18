"""Post-lock, independent textbook review and graph-orbit check; no toolkit imports."""
from collections import Counter
import csv
import json
import sys

import networkx as nx
from rdkit import Chem

from freeze import HERE, verify


def textbook():
    # Free L amino acids: fast phenyl flips, diastereotopic branched methyls.
    aa = dict(A=3, C=3, D=4, E=5, F=7, G=2, H=6, I=6, K=6, L=6,
              M=5, N=4, P=5, Q=5, R=6, S=3, T=4, V=5, W=11, Y=7)
    return {**{f"P5.2.{code}": count for code, count in aa.items()},
            "5.16.a": 5, "5.16.b": 5, "5.16.c": 3, "5.16.d": 12,
            "5.3.1.1": 3, "5.3.1.2": 3, "5.3.1.3": 4, "5.3.1.7": 6}


def orbits(s):
    # No RDKit symmetry classes or toolkit shifts. Each automorphism preserves
    # element, attached H and bond type, including aromatic bonds.
    mol = Chem.MolFromSmiles(s)
    g = nx.Graph()
    carbons = set()
    for a in mol.GetAtoms():
        i = a.GetIdx()
        if a.GetAtomicNum() == 6:
            carbons.add(i)
        g.add_node(i, z=a.GetAtomicNum(), h=a.GetTotalNumHs())
    for b in mol.GetBonds():
        g.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), bond=str(b.GetBondType()))
    groups = {i: {i} for i in carbons}
    matcher = nx.isomorphism.GraphMatcher(g, g, node_match=dict.__eq__, edge_match=dict.__eq__)
    for mapping in matcher.isomorphisms_iter():
        for i in carbons:
            groups[i].add(mapping[i])
    return sorted([sorted(group), len(group), g.nodes[i]["h"]]
                  for i, group in groups.items() if i == min(group))


def main():
    verify()
    frozen = json.loads((HERE / "first.json").read_text())
    holds = json.loads((HERE / "screen.json").read_text())["holds"]
    keys = textbook()
    requests, answers = frozen["requests"], frozen["answers"]
    if requests.keys() != answers.keys() or set(keys) != {k for k in requests if not k.startswith("NCI.")}:
        raise ValueError("Request/key mismatch")
    results, total, hits = [], Counter(), Counter()
    for k, (op, s) in requests.items():
        expected = keys[k] if k in keys else orbits(s)
        if k in keys:
            group = "held" if k in holds else op
        else:
            group = "stress-equivalent" if any(n > 1 for _, n, _ in expected) else "stress-distinct"
        ok = answers[k] == expected
        if group != "held":
            total[group] += 1
            hits[group] += ok
            if not ok:
                print("Miss:", k)
        results.append([k, group, json.dumps(expected, separators=(",", ":")), "" if group == "held" else int(ok)])
    for group in total:
        print(group, hits[group], "/", total[group])
    print(len(holds), "held; NetworkX", nx.__version__)
    if sys.argv[1:] == ["--save"]:
        with (HERE / "scores.csv").open("x", newline="", encoding="utf8") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["id", "group", "expected", "pass"])
            writer.writerows(results)
    elif sys.argv[1:]:
        raise SystemExit("Use --save only for first creation")
    else:
        with (HERE / "scores.csv").open(newline="", encoding="utf8") as f:
            if list(csv.reader(f))[1:] != [list(map(str, row)) for row in results]:
                raise ValueError("Scoring drift")


if __name__ == "__main__":
    main()
