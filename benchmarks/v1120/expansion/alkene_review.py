"""Post-score sensitivity analysis for equivalent arms at one end of C=C."""
from collections import Counter
import json

from score import Chem, HERE, nx, orbits, verify


def resolved(s):
    """Count each formerly equivalent carbon orbit once per distinguishable arm."""
    m = Chem.MolFromSmiles(s)
    groups = orbits(s)
    orbit = {i: tuple(ids) for ids, _, _ in groups for i in ids}
    graph = nx.Graph((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds())
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i not in orbit or j not in orbit:
            continue
        for center, opposite in ((i, j), (j, i)):
            arms = sorted(set(graph[center]) - {opposite})
            if len(arms) != 2 or arms[0] not in orbit or arms[1] not in orbit[arms[0]]:
                continue
            other = sorted(set(graph[opposite]) - {center})
            if not other or len(other) == 2 and orbit.get(other[0]) == orbit.get(other[1]):
                continue
            # In this cohort each qualifying motif is a single acyclic alkene.
            rest = graph.copy()
            rest.remove_node(center)
            arm = nx.node_connected_component(rest, arms[0])
            second = nx.node_connected_component(rest, arms[1])
            if arm & second:
                raise ValueError(s)
            split = []
            for ids, _, h in groups:
                if set(ids) & arm:
                    if not set(ids) <= (arm | second) or len(set(ids) & arm) * 2 != len(ids):
                        raise ValueError(s)
                    split.extend([(len(ids) // 2, h)] * 2)
                else:
                    split.append((len(ids), h))
            return Counter(split)


if __name__ == "__main__":
    verify()
    data = json.loads((HERE / "first.json").read_text())
    for k, (op, s) in data["requests"].items():
        if op == "partition" and Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("C=C")):
            key = resolved(s)
            if key:
                emitted = Counter((n, h) for _, n, h in data["answers"][k])
                print(k, "expected", key.total(), "emitted", emitted.total(), "match", key == emitted)
