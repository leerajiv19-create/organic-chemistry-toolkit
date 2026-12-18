"""Post-freeze endpoint and stock audit, not a check against keyed routes."""
import json

from rdkit import Chem

from replay import CASES, EXTRA, HERE, digest

DIAGRAMS = {
    "66b": "O=C1CCCC(=O)C1(C)C",
    "66d": "O=C1CCCC1CCC",
    "69a": "O=C1CCCCC1CCCC",
    "69b": "O=C1CCCCC1C(=O)CCC",
    "69d": "O=C1CCCCC1C=O",
    "69e": "O=C1CCCC2CC(=O)CC(C)C12",
}


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


if __name__ == "__main__":
    assert digest("lock.json") == "0b282305e256d80ff4cd336db105150a4384d9b07654af5ff534891be0f5e0bd"
    for name, expected in json.loads((HERE / "lock.json").read_text())["frozen"].items():
        assert digest(name) == expected, name
    rows = json.loads((HERE / "first.json").read_text())
    assert rows.keys() == CASES.keys() == DIAGRAMS.keys()
    hits = 0
    for key, row in rows.items():
        start, target, _ = CASES[key]
        assert canonical(row["target"]) == canonical(target) == canonical(DIAGRAMS[key])
        routes = {step["route"] for step in row["steps"]}
        assert len(routes) == row["found"]
        for route in routes:
            pool = set(map(canonical, [start, *EXTRA]))
            for step in row["steps"]:
                if step["route"] != route:
                    continue
                assert set(map(canonical, step["inputs"])) <= pool
                product = canonical(step["forward_product"])
                assert product == canonical(step["product"])
                pool.add(product)
                origins = step["route_origins"]
            assert product == canonical(target)
            assert all(v[0] == "starting material" for v in origins.values())
            assert canonical(start) in {canonical(v[1]) for v in origins.values()}
        hits += bool(routes)
        print(key, len(routes), "routes", "limited" if row["limited"] else "")
    print(f"{hits}/{len(rows)} targets")
