"""Carbon connectivity for prioritizing, never accepting, route proposals."""

from functools import lru_cache

import pandas as pd
from rdkit import Chem


@lru_cache(maxsize=8192)
def _skeleton(smiles):
    """Canonical carbon-only graph: remove heteroatoms; ignore bond orders and stereo."""
    mol = Chem.MolFromSmiles(smiles)
    graph = Chem.RWMol()
    indices = {
        a.GetIdx(): graph.AddAtom(Chem.Atom(6))
        for a in mol.GetAtoms() if a.GetAtomicNum() == 6
    }
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in indices and j in indices:
            graph.AddBond(indices[i], indices[j], Chem.BondType.SINGLE)
    components = len(Chem.GetMolFrags(graph))
    return (
        Chem.MolToSmiles(graph),
        len(indices),
        sum(atom.GetDegree() > 2 for atom in graph.GetAtoms()),
        graph.GetNumBonds() - len(indices) + components,
        components,
    )


def _compare(target, stock):
    columns = ["role", "structure", "carbon_graph", "carbons", "branch_points", "cycles", "pieces"]
    rows = [("target", target, *_skeleton(target))]
    rows.extend(("stock", s, *_skeleton(s)) for s in sorted(stock))
    return pd.DataFrame(rows, columns=columns)


def _cuts(options, stock):
    """Show the root alternatives, including the stock evidence for each priority."""
    graphs = {_skeleton(s)[0] for s in stock} - {""}
    rows = []
    for block in options:
        if len(block) != 1:
            continue
        step = block[0]
        inputs = step["inputs"]
        exact = tuple(s for s in inputs if s in stock)
        related = tuple(s for s in inputs if s not in stock and _skeleton(s)[0] in graphs)
        counts = tuple(_skeleton(s)[1] for s in inputs)
        rows.append(dict(
            reaction=step["reaction"], inputs=inputs, carbons=counts,
            in_stock=exact, same_skeleton_only=related, check=step["check"],
            cuts=step["new_cc_bonds"], forward_product=step["forward_product"],
            selectivity=step["selectivity"], alternatives=step["alternatives"],
        ))
    rows.sort(key=lambda row: (
        row["check"] != "exact_match",
        len(row["inputs"]) - len(row["in_stock"]) - len(row["same_skeleton_only"]) if stock else 0,
        len(row["same_skeleton_only"]),
        row["selectivity"] in ("minor", "alternative"),
        not row["cuts"], -min(row["carbons"]) if row["cuts"] else 0,
        row["alternatives"],
    ))
    return pd.DataFrame(rows)


def _trace_route(chain):
    """Compose local zero-based maps only across exactly reproduced intermediates."""
    sources = {}
    for number, step in enumerate(chain, 1):
        atoms = {}
        for i, ref in step["carbon_origins"].items():
            if ref is None:
                atoms[i] = ("template", number, i)
            else:
                slot, index = ref
                substrate = step["inputs"][slot]
                if substrate in sources:
                    atoms[i] = sources[substrate].get(index)
                else:
                    atoms[i] = ("starting material", substrate, index)
        # Never transfer indices between differently ordered isomeric SMILES.
        sources[step["product"]] = atoms if step["forward_product"] == step["product"] else {}
        yield dict(step, route_origins=sources[step["product"]])
