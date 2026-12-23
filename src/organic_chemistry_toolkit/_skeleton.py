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


def _carbon_graphs(structures):
    """Nonempty carbon skeletons, for queue ordering and disconnection hints only."""
    return {_skeleton(s)[0] for s in structures} - {""}


def _compare(target, stock):
    columns = ["role", "structure", "carbon_graph", "carbons", "branch_points", "cycles", "pieces"]
    rows = [("target", target, *_skeleton(target))]
    rows.extend(("stock", s, *_skeleton(s)) for s in sorted(stock))
    return pd.DataFrame(rows, columns=columns)


def _cuts(options, stock):
    """Show the root alternatives, including the stock evidence for each priority."""
    graphs = _carbon_graphs(stock)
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


def _can_trace(backward, missing, largest_feed, max_steps):
    """Necessary stock-carbon conditions, not proof of an available synthesis."""
    # Walk just the target atoms. Multiple portions of a shared intermediate
    # can contribute the same index more than once; count that index once.
    target = backward[0]
    if len(target["carbon_origins"]) != _skeleton(target["product"])[1]:
        return False
    needed = {target["product"]: set(target["carbon_origins"])}
    for step in backward:
        indices = needed.pop(step["product"], ())
        if indices and step is not target and step["product"] != step["forward_product"]:
            return False
        for i in indices:
            ref = step["carbon_origins"].get(i)
            if ref is None:
                return False
            slot, index = ref
            needed.setdefault(step["inputs"][slot], set()).add(index)
    # The catalogue has at most two structural inputs per operation.
    # Even using the biggest intermediate twice can only double capacity.
    capacity = largest_feed << (max_steps - len(backward))
    return all(len(needed.get(s, ())) <= capacity for s in missing)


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
        # A permitted final variant has its own forward atom order. Report
        # its origins without making them available under the requested key.
        origins = atoms if step["check"] == "target_variant" else sources[step["product"]]
        yield dict(step, route_origins=origins)
