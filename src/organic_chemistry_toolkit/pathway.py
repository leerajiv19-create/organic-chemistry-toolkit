"""Follow mapped tetrahedral centers independently of CIP priority changes."""

import pandas as pd
from rdkit import Chem

from .core import molecule
from .planning import _parse_multistep_item, _syn_key, reaction_outcomes


def _event(before, after, origins):
    tags = {Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 1, Chem.ChiralType.CHI_TETRAHEDRAL_CW: -1}
    if before.GetChiralTag() not in tags or after.GetChiralTag() not in tags:
        return "unresolved"
    # Compare spatial order in a common ligand frame. A single substitution
    # occupies the original leaving group's slot, independent of atomic number.
    old = [(0, n.GetIdx()) for n in before.GetNeighbors()]
    new = [origins[n.GetIdx()] for n in after.GetNeighbors()]
    for seq in (old, new):
        if len(seq) == 3:
            seq.append("H")
    if len(old) != 4 or len(new) != 4 or len(set(old) & set(new)) < 3:
        return "unresolved"
    change = list(set(old) - set(new))
    order = [old.index(x if x in old else change[0]) for x in new]
    parity = sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])
    same = tags[before.GetChiralTag()] == tags[after.GetChiralTag()]
    return "retention" if same == (parity % 2 == 0) else "inversion"


def stereochemical_pathway(starting, steps, select=None):
    """Follow tetrahedral centers through named templates. Couplings use (reaction, partner). Choose ambiguous products by {1: 'SMILES'} with one-based steps. Atom indices are zero-based in each displayed structure."""
    if not isinstance(steps, (list, tuple)) or not steps:
        raise ValueError("Supply a nonempty step list.")
    if select is None:
        select = {}
    if not isinstance(select, dict) or any(type(k) != int or not 1 <= k <= len(steps) for k in select):
        raise ValueError("Use a dictionary keyed by step number, starting at 1.")
    current = molecule(starting)

    def centers(m):
        return dict(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))

    labels = {i: f"start:{i}" for i in centers(current)}
    rows = []
    for step, entry in enumerate(steps, 1):
        rx, partner = _parse_multistep_item(entry)
        report = reaction_outcomes(current, rx, partner, explain=True)
        if report["hit_match_cap"] or report["invalid_outcomes"]:
            raise ValueError(f"Step {step}: incomplete enumeration.")
        options = {}
        for row in report["ranked_outcomes"]:
            trace = row["why"]["changes"]
            if not trace["available"]:
                raise ValueError(f"Step {step}: atom provenance unavailable.")
            for sm, origins in zip(row["products"], trace["product_origins"]):
                if sm in options and options[sm] != origins and centers(current):
                    raise ValueError(f"Step {step}: identical products have different atom histories.")
                options[sm] = origins
        if not options:
            raise ValueError(f"Step {step}: no compatible products. {report['blocked_reasons']}")
        product = (
            _syn_key(molecule(select[step]))
            if step in select
            else next(iter(options))
            if len(options) == 1
            else None
        )
        if product not in options:
            raise ValueError(f"Step {step}: select a product from {list(options)}.")
        origins = options[product]
        nxt = Chem.MolFromSmiles(product)
        if nxt.GetNumAtoms() != len(origins):
            raise ValueError("Cannot track explicit hydrogen renumbering.")
        old, new = centers(current), centers(nxt)
        mapping = {v[1]: j for j, v in enumerate(origins) if v and v[0] == 0}
        updated = {}

        def record(identity, i, j, event):
            rows.append((step, rx, identity, i, j, old.get(i), new.get(j), event, product))

        for i in old:
            j = mapping.get(i)
            if j not in new:
                event = "lost" if j is not None else "not carried"
            else:
                event = _event(current.GetAtomWithIdx(i), nxt.GetAtomWithIdx(j), origins)
                updated[j] = labels[i]
            record(labels[i], i, j, event)
        for j in sorted(new.keys() - updated.keys()):
            source = origins[j]
            i = source[1] if source and source[0] == 0 else None
            updated[j] = f"step{step}:{j}"
            record(updated[j], i, j, "partner site" if source and source[0] else "created")
        if not old and not new:
            record(None, None, None, "no tetrahedral centers")
        labels, current = updated, nxt
    return pd.DataFrame(
        rows,
        columns=[
            "step",
            "reaction",
            "identity",
            "input_atom",
            "product_atom",
            "before",
            "after",
            "event",
            "product",
        ],
    )
