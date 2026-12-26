"""Optional, on-demand comparisons within a single mapped lecture state."""
from io import BytesIO

from rdkit import Chem

from ._arrow_editor import _ledger_mol
from ._independent_review import _electron_check
from ._resonance_reasoning import _drawing_forms, _same_inventory


def _moves(left, right):
    """Find one alternating electron path or cycle; never join disconnected edits."""
    if not _same_inventory(left, right):
        return ()
    edges = {}
    for bond in left.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        other = right.GetBondBetweenAtoms(a, b)
        if other is None:
            return ()
        delta = other.GetBondTypeAsDouble() - bond.GetBondTypeAsDouble()
        if delta:
            if abs(delta) != 1:
                return ()
            edges.setdefault(a, []).append((b, delta))
            edges.setdefault(b, []).append((a, delta))
    if not edges or max(map(len, edges.values())) > 2:
        return ()
    ends = [a for a in edges if len(edges[a]) == 1]
    if len(ends) not in (0, 2):
        return ()
    for start in ends or [min(edges)]:
        for neighbor, sign in edges[start]:
            chain = [start, neighbor]
            signs = [sign]
            while chain[-1] != start:
                more = [(a, d) for a, d in edges[chain[-1]] if a != chain[-2]]
                if not more:
                    break
                a, d = more[0]
                chain.append(a)
                signs.append(d)
            if set(chain) != set(edges) or any(x == y for x, y in zip(signs, signs[1:])):
                continue
            if not ends and (sign > 0 or signs[-1] < 0):
                continue
            bonds = list(zip(chain, chain[1:]))
            sources = [b for b, d in zip(bonds, signs) if d < 0]
            targets = [b for b, d in zip(bonds, signs) if d > 0]
            if sign > 0:
                sources.insert(0, start)
            if signs[-1] < 0:
                targets.append(chain[-1])
            moves = [(s, t, .4) for s, t in zip(sources, targets, strict=True)]
            if _electron_check(left, moves, right) == "pass":
                return moves
    return ()


def _panel(form, moves, number):
    from matplotlib.figure import Figure
    from .mechanisms import _mechanism_figure
    copy = Chem.Mol(form)
    copy.SetBoolProp("_fixed_electron_layout", True)
    size = (9, 5)
    fig = _mechanism_figure(copy, moves, True, f"Contributor {number}", size, False,
                            figure=Figure(figsize=size), route_arrows=True)
    output = BytesIO()
    fig.savefig(output, format="png", dpi=110)
    fig.clear()
    return output.getvalue()


def _explore(w, mapped):
    from .electron_flow import _point
    mol = _ledger_mol(mapped)
    if any(a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (1, 6, 7, 8, 9, 15, 16, 17, 35, 53)
           for a in mol.GetAtoms()):
        return w.HTML("This viewer covers closed-shell main-group drawings only.")
    forms, capped = _drawing_forms(mol, limit=24)
    pairs = {}
    for j, right in enumerate(forms):
        for i, left in enumerate(forms[:j]):
            moves = _moves(left, right)
            if moves:
                pairs[i, j] = moves
    count = f"{len(forms)} modeled drawing(s)" + (" · search capped" if capped else "")
    if not pairs:
        return w.HTML(count + ". No independently checked pair shift found for this state.")
    choices = w.Dropdown(description="Compare", options=[
        (f"{i+1} ↔ {j+1}", (i, j)) for i, j in pairs])
    images = [w.Image(format="png", layout=w.Layout(width="47%")) for _ in range(2)]
    caption = w.HTML()

    def render(*_):
        i, j = choices.value
        moves = pairs[i, j]
        images[0].value = _panel(forms[i], moves, i+1)
        images[1].value = _panel(forms[j], None, j+1)
        caption.value = " · ".join(f"{k}: {_point(s)} → {_point(t)}"
                                   for k, (s, t, _) in enumerate(moves, 1))

    render()
    choices.observe(render, "value")
    return w.VBox([w.HTML(count + ". Same nuclei, different electron placement. "
                          "Only checked single-path shifts are listed. These are not reaction steps."),
                   choices, w.HBox([images[0], w.HTML("<h2>↔</h2>"), images[1]],
                                   layout=w.Layout(align_items="center")), caption])
