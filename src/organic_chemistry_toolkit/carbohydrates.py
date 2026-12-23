from typing import NamedTuple

import numpy as np
from ._plots import _show, _subplots

_KETOSES = {
    # Fischer OH positions from C3 onward. The triose has no stereocenter.
    "dihydroxyacetone": "", "erythrulose": "R",
    "ribulose": "RR", "xylulose": "LR",
    "allulose": "RRR", "psicose": "RRR", "fructose": "LRR",
    "sorbose": "RLR", "tagatose": "LLR",
}

_SYMBOL = {"alpha": "α", "beta": "β"}


class _Link(NamedTuple):
    donor: str
    anomer: str
    acceptor: str
    carbon: int
    fixed: str | None = None

    @property
    def notation(self):
        arrow = "↔" if self.fixed else "→"
        return f"{_SYMBOL[self.anomer]}(1{arrow}{self.carbon}){_SYMBOL.get(self.fixed, '')}"


_LINKS = {
    "sucrose": _Link("glucose", "alpha", "fructose", 2, "beta"),
    "lactose": _Link("galactose", "beta", "glucose", 4),
    "maltose": _Link("glucose", "alpha", "glucose", 4),
    "cellobiose": _Link("glucose", "beta", "glucose", 4),
    "trehalose": _Link("glucose", "alpha", "glucose", 1, "alpha"),
}


def _disaccharide(name):
    key = name.lower().strip() if isinstance(name, str) else ""
    return key if key in _LINKS else None


sugar_library = {
    # Aldohexoses
    "glucose": "RLRR",
    "mannose": "LLRR",
    "galactose": "RLLR",
    "allose": "RRRR",
    "altrose": "LRRR",
    "gulose": "RRLR",
    "idose": "LRLR",
    "talose": "LLLR",
    # Aldopentoses
    "ribose": "RRR",
    "arabinose": "LRR",
    "xylose": "RLR",
    "lyxose": "LLR",
    # Aldotetroses
    "erythrose": "RR",
    "threose": "LR",
    # Aldotriose
    "glyceraldehyde": "R",
    **_KETOSES,
}


def _monosaccharide_names():
    return [f"{series}-{key}" for series in ("D", "L")
            for key, sides in sugar_library.items() if sides] + [
                key for key, sides in sugar_library.items() if not sides]


def _named_sugar(name):
    key = name.strip().lower() if isinstance(name, str) else ""
    return (key[2:], key[0].upper()) if key.startswith(("d-", "l-")) else (key, "D")


def _open_sugar(value):
    """Identify an unmodified open-chain aldose or 2-ketose by local Fischer parity."""
    from rdkit import Chem
    from ._fischer import _chain_rows

    if isinstance(value, Chem.Mol):
        mol = Chem.Mol(value)
    elif isinstance(value, str):
        params = Chem.SmilesParserParams()
        params.parseName = False
        with Chem.rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(value.strip(), params)
    else:
        mol = None
    if not mol or mol.GetNumAtoms() not in (6, 8, 10, 12) or any(
            a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Enter a supported sugar name or an open-chain sugar SMILES.")
    length = mol.GetNumAtoms() // 2
    keto = mol.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]"))
    prefix = "[OH][CH2]C(=O)" if keto else "[CH](=O)"
    count = length - (3 if keto else 2)
    match = mol.GetSubstructMatch(Chem.MolFromSmarts(prefix + "[CH]([OH])" * count + "[CH2][OH]"))
    if not match:
        raise ValueError("Expected an open-chain aldose or 2-ketose.")
    if not count:
        return "dihydroxyacetone", None, ""
    centers = ", ".join(f"C{i}" for i in range(length-count, length))
    if any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in mol.GetStereoGroups()):
        raise ValueError(f"Specify absolute configurations at {centers}.")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    path = match[2 if keto else 0::2]  # carbonyl through terminal CH₂OH
    _, rows = _chain_rows(mol, path, set())
    if any(row["status"] != "specified" for row in rows):
        raise ValueError(f"Specify the configurations at {centers}.")
    config = "".join("R" if row["right"] == "OH" else "L" for row in rows)
    series = "D" if config[-1] == "R" else "L"
    base = _series_sides(config, series)
    key = next(k for k, v in sugar_library.items() if v == base and (k in _KETOSES) == keto)
    return key, series, config


def _series_sides(config, series):
    return config.translate(str.maketrans("RL", "LR")) if series == "L" else config


def sugar_configuration(name):
    """Return name, series and OH sides from C2 (aldose) or C3 (ketose). Achiral series is None."""
    key, series = _named_sugar(name)
    if key not in sugar_library:
        return _open_sugar(name)
    if key == "dihydroxyacetone":
        if name.strip().lower() != key:
            raise ValueError("Dihydroxyacetone is achiral. Omit the D- or L- prefix.")
        return key, None, ""
    return key, series, _series_sides(sugar_library[key], series)


def fischer_projection(name, numbering=True, *, backbone=None, hydrolyze=False):
    """Draw a named sugar or project an open chain in a molecule.

    A reducing disaccharide opens only at its free end. Use hydrolyze=True
    for both separate Fischer projections, e.g. D-galactose and D-glucose
    from lactose. Sucrose and trehalose always show hydrolysis products.

    SMILES and RDKit molecules work offline; other names and CIDs use
    ``molecule``. Supply at least three bonded zero-based atom indices in
    top-to-bottom order, e.g. ``fischer_projection("N[C@@H](C)C(=O)O",
    backbone=[3, 1, 2])``. Otherwise a carbon-rich chain is selected.
    Horizontal bonds point forward; vertical bonds point away. Unspecified
    groups are shown as unordered pairs. General inputs return a report
    with the backbone and rows, or a reason for a structure-only view.
    Named sugars retain conventional numbering and return None.
    """
    if pair := _disaccharide(name):
        if backbone is not None:
            raise ValueError("A named disaccharide has a fixed linkage. Leave backbone blank.")
        _linked_projection(pair, numbering, open_chain=True, hydrolyze=hydrolyze)
        return
    if hydrolyze:
        raise ValueError("Choose a named disaccharide to show Fischer projections after hydrolysis.")
    key, _ = _named_sugar(name)
    if key not in sugar_library:
        from ._fischer import _project

        return _project(name, numbering, backbone)
    if backbone is not None:
        raise ValueError("For a custom backbone, pass the open-chain SMILES instead of a sugar name.")
    sugar, series, config = sugar_configuration(name)
    fig, ax = _subplots(figsize=(4, _length(sugar)))
    _draw_chain(ax, sugar, config, numbering)
    prefix = f"{series}-" if series else ""
    ax.set_title(f"{prefix}{sugar.capitalize()}\nFischer projection", fontsize=15)
    _show(fig)


def _length(sugar):
    return len(sugar_library[sugar]) + (3 if sugar in _KETOSES else 2)


def _draw_chain(ax, sugar, config, numbering, size=15, *, linked_at=None):
    keto = sugar in _KETOSES
    length = _length(sugar)
    ax.text(0, length - 1, "CH₂OH" if keto else "CHO", ha="center", va="center", fontsize=size)
    ax.text(0, 0, "CH₂OH", ha="center", va="center", fontsize=size)
    ax.plot([0, 0], [.24, length - 1.24], color="black", lw=1.7)
    if keto:
        carbonyl = length - 2
        for y in (carbonyl - .06, carbonyl + .06):
            ax.plot([0, .78], [y, y], color="black", lw=1.5)
        ax.text(1.05, carbonyl, "O", ha="center", va="center", fontsize=size)
    for y, side in zip(range(len(config), 0, -1), config):
        linked = length - y == linked_at
        ax.plot([-.64, 0 if linked else .64], [y, y], color="black", lw=1.7)
        left, right = ("H", "OH") if side == "R" else ("OH", "H")
        ax.text(-1.05, y, left, ha="center", va="center", fontsize=size)
        if not linked:
            ax.text(1.05, y, right, ha="center", va="center", fontsize=size)
        elif numbering:
            ax.text(-.14, y + .15, f"C{linked_at}", ha="right", color="gray", fontsize=size * .72)
    if numbering:
        for carbon in range(1, length + 1):
            if carbon == linked_at:
                continue
            ax.text(1.65, length - carbon, f"C{carbon}", color="gray", va="center", fontsize=size * .72)
    ax.set(aspect="equal", xlim=(-1.65, 2.1 if numbering else 1.65), ylim=(-.5, length - .4))
    ax.axis("off")


def _ring_forms(sugar):
    """The attacking OH must be three or four C–C bonds from the carbonyl."""
    available = _length(sugar) - (2 if sugar in _KETOSES else 1)
    return tuple(form for form, distance in (("furanose", 3), ("pyranose", 4)) if available >= distance)


def _ring_form(sugar, ring):
    forms = _ring_forms(sugar)
    if not forms:
        raise ValueError(f"{sugar.capitalize()} cannot close a five- or six-membered sugar ring.")
    if ring == "auto":
        return "pyranose" if sugar not in _KETOSES and _length(sugar) == 6 else forms[0]
    if ring not in forms:
        raise ValueError(f"For {sugar} choose {' or '.join(forms)}.")
    return ring


def _faces(series, config, anomer, ring_carbons=5):
    """OH faces, followed by the side chain at closure (or one of two equivalent H)."""
    if anomer not in ("alpha", "beta"):
        raise ValueError("Use 'alpha' or 'beta'.")
    reference = 1 if series == "D" else -1
    faces = [reference if anomer == "beta" else -reference]
    internal = ring_carbons - 2
    faces.extend(-1 if side == "R" else 1 for side in config[:internal])
    # The OH that closes the ring is replaced in the drawing by the
    # continuation of the chain. Its face depends on that site, not D/L.
    faces.append(-1 if config[internal:internal+1] == "L" else 1)
    return faces


def haworth_projection(name, anomer="alpha", numbering=True, *, ring="auto"):
    """Draw a furanose, pyranose or linked disaccharide. Anomer selects only a free reducing end."""
    if pair := _disaccharide(name):
        _linked_projection(pair, numbering, anomer.lower(), ring=ring)
        return
    sugar, series, config = sugar_configuration(name)
    form = _ring_form(sugar, ring)
    fig, ax = _subplots(figsize=(7, 6))
    _draw_haworth(ax, sugar, series, config, anomer.lower(), form, numbering)
    _show(fig)


def _draw_haworth(ax, sugar, series, config, anomer, form, numbering, size=14):
    _ring_drawing(ax, sugar, series, config, anomer, form, numbering, size)
    extended = form == "furanose" and sugar not in _KETOSES and _length(sugar) == 6
    ax.set(aspect="equal", xlim=(-2.85 if extended else -2.25, 2.25), ylim=(-2, 2))
    ax.axis("off")
    ax.set_title(f"{_SYMBOL[anomer]}-{series}-{sugar[:-3]}o{form}\nHaworth projection", fontsize=size + 1)


def _ring_drawing(ax, sugar, series, config, anomer, form, numbering, size,
                  *, attachment=None, rotate=False):
    keto = sugar in _KETOSES
    first = 2 if keto else 1
    closure = first + (3 if form == "furanose" else 4)
    faces = _faces(series, config, anomer, closure - first + 1)
    tail = _length(sugar) - closure
    terminal = ("H", "CH₂OH", "HOCH₂CH(OH)")[tail]
    ring = np.array(
        [[1.45, .2], [.65, -.75], [-.65, -.75], [-1.45, .2], [0, .95]]
        if form == "furanose" else
        [[1.55, 0], [.65, -.75], [-.65, -.75], [-1.55, 0], [-.65, .75], [.65, .75]]
    )
    # Rotate in the ring plane, exchanging near and far edges without
    # reflecting the stereocentres. Up/down substituents retain their faces.
    if rotate:
        ring = -ring
    linked_at, center_y = None, 0
    if attachment:
        linked_at, x, bridge_y = attachment
        index = linked_at - first
        offset = np.array([x, bridge_y - .68 * faces[index]]) - ring[index]
        ring += offset
        center_y = offset[1]
    for i, start in enumerate(ring):
        end = ring[(i + 1) % len(ring)]
        if i == len(ring) - 2:
            end = start + .85 * (end - start)
        elif i == len(ring) - 1:
            start = start + .15 * (end - start)
        near = (i < 3) != rotate
        ax.plot([start[0], end[0]], [start[1], end[1]], color="black", lw=3 if near else 1.5)
    ax.text(*ring[-1], "O", fontsize=size + 1, ha="center", va="center")

    for carbon, (point, face) in enumerate(zip(ring, faces), first):
        x, y = point
        group = terminal if carbon == closure else "OH"
        opposite = "CH₂OH" if keto and carbon == 2 else "H"
        for direction, label in ((face, group), (-face, opposite)):
            if carbon == linked_at and label == "OH":
                continue
            # Shorten inward bonds so opposing labels do not meet inside the hexagon.
            inward = form == "pyranose" and (y - center_y) * direction < 0
            reach = .48 if inward else .75
            # Anchor a crowded hydroxymethyl group at its carbon. Centering
            # the entire label over a diagonal bond points it into the OH.
            crowded = inward and label == "CH₂OH"
            dx = (-.77 if rotate else .22) if crowded else 0
            ax.plot([x, x + dx], [y, y + direction * (reach - .17)], color="black", lw=1.6)
            extended = tail == 2 and label == terminal
            if extended:
                dx = -.12
            if crowded:
                ax.annotate(label, (x + dx, y + direction * reach), xytext=(-.35 * size, 0),
                            textcoords="offset points", ha="left", va="center", fontsize=size)
            else:
                ax.text(x + dx, y + direction * reach, label, ha="center", va="center",
                        fontsize=size * .8 if extended else size)
            if extended or (numbering and label == "CH₂OH"):
                tag = "C1" if carbon == 2 and keto else f"C{closure+1}"
                if extended:
                    tag = ("C5: " if numbering else "") + ("(R)" if series == "D" else "(S)")
                ax.text(x + dx, y + direction * (reach + .23), tag,
                        ha="center", va="center", color="gray", fontsize=size * .7)
        if numbering:
            ax.text(x, y, f"C{carbon}", fontsize=size * .7, color="gray", ha="center", va="center",
                    bbox=dict(facecolor="white", edgecolor="none", pad=.5),
                    fontweight="bold" if carbon == linked_at else "normal")
    if attachment:
        return ring[linked_at - first]


def _linked_projection(name, numbering=True, anomer="alpha", *, ring="auto", open_chain=False,
                       hydrolyze=False):
    """Replace the two linked OH labels with a single bridging oxygen."""
    link = _LINKS[name]
    if ring != "auto":
        raise ValueError("Leave ring on auto: the disaccharide name specifies the linked ring forms.")
    if anomer not in _SYMBOL:
        raise ValueError("Use 'alpha' or 'beta'.")
    title = f"{name.capitalize()} · {link.notation}"
    if hydrolyze or (open_chain and link.fixed):
        fig, axes = _subplots(1, 2, figsize=(8, 6))
        for ax, sugar in zip(axes, (link.donor, link.acceptor)):
            _draw_chain(ax, sugar, sugar_library[sugar], numbering, size=13)
            ax.set_title("D-" + sugar)
        kind = "nonreducing" if link.fixed else "reducing"
        fig.suptitle(f"{title} · {kind}\nFischer projections after hydrolysis (separate sugars)")
        _show(fig)
        return

    fig, ax = _subplots(figsize=(11, 6))
    bridge = (1.65, 6 - link.carbon) if open_chain else (0, 0)

    def residue(sugar, face, carbon, side):
        return _ring_drawing(ax, sugar, "D", sugar_library[sugar], face, _ring_form(sugar, "auto"),
                             numbering, 13, attachment=(carbon, bridge[0] + side, bridge[1]),
                             rotate=side > 0 and (open_chain or bool(link.fixed)))

    if open_chain:
        # D-glucose has its C4 oxygen on the right, so place the donor there.
        _draw_chain(ax, link.acceptor, sugar_library[link.acceptor], numbering, size=13,
                    linked_at=link.carbon)
        end = (0, bridge[1])
        title += " · open reducing end"
        ax.set(xlim=(-1.7, 6.55), ylim=(-.65, 5.6))
    else:
        right = link.fixed or anomer
        end = residue(link.acceptor, right, link.carbon, 1)
        title += " · nonreducing" if link.fixed else f" · {_SYMBOL[right]} reducing end"
        ax.set(xlim=(-4.8, 4.8), ylim=(-2.75, 2.75))
    start = residue(link.donor, link.anomer, 1, 1 if open_chain else -1)
    for point in (start, end):
        ax.plot([point[0], bridge[0]], [point[1], bridge[1]], color="#146384", lw=2, zorder=1)
    ax.text(*bridge, "O", color="#146384", fontsize=15, ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_aspect("equal")
    ax.axis("off")
    if open_chain:
        subtitle = f"Open D-{link.acceptor} (left) · cyclic D-{link.donor} (right)"
        if numbering:
            subtitle += f"\nD-{link.donor} C1–O–C{link.carbon} D-{link.acceptor}"
    else:
        subtitle = f"D-{link.donor} (left) · D-{link.acceptor} (right)"
    ax.set_title(f"{title}\n{subtitle}", fontsize=15)
    _show(fig)


def compare_anomers(name, *, ring="auto"):
    """Compare the free anomeric center, or show a nonreducing linkage once."""
    pair = _disaccharide(name)
    if pair and _LINKS[pair].fixed:
        haworth_projection(pair, ring=ring)
        return
    for anomer in ("alpha", "beta"):
        haworth_projection(name, anomer, ring=ring)


def carbohydrate(name, *, ring="auto"):
    """Draw Fischer and Haworth views. Nonreducing sugars show Fischer products after hydrolysis."""
    if pair := _disaccharide(name):
        compare_anomers(pair, ring=ring)
        fischer_projection(pair)
        return
    sugar, _, _ = sugar_configuration(name)
    if ring != "auto":
        _ring_form(sugar, ring)
    fischer_projection(name)
    if _ring_forms(sugar):
        compare_anomers(name, ring=ring)
    else:
        print("No five- or six-membered ring can form within this chain.")


def compare_sugars(name1, name2):
    """Compare Fischer configurations of two sugars with the same carbonyl position."""
    first, _, c1 = sugar_configuration(name1)
    second, _, c2 = sugar_configuration(name2)

    if _length(first) != _length(second):
        print("Different carbon chain lengths")
        return
    if (first in _KETOSES) != (second in _KETOSES):
        print("Constitutional isomers: aldehyde at C1 versus ketone at C2.")
        return

    start = 3 if first in _KETOSES else 2
    differences = [i for i, (a, b) in enumerate(zip(c1, c2), start) if a != b]
    n = len(differences)

    if n == 0:
        print("Identical configurations")
    elif n == len(c1):
        print("Enantiomers")
    elif n == 1:
        print(f"C{differences[0]} epimers")
    else:
        print("Diastereomers")

    print("Different stereocentres:", differences)
    fischer_projection(name1)
    fischer_projection(name2)
