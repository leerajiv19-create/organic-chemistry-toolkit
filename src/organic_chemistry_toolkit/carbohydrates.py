import numpy as np
from ._plots import _show, _subplots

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
}


def sugar_configuration(name):
    """Return (base_name, D/L series, Fischer OH side string) for a supported aldose."""
    name = name.lower().strip()
    if name.startswith("l-"):
        series = "L"
        name = name[2:]
    elif name.startswith("d-"):
        series = "D"
        name = name[2:]
    else:
        series = "D"

    if name not in sugar_library:
        raise ValueError(f"Unsupported carbohydrate {name!r}.")

    config = sugar_library[name]
    if series == "L":
        config = config.translate(str.maketrans("RL", "LR"))
    return name, series, config


def fischer_projection(name, numbering=True, *, backbone=None):
    """Draw a named aldose or project an open chain in a molecule.

    SMILES and RDKit molecules work offline; other names and CIDs use
    ``molecule``. Supply at least three bonded zero-based atom indices in
    top-to-bottom order, e.g. ``fischer_projection("N[C@@H](C)C(=O)O",
    backbone=[3, 1, 2])``. Otherwise a carbon-rich chain is selected.
    Horizontal bonds point forward; vertical bonds point away. Unspecified
    groups are shown as unordered pairs. General inputs return a report
    with the backbone and rows, or a reason for a structure-only view.
    Named aldoses retain conventional numbering and return None.
    """
    key = name.strip().lower() if isinstance(name, str) else ""
    if key.startswith(("d-", "l-")):
        key = key[2:]
    if key not in sugar_library:
        from ._fischer import _project

        return _project(name, numbering, backbone)
    if backbone is not None:
        raise ValueError("For a custom backbone, pass the open-chain SMILES instead of an aldose name.")
    sugar, series, config = sugar_configuration(name)
    n = len(config)
    fig, ax = _subplots(figsize=(4, n + 2))

    ax.text(0, n + 1, "CHO", ha="center", va="center", fontsize=16)
    ax.plot([0, 0], [0.2, n + 0.8], color="black", linewidth=2)

    for i, side in enumerate(config):
        y = n - i
        ax.plot([-0.8, 0.8], [y, y], color="black", linewidth=2)
        left, right = ("H", "OH") if side == "R" else ("OH", "H")
        ax.text(-1.05, y, left, ha="center", va="center", fontsize=15)
        ax.text(1.05, y, right, ha="center", va="center", fontsize=15)
        if numbering:
            ax.text(1.65, y, f"C{i + 2}", color="gray", fontsize=11)

    ax.text(0, 0, r"CH$_2$OH", ha="center", va="center", fontsize=16)
    ax.set_xlim(-1.8, 2.0)
    ax.set_ylim(-0.5, n + 1.6)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{series}-{sugar.capitalize()}\nFischer projection", fontsize=15)
    _show(fig)


def haworth_projection(name, anomer="alpha", numbering=True):
    """Draw the Haworth pyranose ring projection for a supported aldohexose."""
    sugar, series, config = sugar_configuration(name)
    if len(config) != 4:
        raise ValueError("This function supports aldohexopyranoses only.")

    anomer = anomer.lower()
    if anomer not in ["alpha", "beta"]:
        raise ValueError("Use 'alpha' or 'beta'.")

    # Ring coordinates: C1, C2, C3, C4, C5, O
    ring = np.array(
        [
            [1.4, 0.0],
            [0.7, -0.7],
            [-0.7, -0.7],
            [-1.4, 0.0],
            [-0.7, 0.7],
            [0.7, 0.7],
        ]
    )

    fig, ax = _subplots(figsize=(7, 6))
    for i in range(6):
        j = (i + 1) % 6
        start = ring[i].copy()
        end = ring[j].copy()
        if i == 4:
            end = start + 0.85 * (end - start)
        elif i == 5:
            start = start + 0.15 * (end - start)
        ax.plot(
            [start[0], end[0]],
            [start[1], end[1]],
            color="black",
            linewidth=4 if i in (0, 1, 2) else 2,
        )

    ax.text(ring[5, 0], ring[5, 1], "O", fontsize=17, ha="center", va="center")

    ch2oh = 1 if series == "D" else -1
    anomeric_oh = -ch2oh if anomer == "alpha" else ch2oh
    directions = [anomeric_oh] + [-1 if side == "R" else 1 for side in config[:3]] + [ch2oh]

    for i, direction in enumerate(directions):
        x, y = ring[i]
        group = r"CH$_2$OH" if i == 4 else "OH"
        ax.plot([x, x], [y, y + direction * 0.65], color="black", linewidth=1.8)
        ax.text(x, y + direction * 0.82, group, ha="center", va="center", fontsize=14)
        ax.plot([x, x], [y, y - direction * 0.65], color="black", linewidth=1.5)
        ax.text(x, y - direction * 0.82, "H", ha="center", va="center", fontsize=13)
        if numbering:
            ax.text(x + 0.15, y + 0.12, f"C{i + 1}", fontsize=10, color="gray")

    ax.set_xlim(-2.2, 2.2)
    ax.set_ylim(-1.9, 1.9)
    ax.set_aspect("equal")
    ax.axis("off")

    symbol = "α" if anomer == "alpha" else "β"
    ax.set_title(
        f"{symbol}-{series}-{sugar[:-1]}opyranose\nHaworth projection",
        fontsize=16,
    )
    _show(fig)


def compare_anomers(name):
    """Draw both alpha and beta Haworth projections for an aldohexose."""
    haworth_projection(name, "alpha")
    haworth_projection(name, "beta")


def carbohydrate(name):
    """Draw the Fischer projection and, for an aldohexose, both Haworth anomers."""
    _, _, config = sugar_configuration(name)
    fischer_projection(name)
    if len(config) == 4:
        compare_anomers(name)
    else:
        print("Haworth projections in this toolkit are available for aldohexoses only.")


def compare_sugars(name1, name2):
    """Compare stereochemical relationship (enantiomers, epimers, diastereomers) of two aldoses."""
    _, _, c1 = sugar_configuration(name1)
    _, _, c2 = sugar_configuration(name2)

    if len(c1) != len(c2):
        print("Different carbon chain lengths")
        return

    differences = [i + 2 for i in range(len(c1)) if c1[i] != c2[i]]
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
