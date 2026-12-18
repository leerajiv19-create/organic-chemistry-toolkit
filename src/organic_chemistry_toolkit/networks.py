from rdkit.Chem import Draw
from IPython.display import display
import numpy as np
from ._plots import _show, _subplots
from rdkit.Chem import rdMolDescriptors


def draw_reaction_network(G, forward_only=True):
    """Redraw G, the molecule network returned by reaction_network() or plan_synthesis(). Set forward_only=False to include sideways and backward arrows."""
    from collections import defaultdict
    from matplotlib.offsetbox import AnnotationBbox, OffsetImage
    from matplotlib.patches import FancyArrowPatch

    if G.number_of_nodes() == 0:
        print("Reaction network is empty.")
        return

    levels = defaultdict(list)
    for node, data in G.nodes(data=True):
        levels[data["level"]].append(node)

    dx, dy = 5, 3
    pos = {}
    for level, nodes in sorted(levels.items()):
        n = len(nodes)
        for i, node in enumerate(nodes):
            pos[node] = (level * dx, ((n - 1) / 2 - i) * dy)

    columns = len(levels)
    rows = max(len(nodes) for nodes in levels.values())
    fig, ax = _subplots(figsize=(max(10, columns * 4), max(4, rows * 2.6 + 1.2)))

    xs = [p[0] for p in pos.values()]
    ys = [p[1] for p in pos.values()]
    ax.set_xlim(min(xs) - 2.5, max(xs) + 2.5)
    ax.set_ylim(min(ys) - 2, max(ys) + 3)

    for level in sorted(levels):
        heading = "Starting material" if level == 0 else f"Step {level}"
        ax.text(level * dx, max(ys) + 2, heading, fontsize=14, fontweight="bold", ha="center")

    ax.set_title("Organic Reaction Network", fontsize=17, color="#12364a")
    ax.axis("off")
    fig.tight_layout()

    reaction_numbers = {}
    for edge_idx, (u, v, data) in enumerate(G.edges(data=True)):
        level_u = G.nodes[u]["level"]
        level_v = G.nodes[v]["level"]
        if forward_only and level_v <= level_u:
            continue

        label = " / ".join(data["reactions"])
        if label not in reaction_numbers:
            reaction_numbers[label] = len(reaction_numbers) + 1
        number = reaction_numbers[label]

        x1, y1 = pos[u]
        x2, y2 = pos[v]
        # Curvature and thumbnail sizes are defined in display coordinates.
        rad = 0.25 if level_v == level_u else (0.08 if level_v > level_u else 0.22)
        gap = 47 if level_v == level_u else 65
        arrow = FancyArrowPatch(
            (x1, y1),
            (x2, y2),
            arrowstyle="-|>",
            mutation_scale=18,
            shrinkA=gap,
            shrinkB=gap,
            linewidth=1.3,
            color="#47718a",
            connectionstyle=f"arc3,rad={rad}",
        )
        ax.add_patch(arrow)

        # Slightly stagger badge position along the arc to reduce crossing collisions
        t = 0.5 if level_u == level_v else 0.44 + 0.12 * (edge_idx % 2)
        a, b = ax.transData.transform([(x1, y1), (x2, y2)])
        vx, vy = b - a
        center = (1 - t) * a + t * b + 2 * t * (1 - t) * rad * np.array([vy, -vx])
        mx, my = ax.transData.inverted().transform(center)
        ax.text(
            mx,
            my,
            str(number),
            fontsize=10,
            ha="center",
            va="center",
            bbox=dict(boxstyle="circle,pad=0.3", facecolor="white", edgecolor="gray"),
            zorder=3,
        )

    for i, node in enumerate(G.nodes):
        mol = G.nodes[node]["mol"]
        level = G.nodes[node]["level"]
        image = Draw.MolToImage(mol, size=(200, 140))
        imagebox = OffsetImage(np.asarray(image), zoom=0.55)
        annotation = AnnotationBbox(
            imagebox,
            pos[node],
            frameon=True,
            pad=0.2,
            bboxprops=dict(
                boxstyle="round,pad=0.3",
                edgecolor="green" if level == 0 else "gray",
                facecolor="white",
                linewidth=1.5,
            ),
            zorder=4,
        )
        ax.add_artist(annotation)
        x, y = pos[node]
        ax.annotate(
            f"M{i+1}",
            (x, y),
            xytext=(-54, 39),
            textcoords="offset points",
            ha="center",
            va="center",
            color="white",
            fontsize=10,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=.28", fc="#00746c" if level == 0 else "#12364a", ec="white"),
            zorder=5,
        )

    _show(fig)

    print("REACTION LEGEND")
    print("-" * 50)
    for reaction, number in reaction_numbers.items():
        print(f"{number:2d}. {reaction}")


def network_compounds(G):
    """List compounds in G, the graph returned by reaction_network() or plan_synthesis(). Compound 1 corresponds to M1."""
    structures = []
    labels = []

    for i, node in enumerate(G.nodes):
        mol = G.nodes[node]["mol"]
        formula = rdMolDescriptors.CalcMolFormula(mol)
        level = G.nodes[node]["level"]

        print(f"Compound {i + 1}")
        print("Formula:", formula)
        print("SMILES:", node)
        print("Reaction depth:", level)
        print()

        structures.append(mol)
        labels.append(f"{i + 1}: {formula} | Depth {level}")

    if structures:
        display(Draw.MolsToGridImage(structures, legends=labels, molsPerRow=4, subImgSize=(250, 200)))
