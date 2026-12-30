from rdkit import Chem
from math import isfinite
from numbers import Integral, Real
import numpy as np
from ._plots import _show, _subplots


def draw_mechanism(
    smiles, arrows=None, numbering=False, title=None, figsize=(9, 5), *, single_electron=False
):
    """Draw a 2D mechanism panel with curved electron-pushing arrows."""
    fig = _mechanism_figure(smiles, arrows, numbering, title, figsize, single_electron)
    _show(fig)


def _clear_arc(a, b, preferred, ink):
    """Sample Matplotlib's Arc3 in image coordinates. Avoid labels and prior arrows."""
    dx, dy = b - a
    normal = np.array([-dy, dx])
    length = max(np.linalg.norm(normal), 1)
    t = np.linspace(.13, .87, 35)[:, None]
    h, w = ink.shape
    offsets = np.array([[0, 0], [5, 0], [-5, 0], [0, 5], [0, -5]])

    def candidate(rad):
        curve = a + t * (b - a) + 2*t*(1-t)*rad*normal
        label = (a+b)/2 + (rad/2 + np.copysign(19/length, rad))*normal
        points = np.vstack((curve, label + 2*offsets))
        xy = np.rint(points[:, None] + offsets).astype(int).reshape(-1, 2)
        x, y = xy.T
        outside = (x < 3) | (x >= w-3) | (y < 3) | (y >= h-3)
        score = 100*outside.sum() + ink[y.clip(0, h-1), x.clip(0, w-1)].sum()
        return score + 2*abs(preferred-rad), xy

    radius = min(.96, max(.25, 42/length))
    choices = (preferred, -preferred, radius, -radius, .62, -.62, .18, -.18)
    _, rad, points = min(((s, r, p) for r in choices for s, p in [candidate(r)]),
                         key=lambda item: item[0])
    x, y = points.T
    ink[y.clip(0, h-1), x.clip(0, w-1)] = True
    return rad


def _arrow_error(mol, arrow):
    """Require existing sources; a destination can be a bond about to form."""
    if not isinstance(arrow, tuple) or len(arrow) != 3:
        return f"Arrow {arrow!r} must be (source, target, curvature)"
    source, target, curvature = arrow
    for point in (source, target):
        if isinstance(point, tuple):
            if len(point) != 2:
                return f"Invalid endpoint {point!r}: a bond requires two atoms"
            indices = point
        else:
            indices = (point,)
        for index in indices:
            if (isinstance(index, bool) or not isinstance(index, Integral)
                    or not 0 <= index < mol.GetNumAtoms()):
                return f"Invalid atom index {index!r}"
        if len(indices) == 2 and indices[0] == indices[1]:
            return f"Invalid endpoint {point!r}: use two distinct atoms"
    if isinstance(source, tuple) and mol.GetBondBetweenAtoms(*map(int, source)) is None:
        return f"Source bond {source} does not exist"
    if isinstance(curvature, bool) or not isinstance(curvature, Real) or not isfinite(curvature):
        return f"Invalid curvature {curvature!r}: use a finite number"


def _mechanism_figure(smiles, arrows, numbering, title, figsize, single_electron, *, figure=None,
                      route_arrows=False, animation=None):
    import io
    from matplotlib.patches import FancyArrowPatch
    from PIL import Image
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.Mol(smiles) if isinstance(smiles, Chem.Mol) else Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    if arrows is not None:
        arrows = tuple(arrows)
        for number, arrow in enumerate(arrows, 1):
            if error := _arrow_error(mol, arrow):
                raise ValueError(f"Arrow {number}: {error}")

    original = list(range(mol.GetNumAtoms()))
    focus = mol.HasProp("_focus_arrows") and bool(arrows)
    if focus:
        active = {idx for source, target, _ in arrows for point in (source, target)
                  for idx in (point if isinstance(point, tuple) else (point,))}
        omit = {idx for frag in Chem.GetMolFrags(mol) if active.isdisjoint(frag) for idx in frag}
        editor = Chem.RWMol(mol)
        for idx in sorted(omit, reverse=True):
            editor.RemoveAtom(idx)
            original.pop(idx)
        mol = editor.GetMol()
        if numbering:
            for i, idx in enumerate(original):
                mol.GetAtomWithIdx(i).SetProp("atomNote", str(idx))
    # Separate the resident H from the accepting C so the arrow cannot
    # appear to attack the H of a condensed CH+ label. Only number ledger atoms.
    acceptors = [a.GetIdx() for a in mol.GetAtoms() if a.HasProp("_migration_acceptor")]
    if acceptors:
        mol = Chem.AddHs(mol, onlyOnAtoms=acceptors)
        if numbering:
            for i, idx in enumerate(original):
                mol.GetAtomWithIdx(i).SetProp("atomNote", str(idx))
    Chem.Kekulize(mol, clearAromaticFlags=True)
    fixed = mol.HasProp("_fixed_electron_layout") and mol.GetNumConformers()
    if not fixed:
        rdDepictor.Compute2DCoords(mol)

    width, height = 900, 500
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    if fixed:
        from rdkit.Geometry import Point2D
        xy = mol.GetConformer().GetPositions()[:, :2]
        drawer.SetScale(width, height, Point2D(*(xy.min(axis=0)-1.3)), Point2D(*(xy.max(axis=0)+1.3)))
    options = drawer.drawOptions()
    options.addAtomIndices = numbering and not focus and not acceptors
    options.padding = .08 if route_arrows and mol.GetNumAtoms() >= 12 else .2
    mark_charges = route_arrows and any(a.GetFormalCharge() for a in mol.GetAtoms())
    if mark_charges:
        from ._charge_marks import _charge_labels, _charged_image

        _charge_labels(mol, options)
    from ._reaction_focus import _draw
    for atom in mol.GetAtoms():
        if atom.HasProp("_migrating_methyl") and not atom.GetIsotope():
            options.atomLabels[atom.GetIdx()] = "CH<sub>3</sub>"
    try:
        _draw(drawer, mol)
    except RuntimeError as exc:
        if fixed or "Cannot normalize a zero length vector" not in str(exc):
            raise
        # Some Intel RDKit builds fail on collinear explicit-H layouts.
        # Keep the ledger and highlights; discard the partial Cairo frame.
        from rdkit.Chem import rdCoordGen
        rdCoordGen.AddCoords(mol)
        retry = rdMolDraw2D.MolDraw2DCairo(width, height)
        retry.SetDrawOptions(options)
        _draw(retry, mol)
        drawer = retry

    coords = {}
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        p = drawer.GetDrawCoords(i)
        if i < len(original):
            coords[original[i]] = np.array([p.x, p.y])

    if mark_charges:
        image = _charged_image(drawer, mol, 16)
    else:
        drawer.FinishDrawing()
        image = Image.open(io.BytesIO(drawer.GetDrawingText()))

    if animation is not None:
        from base64 import b64encode
        png = io.BytesIO()
        image.save(png, format="PNG")
        animation.update(image=b64encode(png.getvalue()).decode("ascii"), tracks=[],
                         width=width, height=height, single=single_electron)
    if figure is None:
        fig, ax = _subplots(figsize=figsize)
    else:
        fig, ax = figure, figure.subplots()
    ax.imshow(image)

    def position(point):
        if isinstance(point, Integral) and not isinstance(point, bool):
            return coords[int(point)]
        if isinstance(point, tuple) and len(point) == 2:
            a, b = point
            return (coords[a] + coords[b]) / 2
        raise ValueError("Use an atom index or a 2-tuple bond (a, b).")

    if arrows is not None:
        if route_arrows:
            from ._charge_marks import _drawing_ink

            ink = _drawing_ink(image, 225)
        used = {}
        badges = []
        for number, (source, target, curvature) in enumerate(arrows, 1):
            color = ("#155e75", "#a43270", "#854d0e", "#4338ca")[(number - 1) % 4]
            a, b = position(source), position(target)
            if route_arrows:
                curvature = _clear_arc(a, b, curvature, ink)
                if single_electron:
                    # Two fishhooks can share endpoints but not the same arc.
                    if (source, target) in used:
                        curvature = -used[source, target]
                    used[source, target] = curvature
            distance = np.linalg.norm(b - a)
            # Bond midpoints can be very close to the accepting atom. Leave
            # enough arc for an arrowhead and keep the number off the shaft.
            gap = min(10, .08 * distance)
            arrow = FancyArrowPatch(
                a,
                b,
                connectionstyle=f"arc3,rad={curvature}",
                arrowstyle="->",
                mutation_scale=min(20, max(9, .19 * distance)),
                linewidth=1.8,
                color=color,
                shrinkA=gap if not isinstance(source, tuple) else 1,
                shrinkB=gap if not isinstance(target, tuple) else 1,
            )
            if single_electron:
                # Retain the shaft and just one side of the open arrow head.
                from matplotlib.patches import ArrowStyle

                class Fishhook(ArrowStyle.CurveB):
                    def transmute(self, path, mutation_size, linewidth):
                        paths, filled = super().transmute(path, mutation_size, linewidth)
                        if len(paths) > 1:
                            from matplotlib.path import Path as MplPath

                            paths[-1] = MplPath(paths[-1].vertices[:2])
                        return paths, filled

                arrow.set_arrowstyle(Fishhook())
            ax.add_patch(arrow)
            if numbering:
                # Number near the bend of the quadratic arc, away from atom labels.
                dx, dy = b - a
                offset = curvature / 2 + (1 if curvature >= 0 else -1) * 19 / max(distance, 1)
                bend = (a + b) / 2 + offset * np.array([-dy, dx])
                if single_electron and route_arrows:
                    for shift in (0, 21, -21, 42, -42):
                        point = bend + shift * np.array([dx, dy]) / max(distance, 1)
                        if all(np.linalg.norm(point - old) > 19 for old in badges):
                            bend = point
                            break
                    badges.append(bend)
                ax.annotate(str(number), bend, ha="center", va="center", color=color,
                            fontsize=8, bbox=dict(boxstyle="circle,pad=.18", fc="white", ec=color))
                if animation is not None:
                    guide = (a+b)/2 + curvature*np.array([-dy, dx])
                    def trim(p, site):
                        length = 2 if isinstance(site, tuple) else 13
                        return (p+(guide-p)*min(.32, length/max(1, np.linalg.norm(guide-p)))).tolist()
                    animation["tracks"].append(dict(start=trim(a, source), control=guide.tolist(),
                                                    end=trim(b, target), badge=bend.tolist(), color=color))

    if title:
        from textwrap import fill

        width = max(24, int(figsize[0] * 8))
        lines = str(title).splitlines()
        long = any(len(line) > width for line in lines)
        ax.set_title("\n".join(fill(line, width) for line in lines) if long else title,
                     fontsize=12 if long else 16)
    ax.axis("off")
    fig.tight_layout()
    return fig


def mechanism(reaction=None, numbering=False, step=None, figsize=(9, 5)):
    """Display step-by-step curved-arrow mechanism panels, or list available mechanisms."""
    if reaction is None:
        print("AVAILABLE MECHANISMS")
        print("=" * 45)
        for i, name in enumerate(mechanism_library, 1):
            n = len(mechanism_library[name])
            print(f"{i:2d}. {name:32s} ({n} panels)")
        print("=" * 45)
        print("Total:", len(mechanism_library))
        return

    if not isinstance(reaction, str):
        raise TypeError("Reaction name must be a string or None.")

    matches = [name for name in mechanism_library if reaction.lower() == name.lower()]
    if not matches:
        matches = [name for name in mechanism_library if reaction.lower() in name.lower()]

    if not matches:
        print("Mechanism not found.")
        return
    if len(matches) > 1:
        print("Matching mechanisms:")
        for name in matches:
            print(name)
        return

    name = matches[0]
    steps = mechanism_library[name]
    print(name.upper())
    print("=" * 50)

    if step is not None:
        if isinstance(step, bool) or not isinstance(step, Integral) or step < 1 or step > len(steps):
            print(f"Invalid step number (expected 1..{len(steps)}).")
            return
        steps = [steps[int(step) - 1]]

    for s in steps:
        draw_mechanism(
            s["smiles"],
            arrows=s["arrows"],
            numbering=numbering,
            title=s["title"],
            figsize=figsize,
        )


def mechanism_step(smiles, arrows, title):
    """Build one mechanism panel record."""
    return {"smiles": smiles, "arrows": arrows, "title": title}


mechanism_library = {
    "SN2": [
        mechanism_step(
            "[OH-].CCBr", [(0, 2, -0.4), ((2, 3), 3, 0.5)], "Step 1: Concerted nucleophilic substitution"
        ),
        mechanism_step("CCO.[Br-]", [], "Products"),
    ],
    "SN1": [
        mechanism_step("CC(C)(C)Br", [((1, 4), 4, 0.5)], "Step 1: Leaving-group departure"),
        mechanism_step("C[C+](C)C.O", [(4, 1, 0.4)], "Step 2: Nucleophilic attack"),
        mechanism_step(
            "CC(C)(C)[OH+]([H]).O", [(6, 5, 0.4), ((4, 5), 4, -0.5)], "Step 3: Deprotonation"
        ),
        mechanism_step("CC(C)(C)O.[OH3+].[Br-]", [], "Products"),
    ],
    "E2": [
        mechanism_step(
            "[OH-].C([H])CBr",
            [(0, 2, 0.4), ((1, 2), (1, 3), -0.5), ((3, 4), 4, 0.5)],
            "Concerted beta elimination",
        ),
        mechanism_step("C=C.O.[Br-]", [], "Products"),
    ],
    "E1": [
        mechanism_step("CC(C)(C)Br", [((1, 4), 4, 0.5)], "Step 1: Carbocation formation"),
        mechanism_step(
            "C([H])[C+](C)C.O", [(5, 1, 0.4), ((0, 1), (0, 2), -0.5)], "Step 2: Beta deprotonation"
        ),
        mechanism_step("C=C(C)C.[OH3+].[Br-]", [], "Products"),
    ],
    "hydrohalogenation": [
        mechanism_step(
            "CC=C.[H]Br", [((1, 2), 3, 0.4), ((3, 4), 4, -0.4)], "Step 1: Alkene protonation"
        ),
        mechanism_step("C[CH+]C.[Br-]", [(3, 1, 0.4)], "Step 2: Bromide attack"),
        mechanism_step("CC(Br)C", [], "Markovnikov product"),
    ],
    "alkene bromination": [
        mechanism_step(
            "C=C.BrBr",
            [((0, 1), 2, 0.4), ((2, 3), 3, -0.4), (2, 1, 0.5)],
            "Step 1: Bromonium ion formation",
        ),
        mechanism_step(
            "C1C[Br+]1.[Br-]", [(3, 0, 0.4), ((0, 2), 2, -0.5)], "Step 2: Bromonium ring opening"
        ),
        mechanism_step("BrCCBr", [], "Vicinal dibromide"),
    ],
    "alkene hydration": [
        mechanism_step(
            "CC=C.[OH2+][H]", [((1, 2), 4, 0.4), ((3, 4), 3, -0.5)], "Step 1: Alkene protonation"
        ),
        mechanism_step("C[CH+]C.O", [(3, 1, 0.4)], "Step 2: Water attack"),
        mechanism_step("CC([OH+][H])C.O", [(5, 3, 0.4), ((2, 3), 2, -0.5)], "Step 3: Deprotonation"),
        mechanism_step("CC(O)C.[OH3+]", [], "Markovnikov alcohol"),
    ],
    "protonation": [
        mechanism_step("N.[H]Cl", [(0, 1, 0.4), ((1, 2), 2, -0.5)], "Proton transfer"),
        mechanism_step("[NH4+].[Cl-]", [], "Ammonium chloride"),
    ],
    "deprotonation": [
        mechanism_step(
            "CC(=O)O[H].[OH-]", [(5, 4, 0.4), ((3, 4), 3, -0.5)], "Base removes acidic proton"
        ),
        mechanism_step("CC(=O)[O-].O", [], "Conjugate base and water"),
    ],
    "enolate formation": [
        mechanism_step(
            "C([H])C(=O)C.[OH-]",
            [(5, 1, 0.4), ((0, 1), (0, 2), -0.5), ((2, 3), 3, 0.5)],
            "Removal of alpha hydrogen",
        ),
        mechanism_step("C=C([O-])C.O", [], "Enolate ion"),
    ],
    "keto-enol tautomerization": [
        mechanism_step(
            "C([H])C(=O)C.[OH-]",
            [(5, 1, 0.4), ((0, 1), (0, 2), -0.5), ((2, 3), 3, 0.5)],
            "Step 1: Enolate formation",
        ),
        mechanism_step(
            "C=C([O-])C.O[H]", [(2, 5, 0.4), ((4, 5), 4, -0.5)], "Step 2: Oxygen protonation"
        ),
        mechanism_step("C=C(O)C.[OH-]", [], "Enol form"),
    ],
    "carbonyl addition": [
        mechanism_step(
            "CC(=O)C.[OH-]", [(4, 1, 0.4), ((1, 2), 2, -0.5)], "Nucleophilic attack on carbonyl carbon"
        ),
        mechanism_step("CC([O-])(O)C", [], "Tetrahedral intermediate"),
    ],
    "Grignard addition": [
        mechanism_step(
            "CC=O.[CH3-]",
            [(3, 1, 0.4), ((1, 2), 2, -0.5)],
            "Step 1: Carbon nucleophile attacks carbonyl",
        ),
        mechanism_step(
            "CC([O-])C.O[H]", [(2, 5, 0.4), ((4, 5), 4, -0.5)], "Step 2: Protonation during workup"
        ),
        mechanism_step("CC(O)C", [], "Secondary alcohol"),
    ],
    "cyanohydrin formation": [
        mechanism_step("CC(=O)C.[C-]#N", [(4, 1, 0.4), ((1, 2), 2, -0.5)], "Step 1: Cyanide attack"),
        mechanism_step("CC([O-])(C#N)C.[H]C#N", [(2, 6, 0.4), ((6, 7), 7, -0.5)], "Step 2: Protonation"),
        mechanism_step("CC(O)(C#N)C.[C-]#N", [], "Cyanohydrin"),
    ],
    "carbonyl reduction": [
        mechanism_step("CC(=O)C.[H-]", [(4, 1, 0.4), ((1, 2), 2, -0.5)], "Step 1: Hydride transfer"),
        mechanism_step("CC([O-])C.O[H]", [(2, 5, 0.4), ((4, 5), 4, -0.5)], "Step 2: Protonation"),
        mechanism_step("CC(O)C", [], "Alcohol product"),
    ],
    "imine formation": [
        mechanism_step("CC=O.N", [(3, 1, 0.4), ((1, 2), 2, -0.5)], "Step 1: Ammonia addition"),
        mechanism_step("CC([O-])[NH2+][H]", [(2, 4, 0.4), ((3, 4), 3, -0.5)], "Step 2: Proton transfer"),
        mechanism_step(
            "CC(O)N.[OH2+][H]", [(2, 5, 0.4), ((4, 5), 4, -0.5)], "Step 3: Hydroxyl protonation"
        ),
        mechanism_step(
            "CC([OH2+])N", [(3, (1, 3), 0.4), ((1, 2), 2, -0.5)], "Step 4: Water elimination"
        ),
        mechanism_step("CC=[NH+][H].O", [(4, 3, 0.4), ((2, 3), 2, -0.5)], "Step 5: Deprotonation"),
        mechanism_step("CC=N.[OH3+]", [], "Imine product"),
    ],
    "aldol addition": [
        mechanism_step(
            "C([H])C=O.[OH-]",
            [(4, 1, 0.4), ((0, 1), (0, 2), -0.5), ((2, 3), 3, 0.5)],
            "Step 1: Enolate formation",
        ),
        mechanism_step(
            "C=C[O-].CC=O",
            [(2, (1, 2), 0.4), ((0, 1), 4, -0.4), ((4, 5), 5, 0.5)],
            "Step 2: Carbon-carbon bond formation",
        ),
        mechanism_step("CC([O-])CC=O.O[H]", [(2, 7, 0.4), ((6, 7), 6, -0.5)], "Step 3: Protonation"),
        mechanism_step("CC(O)CC=O", [], "Beta-hydroxy aldehyde"),
    ],
    "aldol condensation": [
        mechanism_step(
            "C([H])C=O.[OH-]",
            [(4, 1, 0.4), ((0, 1), (0, 2), -0.5), ((2, 3), 3, 0.5)],
            "Step 1: Enolate formation",
        ),
        mechanism_step(
            "C=C[O-].CC=O",
            [(2, (1, 2), 0.4), ((0, 1), 4, -0.4), ((4, 5), 5, 0.5)],
            "Step 2: Aldol addition",
        ),
        mechanism_step("CC([O-])CC=O.O[H]", [(2, 7, 0.4), ((6, 7), 6, -0.5)], "Step 3: Protonation"),
        mechanism_step(
            "CC(O)C([H])C=O.[OH-]",
            [(7, 4, 0.4), ((3, 4), (3, 5), -0.5), ((5, 6), 6, 0.5)],
            "Step 4: Enolate formation",
        ),
        mechanism_step(
            "CC(O)C=C[O-]",
            [(5, (4, 5), 0.4), ((3, 4), (1, 3), -0.4), ((1, 2), 2, 0.5)],
            "Step 5: E1cB elimination",
        ),
        mechanism_step("CC=CC=O.[OH-]", [], "Alpha,beta-unsaturated aldehyde"),
    ],
    "Claisen condensation": [
        mechanism_step(
            "C([H])C(=O)OC.C[O-]",
            [(7, 1, 0.4), ((0, 1), (0, 2), -0.5), ((2, 3), 3, 0.5)],
            "Step 1: Ester enolate formation",
        ),
        mechanism_step(
            "C=C([O-])OC.CC(=O)OC",
            [(2, (1, 2), 0.4), ((0, 1), 6, -0.4), ((6, 7), 7, 0.5)],
            "Step 2: Nucleophilic acyl addition",
        ),
        mechanism_step(
            "CC([O-])(OC)CC(=O)OC",
            [(2, (1, 2), 0.4), ((1, 3), 3, -0.5)],
            "Step 3: Tetrahedral intermediate collapse",
        ),
        mechanism_step(
            "CC(=O)C([H])C(=O)OC.C[O-]",
            [(10, 4, 0.4), ((3, 4), (3, 5), -0.5), ((5, 6), 6, 0.5)],
            "Step 4: Product deprotonation",
        ),
        mechanism_step(
            "CC(=O)C=C([O-])OC.[OH2+][H]", [(5, 9, 0.4), ((8, 9), 8, -0.5)], "Step 5: Acidic workup"
        ),
        mechanism_step("CC(=O)C=C(O)OC", [], "Enol before tautomerization"),
        mechanism_step("CC(=O)CC(=O)OC", [], "Beta-keto ester"),
    ],
    "Fischer esterification": [
        mechanism_step(
            "CC(=O)O.CO.[OH2+][H]", [(2, 7, 0.4), ((6, 7), 6, -0.5)], "Step 1: Carbonyl protonation"
        ),
        mechanism_step("CC(=[OH+])O.CO.O", [(5, 1, 0.4), ((1, 2), 2, -0.5)], "Step 2: Methanol attack"),
        mechanism_step(
            "CC(O)(O)[O+]([H])C.O", [(7, 5, 0.4), ((4, 5), 4, -0.5)], "Step 3: Water removes a proton"
        ),
        mechanism_step(
            "CC(O)(O)OC.[OH2+][H]", [(3, 7, 0.4), ((6, 7), 6, -0.5)], "Step 4: Activate the leaving group"
        ),
        mechanism_step("CC(O)([OH2+])OC.O", [(2, (1, 2), 0.4), ((1, 3), 3, -0.5)], "Step 5: Water elimination"),
        mechanism_step("CC(=[O+][H])OC.O.O", [(7, 3, 0.4), ((2, 3), 2, -0.5)], "Step 6: Regenerate hydronium"),
        mechanism_step("CC(=O)OC.O.[OH3+]", [], "Methyl ester, water and regenerated acid"),
    ],
    "ester hydrolysis": [
        mechanism_step("CC(=O)OC.[OH-]", [(5, 1, 0.4), ((1, 2), 2, -0.5)], "Step 1: Hydroxide attack"),
        mechanism_step(
            "CC([O-])(OC)O", [(2, (1, 2), 0.4), ((1, 3), 3, -0.5)], "Step 2: Methoxide elimination"
        ),
        mechanism_step(
            "CC(=O)O[H].C[O-]", [(6, 4, 0.4), ((3, 4), 3, -0.5)], "Step 3: Acid-base reaction"
        ),
        mechanism_step("CC(=O)[O-].CO", [], "Carboxylate and alcohol"),
    ],
    "amide formation": [
        mechanism_step("CC(=O)Cl.N", [(4, 1, 0.4), ((1, 2), 2, -0.5)], "Step 1: Ammonia attack"),
        mechanism_step(
            "CC([O-])(Cl)[NH3+]", [(2, (1, 2), 0.4), ((1, 3), 3, -0.5)], "Step 2: Chloride elimination"
        ),
        mechanism_step("CC(=O)[NH2+][H].N", [(5, 4, 0.4), ((3, 4), 3, -0.5)], "Step 3: Deprotonation"),
        mechanism_step("CC(=O)N.[NH4+].[Cl-]", [], "Amide product"),
    ],
    "aromatic nitration": [
        mechanism_step("C1=CC=CC=C1.[O-][N+](=O)O[H]", [], "Nitric acid precursor"),
        mechanism_step(
            "C1=CC=CC=C1.O=[N+]=O",
            [((0, 1), 7, 0.4), ((7, 8), 8, -0.5)],
            "Step 1: Attack on nitronium ion",
        ),
        mechanism_step(
            "C1([H])([N+](=O)[O-])[CH+]C=CC=C1.O",
            [(10, 1, 0.4), ((0, 1), (0, 5), -0.5)],
            "Step 2: Restoration of aromaticity",
        ),
        mechanism_step("O=[N+]([O-])c1ccccc1.[OH3+]", [], "Nitrobenzene"),
    ],
    "aromatic bromination": [
        mechanism_step("C1=CC=CC=C1.[Br+]", [((0, 1), 6, 0.4)], "Step 1: Electrophilic attack"),
        mechanism_step(
            "C1([H])(Br)[CH+]C=CC=C1.[Br-]",
            [(8, 1, 0.4), ((0, 1), (0, 3), -0.5)],
            "Step 2: Rearomatization",
        ),
        mechanism_step("Brc1ccccc1.Br", [], "Bromobenzene"),
    ],
    "Friedel-Crafts alkylation": [
        mechanism_step("C1=CC=CC=C1.[CH3+]", [((0, 1), 6, 0.4)], "Step 1: Electrophilic attack"),
        mechanism_step(
            "C1([H])(C)[CH+]C=CC=C1.[Cl-]",
            [(8, 1, 0.4), ((0, 1), (0, 3), -0.5)],
            "Step 2: Rearomatization",
        ),
        mechanism_step("Cc1ccccc1.Cl", [], "Toluene"),
    ],
    "Friedel-Crafts acylation": [
        mechanism_step("C1=CC=CC=C1.C[C+]=O", [((0, 1), 7, 0.4)], "Step 1: Attack on acylium ion"),
        mechanism_step(
            "C1([H])(C(=O)C)[CH+]C=CC=C1.[Cl-]",
            [(10, 1, 0.4), ((0, 1), (0, 5), -0.5)],
            "Step 2: Rearomatization",
        ),
        mechanism_step("CC(=O)c1ccccc1.Cl", [], "Acetophenone"),
    ],
    "Diels-Alder": [
        mechanism_step(
            "C=CC=C.C=C",
            [((0, 1), (1, 2), 0.4), ((2, 3), (3, 4), 0.4), ((4, 5), (5, 0), 0.4)],
            "Concerted [4+2] cycloaddition",
        ),
        mechanism_step("C1C=CCCC1", [], "Cyclohexene product"),
    ],
    "hydride shift": [
        mechanism_step("C[CH+]C([H])(C)C", [((2, 3), 1, 0.5)], "1,2-Hydride migration"),
        mechanism_step("CC[C+](C)C", [], "More stable tertiary carbocation"),
    ],
    "methyl shift": [
        mechanism_step("C[CH+]C(C)(C)C", [((2, 3), 1, 0.5)], "1,2-Methyl migration"),
        mechanism_step("CC(C)[C+](C)C", [], "More stable tertiary carbocation"),
    ],
    "Michael addition": [
        mechanism_step(
            "CC(=O)C=C.[CH2-]C(=O)C",
            [(5, 4, 0.4), ((3, 4), (1, 3), -0.5), ((1, 2), 2, 0.5)],
            "Step 1: 1,4-Conjugate addition",
        ),
        mechanism_step(
            "CC([O-])=CCCC(=O)C.O[H]", [(2, 10, 0.4), ((9, 10), 9, -0.5)], "Step 2: Enolate protonation"
        ),
        mechanism_step("CC(O)=CCCC(=O)C", [], "Enol intermediate"),
        mechanism_step("CC(=O)CCCC(=O)C", [], "1,5-Dicarbonyl product"),
    ],
}


def validate_mechanisms():
    """Validate SMILES, arrow tuples, atom indices, and electron-source bonds across mechanism_library."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    errors = []

    for name, steps in mechanism_library.items():
        for i, step in enumerate(steps, 1):
            mol = Chem.MolFromSmiles(step["smiles"], params)
            if mol is None:
                errors.append(f"{name}, step {i}: Invalid SMILES")
                continue

            for number, arrow in enumerate(step["arrows"], 1):
                if error := _arrow_error(mol, arrow):
                    errors.append(f"{name}, step {i}, arrow {number}: {error}")

    if errors:
        print("VALIDATION ERRORS")
        print("=" * 50)
        for error in errors:
            print(error)
    else:
        print("All mechanisms passed structural validation.")

    return errors
