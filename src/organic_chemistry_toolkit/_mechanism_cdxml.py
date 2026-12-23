"""Editable CDXML panels for one replay, with one reaction scheme per row."""

from itertools import count
from math import ceil, hypot
from numbers import Integral
from xml.etree import ElementTree as ET

from rdkit import Chem
from rdkit.Chem import rdDepictor


def _points(*points):
    return " ".join(f"{value:.3f}" for point in points for value in point)


def _layout(smiles):
    params = Chem.SmilesParserParams()
    params.removeHs = False  # The transferred hydrogen is often a ledger endpoint.
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Expected a mapped replay structure.")
    maps = [a.GetAtomMapNum() for a in mol.GetAtoms()]
    if sorted(maps) != list(range(1, len(maps) + 1)):
        raise ValueError("Expected a unique, one-based map for every replay atom.")
    parts = sorted(Chem.GetMolFrags(mol, asMols=True),
                   key=lambda part: min(a.GetAtomMapNum() for a in part.GetAtoms()))
    coords = {}
    left = height = 0
    for part in parts:
        Chem.Kekulize(part, clearAromaticFlags=True)
        rdDepictor.Compute2DCoords(part)
        conf = part.GetConformer()
        Chem.WedgeMolBonds(part, conf)
        # 1.5 RDKit units per bond; the page origin is at top left.
        x, y, _ = conf.GetPositions().T * 20
        for atom, px, py in zip(part.GetAtoms(), x - x.min(), (y.max() + y.min()) / 2 - y):
            coords[atom.GetAtomMapNum()] = (left + px, py)
        left += x.max() - x.min() + 60
        height = max(height, y.max() - y.min())
    return parts, coords, left - 60, height


def _side(add, page, layout, left, center):
    parts, coords, _, _ = layout
    positions = {m: (left + x, center + y) for m, (x, y) in coords.items()}
    fragments, nodes = [], {}
    for part in parts:
        fragment = add(page, "fragment")
        fragments.append(fragment.get("id"))
        for atom in part.GetAtoms():
            m = atom.GetAtomMapNum()
            node = add(fragment, "n", p=_points(positions[m]), AtomNumber=str(m),
                       Element=str(atom.GetAtomicNum()), NumHydrogens=str(atom.GetTotalNumHs()))
            nodes[m] = node.get("id")
            if atom.GetFormalCharge():
                node.set("Charge", str(atom.GetFormalCharge()))
            if atom.GetIsotope():
                node.set("Isotope", str(atom.GetIsotope()))
            if atom.GetNumRadicalElectrons() == 1:
                node.set("Radical", "Doublet")
            elif atom.GetNumRadicalElectrons():
                raise ValueError("Cannot infer the spin state for this replay atom.")
        for bond in part.GetBonds():
            order = bond.GetBondTypeAsDouble()
            if order not in (1, 2, 3):
                raise ValueError("Unsupported replay bond order.")
            edge = add(fragment, "b", B=nodes[bond.GetBeginAtom().GetAtomMapNum()],
                       E=nodes[bond.GetEndAtom().GetAtomMapNum()], Order=str(int(order)))
            if bond.GetBondDir() == Chem.BondDir.BEGINWEDGE:
                edge.set("Display", "WedgeBegin")
            elif bond.GetBondDir() == Chem.BondDir.BEGINDASH:
                edge.set("Display", "WedgedHashBegin")
            elif (order == 2 and not bond.IsInRing()
                  and bond.GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
                  and min(bond.GetBeginAtom().GetDegree(), bond.GetEndAtom().GetDegree()) > 1):
                # Avoid assigning E/Z merely from the generated coordinates.
                edge.set("Display", "Wavy")
    return " ".join(fragments), nodes, positions


def _curve(add, page, positions, move, single):
    def point(endpoint):
        # Drawing endpoints are zero-based; new radical bonds also use midpoints.
        if isinstance(endpoint, tuple):
            a, b = (positions[i + 1] for i in endpoint)
            return tuple((u + v) / 2 for u, v in zip(a, b))
        return positions[endpoint + 1]

    source, target, curvature = move
    x, y = point(source)
    u, v = point(target)
    dx, dy = u - x, v - y
    length = hypot(dx, dy)
    if length < 1:
        raise ValueError("Coincident electron-arrow endpoints in the replay layout.")
    # Bend away from short bonds, and trim the tips clear of atom labels.
    bend = min(50, max(13, abs(curvature) * length)) * (1 if curvature >= 0 else -1)
    ox, oy = dy * bend / length, -dx * bend / length
    c1 = (x + dx / 3 + ox, y + dy / 3 + oy)
    c2 = (u - dx / 3 + ox, v - dy / 3 + oy)

    def trim(a, b, control, endpoint):
        gap = 1 if isinstance(endpoint, tuple) else 6
        scale = gap / hypot(control[0] - a, control[1] - b)
        return a + (control[0] - a) * scale, b + (control[1] - b) * scale

    start = trim(x, y, c1, source)
    end = trim(u, v, c2, target)
    # Each anchor is flanked by its incoming and outgoing handles.
    add(page, "curve", CurvePoints=_points(start, start, c1, c2, end, end),
        CurveType="32" if single else "8", HeadSize="600", FillType="None")


def _cdxml(report, path):
    """Return UTF-8 CDXML for an original one-based candidate number."""
    steps = report["steps"]
    if (isinstance(path, bool) or not isinstance(path, Integral) or path < 1
            or steps.empty or path not in steps["path"].values):
        raise ValueError("Choose a one-based path with replay steps.")
    ids = count(1)

    def add(parent, tag, **attrs):
        return ET.SubElement(parent, tag, id=str(next(ids)), **attrs)

    document = ET.Element("CDXML", BondLength="30", LabelSize="10", LineWidth="1")
    page = add(document, "page")
    top, width = 24, 0
    for row in steps.loc[steps["path"] == path].itertuples():
        before, after = _layout(row.mapped_before), _layout(row.mapped_after)
        if before[1].keys() != after[1].keys():
            raise ValueError("Replay atom maps do not match across the step.")
        title = f"{path}.{row.step}  {row.mechanism}: {row.action}"
        ET.SubElement(add(page, "t", p=_points((24, top))), "s", size="11").text = title
        center = top + 75 + max(before[3], after[3]) / 2
        reactants, start, positions = _side(add, page, before, 40, center)
        for move in row.drawing_arrows:
            _curve(add, page, positions, move, row.electrons_per_arrow == 1)
        x = 40 + before[2] + 40
        arrow = add(page, "graphic", GraphicType="Line", LineType="Solid", ArrowType="FullHead",
                    HeadSize="900", BoundingBox=_points((x + 54, center), (x, center)))
        products, end, _ = _side(add, page, after, x + 94, center)
        # RDKit numbers the atom pairs in list order, starting at one.
        pairs = " ".join(f"{start[m]} {end[m]}" for m in sorted(start))
        add(add(page, "scheme"), "step", ReactionStepReactants=reactants,
            ReactionStepProducts=products, ReactionStepArrows=arrow.get("id"),
            ReactionStepAtomMap=pairs)
        width = max(width, x + 134 + after[2], 50 + len(title) * 7)
        top = 2 * center - top + 15
    page.set("BoundingBox", _points((0, 0), (width, top)))
    page.set("WidthPages", str(ceil(width / 540)))
    page.set("HeightPages", str(ceil(top / 720)))
    return ET.tostring(document, encoding="utf-8", xml_declaration=True)
