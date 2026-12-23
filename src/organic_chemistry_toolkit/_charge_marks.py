"""Readable formal charges on RDKit teaching diagrams, without changing the molecule."""

from io import BytesIO

import numpy as np
from PIL import Image, ImageDraw


def _charge_labels(mol, options):
    """Replace only the drawn label; leave valence, H counts and atom indices intact."""
    for atom in mol.GetAtoms():
        if not atom.GetFormalCharge():
            continue
        isotope = atom.GetIsotope()
        label = f"<sup>{isotope}</sup>" if isotope else ""
        label += atom.GetSymbol()
        count = atom.GetTotalNumHs()
        if count:
            label += "H" if count == 1 else f"H<sub>{count}</sub>"
        options.atomLabels[atom.GetIdx()] = label


def _badge_position(ink, points, index, radius):
    """Look for a clear patch near this atom, preferring the superscript corner."""
    height, width = ink.shape
    angles = np.arange(24) * (np.pi / 12) - np.pi / 4
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    offsets = np.concatenate([directions * radius * k for k in (1.55, 1.75, 1.95, 2.25, 2.65, 3.1, 3.6)])
    centers = np.rint(points[index] + offsets).astype(int)
    x, y = centers.T
    centers = centers[(x > radius) & (x < width-radius-1) & (y > radius) & (y < height-radius-1)]
    if not len(centers):
        raise ValueError("No room for a formal charge in this diagram.")
    # Penalize a badge that would look like it belongs to a neighboring atom.
    distances = np.linalg.norm(centers[:, None] - points, axis=2)
    own = distances[:, index]
    nearest = distances.min(axis=1)
    score = own + 20 * (own - nearest)
    x, y = centers.T
    score += .18 * (y - x)
    dy, dx = np.mgrid[-radius-1:radius+2, -radius-1:radius+2]
    disk = dx*dx + dy*dy <= (radius+1)**2
    overlap = ink[y[:, None] + dy[disk], x[:, None] + dx[disk]].sum(axis=1)
    best = np.argmin(score + 1000 * overlap)
    if radius > 11 and (overlap[best] or own[best] > nearest[best] or own[best] > 2.6 * radius):
        return _badge_position(ink, points, index, radius - 2)
    return (*centers[best], radius)


def _drawing_ink(image, threshold):
    """Gold is a background wash, not a bond or label that must be avoided."""
    pixels = np.asarray(image)
    return ((np.asarray(image.convert("L")) < threshold)
            & ((pixels[:, :, 0] < 245) | (pixels[:, :, 1] < 210)))


def _charged_image(drawer, mol, radius):
    """Place badges before routing curved arrows so their ink is an obstacle."""
    points = np.array([(p.x, p.y) for p in (drawer.GetDrawCoords(i) for i in range(mol.GetNumAtoms()))])
    drawer.FinishDrawing()
    image = Image.open(BytesIO(drawer.GetDrawingText())).convert("RGB")
    ink = _drawing_ink(image, 235)
    draw = ImageDraw.Draw(image)
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if not charge:
            continue
        r = radius if abs(charge) == 1 else radius + 3
        x, y, r = _badge_position(ink, points, atom.GetIdx(), r)
        color = "#054aa1" if charge < 0 else "#a41444"
        draw.ellipse((x-r, y-r, x+r, y+r), fill=color)
        ink[y-r:y+r+1, x-r:x+r+1] = True
        if abs(charge) > 1:
            from matplotlib.font_manager import findfont
            from PIL import ImageFont

            font = ImageFont.truetype(findfont("DejaVu Sans:bold"), int(r * 1.12))
            draw.text((x, y), f"{abs(charge)}{'+' if charge > 0 else '−'}",
                      font=font, anchor="mm", fill="white")
        else:
            arm = round(.58 * r)
            stroke = max(3, round(.28 * r))
            draw.line((x-arm, y, x+arm, y), fill="white", width=stroke)
            if charge > 0:
                draw.line((x, y-arm, x, y+arm), fill="white", width=stroke)
    return image
