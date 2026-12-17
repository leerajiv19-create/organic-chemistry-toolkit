"""Read one cropped drawing locally with the NCATS MolVec command line."""

import hashlib
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw, ImageOps
from rdkit import Chem
from scipy import ndimage

from ._spectrum_image import _check_size, _rgb


_JAR = "molvec-1.0.1-jar-with-dependencies.jar"
_URL = "https://repo.maven.apache.org/maven2/gov/nih/ncats/molvec/1.0.1/" + _JAR
_SHA256 = "9dc21c72c25f4be53eae1515d702adfd8d1c6dd9e3aa9f2bcd426e0a6b823900"


class _Unreadable(ValueError):
    """The engine returned a result, but no usable molecule."""


def _jar():
    return Path.home() / ".octk" / "molvec" / _JAR


def _verify(data):
    if hashlib.sha256(data).hexdigest() != _SHA256:
        raise ValueError("MolVec checksum mismatch. Remove the damaged JAR and repeat setup.")


def _install():
    """Explicit, one-time download. No image or file information is transmitted."""
    import requests
    path = _jar()
    if path.exists():
        _verify(path.read_bytes())
        return
    response = requests.get(_URL, timeout=30)
    response.raise_for_status()
    _verify(response.content)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(response.content)


def _java():
    try:
        from jdk4py import JAVA
        return str(JAVA)
    except ImportError:
        java = shutil.which("java")
        if not java:
            raise ValueError("Install Java or run %pip install 'jdk4py>=21,<22' and restart the kernel.") from None
        return java


def _trim_rule(image):
    """Discard an isolated thin frame remnant at a corner, not a connected stroke."""
    ink = np.asarray(image) < 128
    for bottom, edge in enumerate((ink, ink[::-1])):
        if not (edge[0, 0] or edge[0, -1]):
            continue
        label, _ = ndimage.label(edge, np.ones((3, 3)))
        mark = label == (label[0, 0] or label[0, -1])
        ys, xs = np.nonzero(mark)
        if (ys.max() > 4 or np.ptp(xs) < max(80, .28 * image.width)
                or np.ptp(xs) < 25 * (ys.max() + 1)):
            continue
        # Require a separate drawing, with no vertical connection below the line.
        if edge[ys.max()+1:ys.max()+7, xs.min():xs.max()+1].any():
            continue
        top = image.height - ys.max() - 3 if bottom else 0
        image.paste(255, (xs.min(), top, xs.max()+1, top + ys.max() + 3))
    return image


def _expand_eto(image):
    """Expand a left-margin printed EtO when the t touches the O in a scan."""
    ink = np.asarray(image) < 128
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if not 3 <= count <= 500:
        return None
    boxes = sorted(ndimage.find_objects(labels), key=lambda b: b[1].start)
    (ey, ex), (oy, ox), (_, next_x) = boxes[:3]
    h, w = oy.stop - oy.start, ox.stop - ox.start
    if not (16 <= h <= 100 and 1.15*h <= w <= 1.55*h
            and .55*h < ex.stop - ex.start < .95*h
            and max(abs(ey.start - oy.start), abs(ey.stop - oy.stop)) <= .15*h
            and 0 < ox.start - ex.stop <= .2*h and 0 < next_x.start - ox.stop < .3*h):
        return None
    # E: a continuous left stem and three separated horizontal bars.
    letter = ink[ey, ex]
    bars = letter.mean(axis=1) > .65
    runs = ndimage.find_objects(ndimage.label(bars)[0])
    if (len(runs) != 3 or letter[:, :letter.shape[1] // 3].mean(axis=0).max() < .9
            or not all(bars[round((len(bars)-1)*p)] for p in (.1, .5, .9))):
        return None
    # Joined tO: a short crossbar and stem before a single large closed counter.
    joined = ink[oy, ox]
    holes = ndimage.find_objects(ndimage.label(ndimage.binary_fill_holes(joined) ^ joined)[0])
    if len(holes) != 1:
        return None
    hy, hx = holes[0]
    if not (.4*h <= hx.stop - hx.start <= .8*h and .52*h <= hy.stop - hy.start <= .85*h
            and .4*h < hx.start < .75*h and .08*h < w - hx.stop < .3*h):
        return None
    neck = joined[:, round(.23*h):round(.42*h)].sum(axis=0)
    cut = round(.23*h) + int(neck.argmin())
    stem = joined[:, :cut]
    if (neck.min() > .25*h or stem.mean(axis=0).max() < .7
            or stem[h//6:h//2].mean(axis=1).max() < .8):
        return None
    # Preserve the oxygen and the entire original bond to its right.
    result = ImageOps.expand(image, (4*h, 0, 0, h), fill=255)
    draw = ImageDraw.Draw(result)
    draw.rectangle((0, 0, 4*h + ox.start + cut, result.height), fill=255)
    cx, cy = 4*h + ox.start + (hx.start + hx.stop)//2, (oy.start + oy.stop)//2
    draw.line([(cx-round(.62*h), cy-round(.34*h)), (cx-round(1.52*h), cy-round(.86*h)),
               (cx-3*h, cy)], fill=0, width=round(.17*h))
    return result


def _prepare(image, photo=False, *, binary=True):
    """Discard metadata, normalize paper contrast and retain margins around the ink."""
    _check_size(*image.size)
    if min(image.size) < 16:
        raise ValueError("Crop a larger area around one complete molecule.")
    image = _rgb(image).convert("L")
    image.thumbnail((1500, 1500), Image.Resampling.LANCZOS)
    a = np.asarray(image, dtype=float)
    if np.median(a) < 128:
        a = 255 - a
    if photo:
        # Remove slow illumination changes while preserving narrow strokes.
        paper = ndimage.maximum_filter(a, size=max(11, min(image.size) // 12))
        a = 255 * a / np.maximum(paper, 1)
    white = np.median(a)
    black = np.percentile(a, .5)
    if white - black < 32:
        raise ValueError("Too little contrast. Crop closer, increase lighting or try photo mode.")
    ink = np.clip((white - a) * 255 / (white - black), 0, 255).astype("uint8")
    bounds = Image.fromarray(ink > 110).getbbox()
    if not bounds or min(bounds[2] - bounds[0], bounds[3] - bounds[1]) < 8:
        raise ValueError("No distinct bond network found.")
    crop = Image.fromarray(255 - ink).crop(bounds)
    if max(crop.size) < 350:
        scale = min(4, 400 / max(crop.size))
        crop = crop.resize(tuple(round(n * scale) for n in crop.size), Image.Resampling.BICUBIC)
    prepared = ImageOps.expand(_trim_rule(crop) if photo else crop, 24, fill=255)
    if photo:
        expanded = _expand_eto(prepared)
        if expanded is not None:
            prepared = expanded
        if binary:
            # Joined labels need thinner strokes to keep close double bonds apart.
            threshold = 90 if expanded is not None else 128
            prepared = prepared.point(lambda level: 255 if level >= threshold else 0)
    return prepared


def _candidate(block):
    from ._problem import _structure
    mol = Chem.MolFromMolBlock(block)
    if (not mol or mol.GetNumBonds() < 2 or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.HasProp("molFileAlias") for a in mol.GetAtoms())):
        raise _Unreadable("No single usable structure. Check labels and crop out arrows and neighboring items.")
    try:
        return _structure(mol)
    except ValueError as exc:
        raise _Unreadable(str(exc)) from exc


def _arrows(ink):
    """Find isolated horizontal shafts with a right arrowhead."""
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if count > 5000:
        raise ValueError("Too many marks. Crop to one clean horizontal reaction.")
    width = ink.shape[1]
    for index, (ys, xs) in enumerate(ndimage.find_objects(labels), 1):
        w, h = xs.stop - xs.start, ys.stop - ys.start
        if not (max(30, width * .045, 3 * h) <= w < .5 * width and h >= 5
                and xs.start > .12 * width and xs.stop < .88 * width):
            continue
        shape = labels[ys, xs] == index
        # Measure relative to the shaft, so modest camera tilt is harmless.
        top = shape.argmax(axis=0)
        bottom = h - 1 - shape[::-1].argmax(axis=0)
        center = (top + bottom) / 2
        columns = np.arange(w)
        shaft = columns < w * .6
        slope, intercept = np.polyfit(columns[shaft], center[shaft], 1)
        axis = slope * columns + intercept
        head = columns > w * .67
        radius = np.median(bottom[shaft] - top[shaft] + 1) / 2
        if (abs(slope) > .18 or np.max(abs(center[shaft] - axis[shaft])) > 1.5
                or np.max(bottom[shaft] - top[shaft]) > 3 * radius
                or min(max((axis - top)[head]), max((bottom - axis)[head])) < max(2, 1.7 * radius)
                or np.mean((top <= axis + 1) & (bottom >= axis - 1)) < .92):
            continue
        yield ys, xs


def _scheme(image):
    """Split a single horizontal transformation at an isolated right-pointing arrow."""
    _check_size(*image.size)
    small = _rgb(image).convert("L")
    small.thumbnail((1600, 900))
    pixels = np.asarray(small)
    if np.median(pixels) < 128:
        pixels = 255 - pixels
    ink = pixels < np.median(pixels) * .63
    arrows = []
    width = small.width
    for ys, xs in _arrows(ink):
        h = ys.stop - ys.start
        gap = max(3, (xs.stop - xs.start) // 16)
        if ink[:, xs.start-gap:xs.start].any() or ink[:, xs.stop:xs.stop+gap].any():
            continue
        sides = (ink[:, :xs.start], ink[:, xs.stop:])
        if all(part.any() and np.ptp(np.flatnonzero(part.any(axis=1))) >= max(12, h * 1.5)
               for part in sides):
            arrows.append(xs)
    if len(arrows) != 1:
        raise ValueError("Expected one isolated right arrow. Read each molecule separately instead.")
    arrow, = arrows
    scale = image.width / width
    return (image.crop((0, 0, round(arrow.start * scale), image.height)),
            image.crop((round(arrow.stop * scale), 0, image.width, image.height)))


def _recognize(image, photo=False, *, binary=True):
    prepared = _prepare(image, photo, binary=binary)
    return _run_molvec(prepared)


def _run_molvec(prepared):
    path = _jar()
    if not path.is_file():
        raise ValueError("Click Download MolVec once before reading drawings.")
    _verify(path.read_bytes())
    with TemporaryDirectory(prefix="octk-drawing-") as folder:
        source = Path(folder) / "crop.png"
        output = Path(folder) / "result.mol"
        prepared.save(source)
        try:
            run = subprocess.run([_java(), "-Djava.awt.headless=true", "-Xmx512m", "-jar", str(path),
                                  "-f", str(source), "-o", str(output)], cwd=folder, timeout=25,
                                 capture_output=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        except subprocess.TimeoutExpired:
            raise ValueError("Recognition timed out. Crop one smaller, cleaner drawing.") from None
        if run.returncode or not output.is_file():
            raise ValueError("MolVec failed. Check Java and try cropping to a single high-contrast structure.")
        return _candidate(output.read_text(encoding="utf8"))


def _readings(image, photo):
    """Treat disagreement as a review item, never as a vote for a structure."""
    if not photo:
        return [_recognize(image)]
    readings = []
    for binary in (True, False):
        try:
            value = _recognize(image, photo=True, binary=binary)
        except _Unreadable:
            value = ""
        readings.append(value)
    return readings


def _review_readings(image, photo):
    """A third pass can offer an alternative but cannot break a tie."""
    readings = _readings(image, photo)
    if len(set(readings)) > 1:
        gray = _prepare(image, True, binary=False)
        larger = gray.resize(tuple(round(n * 1.35) for n in gray.size), Image.Resampling.LANCZOS)
        try:
            extra = _run_molvec(larger.point(lambda v: 255 if v > 90 else 0))
        except (ValueError, OSError):
            return readings
        if extra not in readings:
            readings.append(extra)
    return readings


def _fine_bromide(gray):
    """Resolve small hash marks on bromides without rescaling unrelated labels."""
    from ._bridge_review import _bromine

    if max(gray.size) > 420:
        return False
    ink = np.asarray(gray) < 145
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if not 5 <= count <= 64:
        return False
    boxes = ndimage.find_objects(labels)
    if not any(0 < r[1].start-b[1].stop <= 5 and abs(r[0].stop-b[0].stop) <= 2
               and _bromine(ink[b], ink[r]) for b in boxes for r in boxes):
        return False
    bars = []
    for index, (y, x) in enumerate(boxes, 1):
        if not 5 <= max(y.stop-y.start, x.stop-x.start) <= 11:
            continue
        points = np.argwhere(labels[y, x] == index)
        if len(points) < 6:
            continue
        values, axes = np.linalg.eigh(np.cov(points.T))
        if values[1] > 3 * values[0]:
            bars.append((points.mean(0) + [y.start, x.start], axes[:, 1]))
    for a, normal in bars:
        for b, other in bars:
            step = b - a
            length = np.linalg.norm(step)
            if (4 <= length <= 9 and abs(normal @ other) > .9
                    and abs(step @ normal) < .3 * length
                    and all(any(abs(axis @ normal) > .9 and np.linalg.norm(c-a-i*step) < .35*length
                                for c, axis in bars) for i in (2, 3))):
                return True
    return False


def _small_print(gray):
    """Decide on enlargement from the ink alone, before running MolVec."""
    from ._bridge_review import _bromine

    if max(gray.size) > 420:
        return None
    ink = np.asarray(gray) < 145
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if not 5 <= count <= 10:
        return None
    boxes = ndimage.find_objects(labels)
    # Fine, tapered hashes on small rings. The bars of a diagonal wedge
    # may be just one pixel at the tip. Require a straight, regularly
    # spaced run growing away from a closed scaffold.
    tiny = [(a, b) for a, b in boxes if a.stop-a.start <= 4 and b.stop-b.start <= 7]
    if 4 <= len(tiny) <= 6 and len(boxes)-len(tiny) <= 4:
        centers = np.array([[(a.start+a.stop)/2, (b.start+b.stop)/2] for a, b in tiny])
        steps = np.diff(centers, axis=0)
        body = max(boxes, key=lambda box: ink[box].sum())
        if (steps[:, 0].min() >= 3 and np.linalg.norm(steps, axis=1).max() <= 8
                and np.linalg.norm(steps-steps.mean(0), axis=1).max() < 1.6
                and ink[tiny[-1]].sum() >= 2*ink[tiny[0]].sum()
                and abs(centers[0, 0]-body[0].stop) < 15
                and (ndimage.binary_fill_holes(ink[body]) & ~ink[body]).sum() > 500):
            return "tapered hashes"
    if count == 5:
        left, r1, body, right, r2 = sorted(boxes, key=lambda b: b[1].start)
        if (body[1].stop-body[1].start > 60 and all(
                0 < r[1].start-b[1].stop <= 5 and abs(r[0].stop-b[0].stop) <= 2
                and _bromine(ink[b], ink[r]) for b, r in ((left, r1), (right, r2)))):
            return "dibromide"
    # A short vertical hashed bond leaving an otherwise connected ring
    # drawing. No detached atom labels or additional punctuation.
    (y, x), *bars = boxes
    if (len(bars) >= 5 and 0 < bars[0][0].start-y.stop <= 7
            and all(5 <= col.stop-col.start <= 11 and 1 <= row.stop-row.start <= 3
                    and abs(col.start-bars[0][1].start) <= 1 and ink[row, col].mean() > .8
                    for row, col in bars)
            and all(4 <= b[0].start-a[0].start <= 8 for a, b in zip(bars, bars[1:]))
            and ink[y.stop-1, bars[0][1]].any()
            and (ndimage.binary_fill_holes(ink[y, x]) & ~ink[y, x]).sum() > 500):
        return "ring hashes"
    return None


def _terminal_phenyl(gray):
    """Identify an isolated Ph at the end of a down-right hashed bond."""
    if max(gray.size) > 420:
        return None
    ink = np.asarray(gray) < 145
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if not 7 <= count <= 64:
        return None
    boxes = ndimage.find_objects(labels)
    for py, px in boxes:
        h = py.stop - py.start
        if not 12 <= h <= 32 or not .55*h < px.stop-px.start < .95*h:
            continue
        letter = ink[py, px]
        holes = ndimage.find_objects(ndimage.label(ndimage.binary_fill_holes(letter) & ~letter)[0])
        if len(holes) != 1 or holes[0][0].stop > .64*h or letter[2*h//3:, -3:].any():
            continue
        for hy, hx in boxes:
            if not (0 < hx.start-px.stop <= .25*h and abs(hy.start-py.start) <= 2
                    and abs(hy.stop-py.stop) <= 2 and .45*h < hx.stop-hx.start < .9*h):
                continue
            # Require a series of short separated strokes pointing at Ph.
            x, y = px.start, py.start
            bars = [(a, b) for a, b in boxes if a.stop <= y and y-a.stop < 2.8*h
                    and .3*h < b.stop-b.start < .7*h and .15*h < a.stop-a.start < .5*h
                    and abs((b.start+b.stop)/2 - x + (y-(a.start+a.stop)/2)/np.sqrt(3)) < .24*h]
            if len(bars) < 5 or y-bars[-1][0].stop > .3*h:
                continue
            if not all(.2*h < b[0].start-a[0].start < .45*h and b[1].start > a[1].start
                       for a, b in zip(bars, bars[1:])):
                continue
            from ._reaction_rows import _texts
            try:
                if _texts(gray.crop((x-1, y-1, hx.stop+1, hy.stop+1))) != ["Ph"]:
                    continue
            except (ValueError, RuntimeError, OSError):
                continue
            if ink[y:, hx.stop:].any() or ink[hy.stop:, x:].any():
                continue
            return "hashed phenyl"
    return None


def _phenyl_reading(smiles):
    """Resolve a terminal P token only after separate OCR has confirmed Ph."""
    mol = Chem.MolFromSmiles(smiles)
    phosphorus = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 15]
    if len(phosphorus) != 1:
        return smiles
    atom, = phosphorus
    if (atom.GetDegree() != 1 or atom.GetFormalCharge() or atom.GetIsotope()
            or atom.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE
            or atom.GetNeighbors()[0].GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED):
        return smiles
    # Keep the original bond index and tetrahedral neighbor order.
    ring = Chem.MolFromSmiles("c1ccccc1")
    graph = Chem.RWMol(mol)
    start = atom.GetIdx()
    graph.ReplaceAtom(start, ring.GetAtomWithIdx(0))
    prev = start
    for carbon in list(ring.GetAtoms())[1:]:
        nxt = graph.AddAtom(carbon)
        graph.AddBond(prev, nxt, Chem.BondType.AROMATIC)
        prev = nxt
    graph.AddBond(prev, start, Chem.BondType.AROMATIC)
    if Chem.SanitizeMol(graph, catchErrors=True):
        return smiles
    return Chem.MolToSmiles(graph)


def _printed_readings(image, photo=True):
    """Compare native print with illumination-corrected grayscale, without a vote.

    Hard thresholding thin antialiased type can erase subscripts, join the
    strokes of a label or close gaps in a dashed wedge. Keep those shades
    in both passes, sampling the original pixels independently of _prepare.
    """
    if not photo:
        return _review_readings(image, False)
    gray = _prepare(image, True, binary=False)
    native = _rgb(image).convert("L")
    native.thumbnail((1500, 1500), Image.Resampling.LANCZOS)
    native.info.clear()
    if np.median(np.asarray(native)) < 128:
        native = ImageOps.invert(native)
    # Compare ink extents, not margins. Large crops can otherwise give
    # two essentially identical renderings with different whitespace.
    bounds = native.point(lambda value: 255 if value < 145 else 0).getbbox()
    extent = max(bounds[2]-bounds[0], bounds[3]-bounds[1]) if bounds else max(native.size)
    fine = _fine_bromide(native)
    small = _terminal_phenyl(native) if fine else _small_print(native)
    if fine or small:
        # Choose both renderings from the pixels before either recognition pass.
        # Keep the spaces between bars and the nearby atom label intact.
        first, second = (1.4, 1.2) if small == "ring hashes" else (2, 1.8)
        if small == "tapered hashes":
            native = native.crop(bounds)
            first, second = 1.8, 2
        if small == "hashed phenyl":
            first = 1.9
        gray = ImageOps.expand(ImageOps.autocontrast(native).resize(
            tuple(round(n * second) for n in native.size), Image.Resampling.BICUBIC), 24, fill=255)
        native = ImageOps.expand(native.resize(
            tuple(round(n * first) for n in native.size), Image.Resampling.LANCZOS), 24, fill=255)
    else:
        native = ImageOps.expand(native, 24, fill=255)
        if abs(extent - (max(gray.size) - 48)) < .1 * extent:
            native = native.resize(tuple(round(n * .8) for n in native.size), Image.Resampling.LANCZOS)
    readings = []
    for prepared in (native, gray):
        try:
            readings.append(_run_molvec(prepared))
        except _Unreadable:
            readings.append("")
    if small == "hashed phenyl" and all(readings):
        # Only the first pass may use the OCR expansion. The second
        # must independently recognize the full ring, including stereo.
        readings[0] = _phenyl_reading(readings[0])
    if (fine or small) and readings[0] and readings[0] == readings[1]:
        candidate = Chem.MolFromSmiles(readings[0])
        atoms = [a.GetAtomicNum() for a in candidate.GetAtoms()]
        if ((fine and (35 not in atoms or not Chem.FindMolChiralCenters(candidate)))
                or (small == "dibromide" and atoms.count(35) != 2)
                or (small == "hashed phenyl" and (15 in atoms or not any(
                    candidate.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                    for i, *_ in candidate.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-c1[cH][cH][cH][cH][cH]1")))))
                or (small in {"ring hashes", "tapered hashes"} and (set(atoms) != {6} or not candidate.GetRingInfo().NumRings()
                                               or len(Chem.FindMolChiralCenters(candidate)) < 2))
                or any(s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(candidate))):
            readings.append("")
    if readings[0] != readings[1]:
        scale = min(2, 1800 / max(native.size))
        try:
            extra = _run_molvec(native.resize(tuple(round(n * scale) for n in native.size),
                                              Image.Resampling.LANCZOS))
        except (ValueError, OSError):
            extra = ""
        if extra and extra not in readings:
            readings.append(extra)
    if readings[0] != readings[1] or not readings[0]:
        from ._bridge_review import _bridge_previews, _bridge_stereo
        for bridge in _bridge_previews(image):
            if bridge not in readings:
                if len(readings) == 2:
                    readings.append("")
                readings.append(bridge)
        if len(readings) == 4 and (stereo := _bridge_stereo(image)):
            readings.append(stereo)
    return readings
