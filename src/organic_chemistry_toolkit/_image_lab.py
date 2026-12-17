"""Calibration, manual review and transfer of one image panel at a time."""

from base64 import b64encode
from html import escape
from io import BytesIO
import math

from PIL import Image, ImageDraw


def _demo():
    """An original spectrum sketch, with margins to practise calibration."""
    image = Image.new("RGB", (1101, 355), "white")
    pen = ImageDraw.Draw(image)
    pen.text((50, 5), "Practice: carbon spectrum / ppm", fill="black")
    for ppm, height in [(171, 145), (60, 205), (21, 245), (14, 190)]:
        x = 1050 - 5*ppm
        pen.line([(x-4, 299), (x, 299-height), (x+4, 299)], fill="#15425f", width=2)
    pen.line((50, 300, 1050, 300), fill="black")
    for ppm in range(0, 201, 20):
        x = 1050 - 5*ppm
        pen.line((x, 300, x, 308), fill="black")
        pen.text((x-5, 311), str(ppm), fill="black")
    return image


def _preview(image, box=None):
    image = image.copy()
    width, height = image.size
    image.thumbnail((1120, 650))
    if box:
        coords = [round(value * (image.width-1 if i % 2 == 0 else image.height-1)
                        / max(1, (width if i % 2 == 0 else height)-1))
                  for i, value in enumerate(box)]
        ImageDraw.Draw(image).rectangle(coords, outline="#ca1861", width=2)
    stream = BytesIO()
    image.save(stream, "PNG")
    return (f'<img alt="Spectrum preview" style="max-width:100%" src="data:image/png;base64,'
            f'{b64encode(stream.getvalue()).decode()}">')


def _reviewed(text, kind, require_counts=False):
    from .structure_search import _proton

    rows = []
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        tokens = line.replace(",", " ").split()
        try:
            x = float(tokens[0])
            if not math.isfinite(x) or (kind in ("IR", "EI") and x <= 0):
                raise ValueError
            if kind == "1H" and len(tokens) == 3 and tokens[2] == "?" and not require_counts:
                rows.append((x,))
            elif kind == "1H" and len(tokens) == 3:
                rows.append(_proton((x, tokens[1], float(tokens[2]))))
            elif len(tokens) == 1 and not (kind == "1H" and require_counts):
                rows.append((x,))
            else:
                raise ValueError
        except (IndexError, ValueError):
            hint = ("enter ppm, splitting and H count (e.g. 1.2 t 3 or 3.6 ? 2)."
                    if kind == "1H" else "enter one valid position per line.")
            raise ValueError(f"Review line {number}: {hint}") from None
    if not 1 <= len(rows) <= 100:
        raise ValueError("Review and retain 1–100 positions.")
    return rows


def _group_editor(w, field, select, button, line, check, review):
    """Draft groups from the raw detections, without changing the user's reviewed list."""
    from ._proton_groups import _SOLVENTS, _groups
    solvent = select("¹H solvent", ["Unknown", *_SOLVENTS])
    water = check("Flag water in this solvent")
    water.disabled = True
    gap = field(w.BoundedFloatText, "Max line gap (ppm)", min=.001, max=1, value=.18, step=.01)
    frequency = field(w.BoundedFloatText, "¹H MHz (0 = unknown)", min=0, max=2000, value=0)
    read = check("Read printed integrals", True)
    propose = button("Suggest groups", "object-group")
    apply = button("Use selected groups", "check")
    raw = button("Restore raw lines", "undo")
    scale = field(w.BoundedFloatText, "Area per 1 H (0 = unknown)", min=0, max=1e6, value=0, step=.01)
    note, rows = w.HTML(), w.VBox()
    panel = w.VBox([
        w.HTML("<b>Optional · Group ¹H lines</b> · Use the original detections. "
               "Check solvent overlaps and apparent splitting before replacing the draft."),
        line(solvent, water, frequency), line(gap, read, propose), note, rows,
        line(scale, apply, raw),
        w.HTML("Areas are relative. Enter a known reference area per H to suggest whole counts "
               "within 0.2 H. Replace remaining ? counts in Reviewed peaks before solving.")])
    source = None
    choices = []

    def clear(*_):
        choices.clear()
        rows.children = ()
        note.value = ""
        apply.disabled = True

    def reset(data=None):
        nonlocal source
        source = data
        clear()
        scale.value = 0
        panel.layout.display = "" if data is not None else "none"

    def suggest(_):
        clear()
        if source is None:
            return
        image, box, table = source
        propose.disabled = True
        note.value = "Reading lines…"
        try:
            brackets = []
            message = ""
            if read.value:
                try:
                    from ._integral_reader import _integrals
                    brackets = _integrals(image, box)
                    message = f"{len(brackets)} printed integrals found. "
                except (ImportError, ValueError, RuntimeError, OSError) as exc:
                    message = f"Printed integrals unavailable: {exc}. "
            groups = _groups(table, solvent="" if solvent.index == 0 else solvent.value,
                             water=water.value, brackets=brackets, max_gap=gap.value,
                             frequency=frequency.value)
            if not 1 <= len(groups) <= 100:
                raise ValueError("Retain 1–100 groups. Adjust the crop or prominence.")
            widgets = []
            for group in groups:
                include = check(f"{group['position']:.4f} ppm · {group['splitting']}", not group["exclude"])
                choices.append((include, group))
                area = "—" if group["area"] is None else f"{group['area']:g}"
                peaks = ", ".join(f"{p:.4f}" for p in group["lines"])
                j = ", ".join(f"{value:.2f}" for value in group["couplings"])
                spacing = f"Apparent J ≈ {j} Hz · " if j else ""
                widgets.append(line(include, w.HTML(f"{spacing}Area: {area} · Lines: {peaks} · "
                                                    + escape(group["flags"]))))
            rows.children = tuple(widgets)
            apply.disabled = False
            note.value = escape(message) + "Unchecked groups will be omitted. Recheck to restore."
        except Exception as exc:
            clear()
            note.value = escape(str(exc))
        finally:
            propose.disabled = False

    def use_groups(_):
        draft = []
        for include, group in choices:
            if not include.value:
                continue
            count = "?"
            if scale.value and group["area"] is not None:
                ratio = group["area"] / scale.value
                if math.isfinite(ratio) and round(ratio) > 0 and abs(ratio - round(ratio)) <= .2:
                    count = str(round(ratio))
            draft.append(f"{group['position']:.6g} {group['splitting']} {count}")
        if draft:
            review.value = "\n".join(draft)
        else:
            note.value = "Select at least one group to replace the draft."

    def restore(_):
        if source is not None:
            review.value = "\n".join(f"{x:.6g}" for x in source[2].position)

    def solvent_changed(_):
        water.disabled = solvent.value in ("Unknown", "D2O")
        if water.disabled:
            water.value = False
        clear()

    solvent.observe(solvent_changed, "value")
    for item in (water, read, gap, frequency):
        item.observe(clear, "value")
    propose.on_click(suggest)
    apply.on_click(use_groups)
    raw.on_click(restore)
    reset()
    return panel, reset


def _nmr_ticks(text, edges, left, right):
    """Validate interior anchors against the two user-supplied endpoint pairs."""
    if not text.strip():
        return None
    points = [(edges[0], left)]
    for row in text.replace(";", "\n").splitlines():
        if not row.strip():
            continue
        try:
            pixel, ppm = map(float, row.replace(",", " ").split())
        except ValueError:
            raise ValueError("Enter one pixel and ppm pair per line, for example 250 160.") from None
        points.append((pixel, ppm))
    points.append((edges[1], right))
    if (len(points) < 3 or len(points) > 202
            or not all(math.isfinite(v) for pair in points for v in pair)
            or any(x >= u or (q - p) * (right - left) <= 0
                   for (x, p), (u, q) in zip(points, points[1:]))):
        raise ValueError("Use 1–200 interior ticks in increasing pixel order, with ppm running "
                         "strictly from the left value toward the right.")
    return points


def _image_lab(w, field, select, button, line, check, transfer):
    upload = w.FileUpload(accept=".png,.jpg,.jpeg,.pdf", multiple=False, description="Choose file")
    page = field(w.BoundedIntText, "PDF page", min=1, max=100000, value=1)
    load = button("Preview file", "eye")
    demo = button("Try carbon example", "flask")
    kind = select("Image type", ["13C", "1H", "IR", "EI"])
    horizontal = field(w.IntRangeSlider, "Left / right pixels", min=0, max=1, value=(0, 1),
                       continuous_update=False)
    vertical = field(w.IntRangeSlider, "Top / bottom pixels", min=0, max=1, value=(0, 1),
                     continuous_update=False)
    left = field(w.FloatText, "Left axis value", value=200)
    right = field(w.FloatText, "Right axis value", value=0)
    down = check("Downward peaks (%T)")
    scan = check("Thin scanned IR trace (crop out text)")
    unit = select("Printed IR axis", ["cm⁻¹", "µm", "nm"])
    contrast = field(w.BoundedIntText, "Ink contrast (0 = auto)", min=0, max=255, value=0)
    threshold = field(w.FloatSlider, "Prominence", min=.01, max=.99, value=.1,
                      step=.01, continuous_update=False)
    extract = button("Extract peaks", "search", True)
    extract.disabled = True
    auto = button("Read horizontal axis", "arrows-h")
    split = check("Read split IR scale (cm⁻¹)")
    extend = check("Keep my horizontal crop (extrapolate beyond outer ticks)")
    auto.disabled = True
    axis_note = w.HTML()
    inner = field(w.Textarea, "Interior ticks", rows=3, continuous_update=False)
    assist = button("Find intermediate ticks", "arrows-h")
    assist.disabled = True
    tick_preview = w.HTML()
    anchors = w.VBox([w.HTML("For a warped NMR scan, set both endpoints first. Enter interior "
                             "<b>pixel ppm</b> pairs from left to right, one per line. "
                             "Use page pixels. Clear the field for a straight axis."),
                      line(inner, assist), tick_preview])
    ticks = None

    def forget_ticks(*_):
        nonlocal ticks
        ticks = None
        inner.value = ""
        tick_preview.value = ""
        axis_note.value = ""
    review = field(w.Textarea, "Reviewed peaks", rows=7)
    groups, reset_groups = _group_editor(w, field, select, button, line, check, review)
    use = button("Send to unknowns", "arrow-right")
    compare = button("Send to overlay", "exchange")
    keep = check("Keep other evidence in Compare unknowns")
    preview, status, annotated, advice, links = (w.HTML() for _ in range(5))
    image = None
    ready = False

    def box():
        a, b = horizontal.value
        c, d = vertical.value
        return a, c, b, d

    def edit(*_):
        compare.disabled = not ready or not review.value.strip()
        use.disabled = compare.disabled or kind.value == "EI"
        links.value = ""
        if not compare.disabled:
            try:
                rows = _reviewed(review.value, kind.value)
            except ValueError:
                return
            csv = "position\n" + "".join(f"{row[0]}\n" for row in rows)
            links.value = (f'<a download="{kind.value}-positions.csv" href="data:text/csv;base64,'
                           f'{b64encode(csv.encode()).decode()}">Download reviewed positions</a>')

    def invalidate(*_):
        nonlocal ready
        ready = False
        reset_groups()
        status.value = annotated.value = ""
        review.value = ""
        edit()

    def crop(*_):
        invalidate()
        if image is not None:
            preview.value = _preview(image, box())
            mark_ticks()

    def mark_ticks(*_):
        tick_preview.value = ""
        if image is None or not inner.value.strip():
            return
        try:
            points = _nmr_ticks(inner.value, horizontal.value, left.value, right.value)
        except ValueError as exc:
            tick_preview.value = escape(str(exc))
            return
        a, _, b, bottom = box()
        strip = image.crop((a, max(0, bottom - 14), b + 1, min(image.height, bottom + 90)))
        pen = ImageDraw.Draw(strip)
        for x, _ in points:
            pen.line((round(x - a), 0, round(x - a), 12), fill="#ca1861", width=2)
        tick_preview.value = _preview(strip)

    def find_ticks(_):
        if image is None:
            return
        try:
            from ._tick_assist import _assist
            points = _assist(image, box(), left.value, right.value)
            inner.value = "\n".join(f"{x:g} {p:g}" for x, p in points[1:-1])
            axis_note.value = "Check the estimated tick positions and ppm against the printed scale."
        except ValueError as exc:
            axis_note.value = escape(str(exc)) + " Existing calibration retained."

    def clear_file(*_):
        nonlocal image
        image = None
        preview.value = ""
        extract.disabled = True
        auto.disabled = True
        assist.disabled = True
        forget_ticks()
        invalidate()

    def change_kind(*_):
        forget_ticks()
        invalidate()
        left.value, right.value = {"13C": (200, 0), "1H": (12, 0),
                                    "IR": (4000, 400), "EI": (0, 200)}[kind.value]
        down.value = kind.value == "IR"
        scan.value = False
        scan.layout.display = "" if kind.value == "IR" else "none"
        anchors.layout.display = "" if kind.value in ("1H", "13C") else "none"
        unit.layout.display = scan.layout.display
        split.layout.display = scan.layout.display
        split.value = False
        unit.index = 0
        contrast.value = 0
        keep.layout.display = "none" if kind.value == "EI" else ""
        advice.value = {
            "1H": "Combine lines into signal centres. To send to unknowns, add splitting and absolute "
                  "H count on every line, e.g. <b>1.2 t 3</b>. Heights are not integrals.",
            "13C": "One centre per line in ppm. Remove solvent and reference peaks.",
            "IR": "Select the printed unit before extracting. Review in cm⁻¹. "
                  "Only 400–4000 cm⁻¹ can be sent to the mid-IR tools. Uncheck downward peaks for absorbance. "
                  "An undetected band is not evidence of absence.",
            "EI": "One m/z per line. Send to Overlay only. A fragment is not a neutral exact mass.",
        }[kind.value]

    def preview_file(action):
        nonlocal image
        clear_file()
        try:
            if action is demo:
                kind.value = "13C"
                change_kind()
                source = _demo()
            else:
                from ._spectrum_image import _page
                if not upload.value:
                    raise ValueError("Choose an image or PDF before previewing.")
                source = _page(bytes(upload.value[0]["content"]), page=page.value)
            for slider, size in ((horizontal, source.width), (vertical, source.height)):
                slider.max = size-1
                slider.value = (0, size-1)
            if action is demo:
                horizontal.value = (50, 1050)
                vertical.value = (30, 299)
            image = source
            crop()
            status.value = ("Simulated practice image." if action is demo else
                            f"Page/image size: {image.width} × {image.height} pixels. Check the axis values.")
            extract.disabled = False
            auto.disabled = False
            assist.disabled = False
        except Exception as exc:
            status.value = escape(str(exc))

    def calibrate(_):
        nonlocal ticks
        if image is None:
            return
        auto.disabled = True
        axis_note.value = "Reading tick labels…"
        try:
            from ._axis_reader import _axis
            if split.value:
                from ._split_axis import _split_axis
                if unit.index or extend.value:
                    raise ValueError("Use cm⁻¹ and turn off crop extrapolation for a split scale.")
                result = _split_axis(image)
            else:
                result = _axis(image, kind.value)
            if extend.value:
                from ._axis_reader import _crop_axis
                result = _crop_axis(result, horizontal.value)
            horizontal.value = (result["left"], result["right"])
            left.value, right.value = result["x_left"], result["x_right"]
            if ticks != result.get("ticks"):
                invalidate()
            ticks = result.get("ticks")
            if kind.value in ("1H", "13C"):
                inner.value = "\n".join(f"{x:g} {p:g}" for x, p in (ticks or ())[1:-1])
            axis_note.value = escape(result["note"]) + " Verify both edges and adjust the vertical crop."
        except Exception as exc:
            axis_note.value = escape(str(exc)) + " For manual calibration, crop to a single linear region."
        finally:
            auto.disabled = False

    def run(_):
        nonlocal ready
        invalidate()
        try:
            from ._spectrum_image import _digitize
            if split.value and (not ticks or unit.index):
                raise ValueError("Read the split axis in cm⁻¹ again after changing horizontal calibration.")
            mapping = (_nmr_ticks(inner.value, horizontal.value, left.value, right.value)
                       if kind.value in ("1H", "13C") else ticks)
            table, marked, warnings = _digitize(image, box=box(), x_left=left.value,
                                                 x_right=right.value, downward=down.value,
                                                  prominence=threshold.value, scan=scan.value, ticks=mapping,
                                                 wavelength=unit.value if unit.index else None,
                                                 contrast=contrast.value or None)
            if kind.value == "IR" and not table.position.between(400, 4000).all():
                warnings.append("Outside mid-IR range: download the positions or edit the list before transfer.")
            annotated.value = _preview(marked)
            ready = True
            review.value = "\n".join(f"{x:.6g}" for x in table.position)
            if kind.value == "1H" and not table.empty:
                reset_groups((image, box(), table))
            status.value = (f"<b>{len(table)} possible peaks.</b> Check the marked image before transfer. "
                            + " ".join(escape(str(item)) for item in warnings))
        except Exception as exc:
            status.value = escape(str(exc))

    def send(action):
        try:
            if not ready:
                raise ValueError("Extract peaks first.")
            values = _reviewed(review.value, kind.value, action is use)
            if kind.value == "IR" and any(not 400 <= row[0] <= 4000 for row in values):
                raise ValueError("Only 400–4000 cm⁻¹ can be transferred. Check units or download positions instead.")
            transfer(kind.value, values, action is compare, keep.value)
            status.value = f"Transferred {len(values)} reviewed positions."
        except ValueError as exc:
            status.value = escape(str(exc))

    def open_image(file):
        page.value = 1
        upload.value = (file,)
        preview_file(load)

    upload.observe(clear_file, "value")
    page.observe(clear_file, "value")
    kind.observe(change_kind, "value")
    for control in (horizontal, vertical):
        control.observe(crop, "value")
    for control in (left, right, threshold, down, scan, unit, contrast):
        control.observe(invalidate, "value")
    split.observe(invalidate, "value")
    for control in (left, right, horizontal, split, unit):
        control.observe(forget_ticks, "value")
    review.observe(edit, "value")
    for control in (demo, load):
        control.on_click(preview_file)
    extract.on_click(run)
    auto.on_click(calibrate)
    assist.on_click(find_ticks)
    inner.observe(invalidate, "value")
    inner.observe(mark_ticks, "value")
    for control in (use, compare):
        control.on_click(send)
    change_kind()
    panel = w.VBox([
        w.HTML("<b>1 · Select one spectrum</b> · PNG, JPEG or PDF. Files are processed in the notebook kernel."),
        line(upload, page, load, demo), line(kind, unit, down, scan),
        w.HTML("<b>2 · Calibrate</b> · Match the pink edges to two labelled ticks. "
               "Exclude text, axes and other panels. Use a linear scale unless reading a split IR axis. "
               "Changing calibration clears the draft below."),
        line(auto, split, extend), axis_note, line(horizontal, vertical), preview, line(left, right),
        anchors, line(threshold, contrast, extract), status, annotated,
        w.HTML("<b>3 · Review</b> · Correct, add or delete positions. The image shows the original detections."),
        groups, advice, line(review, links), keep,
        w.HTML("Send to unknowns starts a blank investigation unless you keep other evidence. "
               "Replacing NMR clears dependent cross-peaks. Overlay keeps its current molecule."),
        line(use, compare)])
    return panel, open_image
