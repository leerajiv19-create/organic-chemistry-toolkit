"""Local drawing review for the Problems dashboard."""

from html import escape
from io import BytesIO

from PIL import Image, ImageDraw
from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors

from . import _drawing_reader as reader
from . import _hand_labels as labels
from ._image_lab import _preview
from ._problem import _structure, _parse_problem
from ._spectrum_image import _page


def _example():
    page = Image.new("RGB", (1000, 270), "white")
    for x, smiles in ((10, "CC(=O)c1ccccc1"), (590, "CC(O)c1ccccc1")):
        page.paste(Draw.MolToImage(Chem.MolFromSmiles(smiles), size=(400, 260)), (x, 5))
    pen = ImageDraw.Draw(page)
    pen.line((436, 135, 564, 135), fill="black", width=3)
    pen.polygon([(564, 135), (544, 127), (544, 143)], fill="black")
    return page


def _thumbnail(image):
    copy = image.copy()
    copy.thumbnail((335, 215))
    out = BytesIO()
    copy.save(out, format="PNG")
    return out.getvalue()


def _drawing_panel(w, field, select, button, line, draft):
    upload = w.FileUpload(description="Choose drawing", accept=".png,.jpg,.jpeg,.pdf")
    page = field(w.BoundedIntText, "Drawing page", min=1, max=100000, value=1)
    index_pdf = button("Index exam PDF", "list")
    find_questions = button("Find exam questions", "search")
    questions = w.Dropdown(description="Exam question", options=(), layout=w.Layout(width="95%"))
    question_text = w.HTML()
    question_view = w.Image(format="png")
    copy_question = button("Load selected question", "arrow-down")
    question_panel = w.VBox([questions, question_text, question_view, copy_question])
    entries = []
    pages = w.Dropdown(description="Exam page", options=(), layout=w.Layout(width="95%", display="none"))
    example = button("Try arrow example", "flask")
    install = button("Download MolVec", "download")
    install_labels = button("Download label model", "download")
    install_labels.layout.display = "none" if labels._path().is_file() else ""
    setup = w.HTML()
    install.layout.display = "none" if reader._jar().is_file() else ""
    x = field(w.IntRangeSlider, "Drawing left / right", min=0, max=1, continuous_update=False)
    y = field(w.IntRangeSlider, "Drawing top / bottom", min=0, max=1, continuous_update=False)
    photo = w.Checkbox(description="Uneven lighting", indent=False, value=True)
    single = button("Read molecule", "search", True)
    pair = button("Read arrow scheme", "long-arrow-right")
    handwriting = button("Read hand drawing", "pencil")
    label_only = button("Read chemical label", "font")
    find = button("Find reaction rows", "search")
    pick = w.Dropdown(description="Reaction row")
    row_preview = w.Image(format="png")
    read_row = button("Read selected row", "eye")
    row_controls = w.VBox([line(pick, read_row), row_preview])
    condition = field(w.Text, "Reagent profile")
    row_temperature = field(w.Text, "Row temperature (°C)")
    medium = field(w.Text, "Reaction solvent")
    partner = field(w.Text, "Partner SMILES")
    formula = field(w.Text, "Product formula")
    major = w.Checkbox(description="Major product requested", indent=False)
    rows = []
    boxed = {}
    preview, status = w.HTML(), w.HTML()
    review = w.VBox()
    role = select("Use as", ["Structure", "Add to stock", "Set target"])
    accept = button("Use reviewed drawing", "check")
    source = None
    edits = []
    controls = w.VBox([line(x, y), preview, line(single, pair, photo),
                       line(handwriting, label_only, find), row_controls])
    actions = line(role, accept)

    def download(action):
        action.disabled = True
        try:
            if action is install_labels:
                labels._install()
                setup.value = "Label model verified. Label recognition now works offline."
            else:
                reader._java()
                reader._install()
                setup.value = "MolVec verified. Reading now works offline."
            action.layout.display = "none"
        except (OSError, ValueError) as exc:
            setup.value = escape(str(exc))
        finally:
            action.disabled = False

    def crop():
        return x.value[0], y.value[0], x.value[1], y.value[1]

    def clear_review(*_):
        edits.clear()
        review.children = ()
        actions.layout.display = "none"
        status.value = ""

    def invalidate(*_):
        clear_review()
        entries.clear()
        questions.options = ()
        question_panel.layout.display = "none"
        rows.clear()
        boxed.clear()
        pick.options = ()
        row_controls.layout.display = "none"
        controls.layout.display = "" if source is not None else "none"
        preview.value = (_preview(source, crop()).replace("Spectrum preview", "Drawing preview")
                         if source is not None else "")

    def show(image):
        nonlocal source
        source = None
        invalidate()
        if min(image.size) < 16:
            raise ValueError("The drawing is too small to read.")
        for slider, size in ((x, image.width), (y, image.height)):
            slider.max = size - 1
            slider.value = (0, size - 1)
        source = image
        invalidate()

    def load(action):
        nonlocal source
        source = None
        if pages.options and getattr(action, "owner", None) is page:
            pages.value = page.value if 1 <= page.value <= len(pages.options) else None
        if action is example or getattr(action, "owner", None) is upload:
            pages.options = ()
            pages.layout.display = "none"
            if upload.value and page.value != 1:
                page.value = 1
                return
        invalidate()
        try:
            if action is example:
                upload.value = ()
                page.value = 1
                show(_example())
            elif upload.value:
                show(_page(bytes(upload.value[0]["content"]), page.value, reaction_prompt=True))
        except (ValueError, ImportError, OSError, RuntimeError) as exc:
            status.value = escape(str(exc))

    def index_exam(_):
        from ._exam_sheet import _index_pdf
        try:
            if not upload.value:
                raise ValueError("Choose an exam PDF first.")
            pages.options = _index_pdf(bytes(upload.value[0]["content"]))
            pages.layout.display = ""
            status.value = "Select a page to inspect. Topics are text hints. Use Find reaction rows for product blanks."
        except (ValueError, ImportError, OSError, RuntimeError) as exc:
            status.value = escape(str(exc))

    def jump(change):
        if change.new:
            page.value = change.new

    def inspect_question(*_):
        if questions.value is None or not entries:
            return
        _, prompt, image, text = entries[questions.value]
        question_text.value = escape(prompt)
        question_view.value = _thumbnail(image) if image else b""
        question_view.layout.display = "" if image else "none"
        copy_question.disabled = not text

    def extract(_):
        from ._exam_arrows import _curved_rows
        from ._exam_questions import _questions
        invalidate()
        try:
            if source is None or not upload.value:
                raise ValueError("Choose an exam PDF and page first.")
            data = bytes(upload.value[0]["content"])
            if not data.lstrip().startswith(b"%PDF-"):
                raise ValueError("Choose a PDF with selectable text.")
            for i, (image, text) in enumerate(_curved_rows(source), 1):
                entries.append((f"Curved arrows {i}", "Check the donor, acceptor and arrow directions.",
                                image, text))
            for label, task, prompt, structures in _questions(data, page.value):
                text = ""
                if task in {"draw name", "spectra", "proton nmr"}:
                    from ._paper_scan import _form
                    text = _form(task, structures)
                    if task == "spectra":
                        prompt += " Transcribe evidence and delete unused lines. Add Candidates for unsupported formulas."
                elif task in {"relationship", "configuration", "carbon classes", "acidity", "basicity", "carbocation stability",
                            "aromaticity", "hybridization", "resonance", "naming", "conformation"}:
                    text = f"Task: {task}\nStructures: " + "; ".join(structures)
                    if not structures:
                        prompt += " Enter SMILES after Structures."
                elif task == "mechanism":
                    text = "Task: mechanism\nSubstrate: \nReagent: "
                    prompt += " Enter a substrate and supported reagent."
                elif task == "synthesis":
                    text = "Task: synthesis\nStructures: \nReagents: "
                    prompt += " Enter the structure chain and reagents, using ? for missing clues."
                entries.append((f"{label} · {task}", prompt, None, text))
            if not entries:
                raise ValueError("No supported questions found. Inspect this page or use Find reaction rows.")
            questions.options = [(item[0], i) for i, item in enumerate(entries)]
            questions.index = 0
            inspect_question()
            question_panel.layout.display = ""
            status.value = "Whole page. Check each question. Prompts without a matching form are for reading only."
        except (ValueError, RuntimeError, ImportError, OSError) as exc:
            status.value = escape(str(exc))

    def copy_selected(_):
        if questions.value is not None and entries and entries[questions.value][3]:
            draft.value = entries[questions.value][3]
            status.value = "Review Problem text below, complete any missing structures, then click Open problem."

    def entry(image, label, mode, condensed="", *, paired=False):
        edit = field(w.Text, label, continuous_update=False)
        edits.append(edit)
        original = w.Image(value=_thumbnail(image), format="png")
        proposed = w.Image(format="png")
        info = w.HTML()
        evidence = w.HTML()
        alternatives = w.VBox()

        def redraw(*_):
            proposed.value = b""
            try:
                smiles = _structure(edit.value.strip())
                mol = Chem.MolFromSmiles(smiles)
                proposed.value = _thumbnail(Draw.MolToImage(mol, size=(335, 215)))
                unknown = sum(s.specified == Chem.StereoSpecified.Unspecified
                              for s in Chem.FindPotentialStereo(mol))
                info.value = escape(rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True))
                if unknown:
                    info.value += f" · {unknown} unspecified stereo site(s); check the original."
            except (ValueError, RuntimeError):
                info.value = "Enter corrected SMILES and press Enter."

        edit.observe(redraw, "value")

        def preview_option(name, smiles):
            choose = button("Preview " + name, "eye")
            choose.disabled = not smiles
            choose.on_click(lambda _: setattr(edit, "value", smiles))
            return line(choose, w.HTML(f"<code>{escape(smiles or 'unreadable')}</code>"))

        def label_options():
            typed = field(w.Text, "Chemical label", continuous_update=False)
            apply = button("Preview label", "eye")

            def translate(_):
                try:
                    edit.value = labels._resolve(typed.value)
                    redraw()
                except ValueError as exc:
                    edit.value = ""
                    info.value = escape(str(exc))

            apply.on_click(translate)
            typed.observe(lambda _: setattr(edit, "value", ""), "value")
            manual = line(typed, apply)
            alternatives.children = (manual,)
            raw, suggestions = labels._read(image)
            evidence.value = ("<b>Read as:</b> " + escape(" / ".join(raw) or "unreadable")
                              + ". Check case and subscripts. Preview a match or type the label.")
            choices = [preview_option(name + (" (correction)" if corrected else ""), smi)
                       for name, smi, corrected in suggestions]
            alternatives.children = (*choices, manual)

        try:
            if paired:
                edit.value = condensed
                evidence.value = ("Both printed structures passed the bond and label checks."
                                  if condensed else "Possible pair. Check both drawings before using the preview.")
            elif mode is read_row and rows[pick.value][0].info.get("choice_row"):
                edit.value = condensed
                evidence.value = ("Check the proposed substrate against the box." if condensed else
                                  "Could not verify the substrate. Enter the structure manually.")
            elif condensed:
                edit.value = condensed
                evidence.value = "Read from PDF labels. Check bonds and stereochemistry against the original."
            elif mode is label_only:
                label_options()
            elif mode is handwriting:
                from ._handwriting import _proposals
                proposals, notes = _proposals(image)
                evidence.value = ("<b>Handwriting:</b> Check the ring size and every bond. "
                                  + escape(" ".join(notes)))
                alternatives.children = tuple(preview_option(name, value) for name, value in proposals)
                if not proposals:
                    info.value = "No usable proposal. Try a closer crop or enter SMILES."
            else:
                read_structure = reader._printed_readings if mode is read_row else reader._review_readings
                readings = read_structure(image, photo.value)
                if len(set(readings)) > 1:
                    evidence.value = ("<b>Photo readings disagree.</b> Preview a reading or type a correction. "
                                      "Check it against the original before transfer.")
                    names = (("first grayscale", "second grayscale", "enlarged grayscale", "bridge (no stereo)",
                              "bridge perspective")
                             if mode is read_row else ("high contrast", "grayscale", "thin strokes"))
                    if mode is read_row and len(readings) >= 4:
                        from ._bridge_geometry import _confirmed_bridge
                        bridge = _confirmed_bridge(image, readings)
                        if bridge:
                            edit.value = bridge
                            evidence.value = ("<b>Upright bridge perspective.</b> The grayscale readings disagree. "
                                              "One supports the cage connectivity. Two geometry checks resolve "
                                              "the crossing and Br direction. Verify the interrupted rear bond "
                                              "and downward Br before transfer, or choose another preview.")
                        else:
                            evidence.value += " Check the bridge crossing and substituent direction. Perspective stereo assumes an upright drawing."
                    alternatives.children = tuple(preview_option(n, s) for n, s in zip(names, readings))
                elif readings[0]:
                    edit.value = readings[0]
                else:
                    info.value = "No usable reading. Try a cleaner crop or enter SMILES."
        except (ValueError, OSError, RuntimeError) as exc:
            info.value = escape(str(exc))
        return w.VBox([line(original, proposed), evidence, alternatives, line(edit, info)])

    def choose(*_):
        clear_review()
        if pick.value is not None and rows:
            row_preview.value = _thumbnail(rows[pick.value][0])

    def read(action):
        from ._reaction_rows import _rows, _conditions
        if action is read_row:
            clear_review()
        else:
            invalidate()
        if source is None:
            return
        single.disabled = pair.disabled = handwriting.disabled = label_only.disabled = True
        try:
            a, b, c, d = crop()
            region = source.crop((a, b, c + 1, d + 1))
            if action is find:
                rows.extend(_rows(region, with_hints=True))
                if region.size == source.size:
                    from ._boxed_rows import _boxed_rows
                    for view, substrate, smi, profile, note in _boxed_rows(source):
                        boxed[len(rows)] = (smi, profile, note)
                        rows.append((view, substrate, None, None, ""))
                if not rows:
                    raise ValueError("No blank product rows found. Crop to one clean column with right arrows.")
                pick.options = [(f"{i+1} · {boxed[i][1][0] or 'Review'}" if i in boxed else str(i+1), i)
                                for i in range(len(rows))]
                pick.index = 0
                choose()
                row_controls.layout.display = ""
                status.value = "Check the selected row, then click Read selected row."
                return
            if action is read_row:
                if pick.value is None or not rows:
                    raise ValueError("Find reaction rows and select a row first.")
                view, molecule, above, below, hint = rows[pick.value]
                smi, suggestion, evidence = boxed.get(pick.value, ("", None, ""))
                if not smi and not view.info.get("choice_row") and region.size == source.size and max(region.size) <= 1800:
                    from ._diaryl_reader import _diaryl
                    smi = _diaryl(molecule, source.info.get("reaction_spans"))
                try:
                    if not suggestion:
                        evidence, suggestion = _conditions(above, below)
                    elif suggestion[0] == "MsCl/base":
                        from ._boxed_rows import _base
                        if _base(view):
                            suggestion = ("MsCl/base", "pyridine", "")
                        else:
                            suggestion = None
                except (ValueError, RuntimeError, OSError) as exc:
                    evidence, suggestion = str(exc), None
                condition.value, medium.value, partner.value = suggestion or ("", "", "")
                row_temperature.value = view.info.get("row_temperature", "")
                pair_options = ()
                proposed = ()
                if not suggestion and not smi and pick.value not in boxed:
                    from ._paired_drawing import _paired_preview
                    from ._paired_geometry import _confirmed_pair
                    try:
                        proposed = _paired_preview(molecule, above, below)
                    except (ValueError, RuntimeError, OSError):
                        proposed = ()
                if proposed:
                    diene, alkene = proposed
                    def preview_pair(_):
                        edits[0].value = diene
                        partner.value = alkene
                        condition.value = "Furan [4+2]"
                        medium.value = ""
                    drawing = Draw.MolsToGridImage([Chem.MolFromSmiles(s) for s in proposed],
                                                   molsPerRow=2, subImgSize=(230, 140), returnPNG=True)
                    pair_options = (w.Image(value=drawing, format="png"),)
                    if photo.value and _confirmed_pair(molecule, above, below, proposed):
                        smi = diene
                        partner.value = alkene
                        condition.value = "Furan [4+2]"
                        evidence = ("Mild heating, irreversible conditions. Check the ring oxygen, "
                                    "methyl branch and two nitriles on the same side of the double bond.")
                    else:
                        use_pair = button("Preview reactant pair", "eye")
                        use_pair.on_click(preview_pair)
                        pair_options += (use_pair,)
                structure = entry(molecule, "Drawing SMILES", action, smi, paired=bool(proposed))
                formula.value = hint
                major.value = (source.info.get("major_product") is True or
                               (source.info.get("single_major") is True and len(rows) == 1
                                and region.size == source.size))
                review.children = (structure, *pair_options, w.HTML("Check conditions: " + escape(evidence)),
                                    line(condition, medium, partner), line(major, row_temperature), line(formula, w.HTML(
                                       "Check against the question. Clear to see all candidates.")))
            elif action is pair:
                left, right = reader._scheme(region)
                review.children = (entry(left, "Starting SMILES", action), entry(right, "Target SMILES", action))
            else:
                review.children = (entry(region, "Drawing SMILES", action),)
            role.layout.display = "none" if action in (pair, read_row) else ""
            actions.layout.display = "flex"
            status.value = ("<b>Original → proposed redraw.</b> Check every label, ring, bond order, "
                            "charge, wedge and E/Z assignment. Verify any EtO label is an ethoxy group. "
                            "Edit SMILES and press Enter to redraw.")
        except (ValueError, OSError, RuntimeError) as exc:
            status.value = escape(str(exc))
        finally:
            single.disabled = pair.disabled = handwriting.disabled = label_only.disabled = False

    def use(_):
        try:
            values = [_structure(edit.value.strip()) for edit in edits]
            if not values or any("." in s for s in values):
                raise ValueError("Check each entry is one connected molecule.")
            if rows:
                lines = [f"Substrate: {values[0]}", f"Reagent: {condition.value.strip()}"]
                if medium.value.strip():
                    lines.append("Solvent: " + medium.value.strip())
                if row_temperature.value.strip():
                    lines.append("Temperature: " + row_temperature.value.strip())
                if partner.value.strip():
                    lines.append("Partner: " + partner.value.strip())
                if formula.value.strip():
                    lines.append("Product formula: " + formula.value.strip())
                if major.value:
                    lines.append("Request: major product")
                text = "\n".join(lines)
                _parse_problem(text)
                draft.value = text
                status.value = "Click Open problem, check conditions, then Predict reaction."
                return
            if len(values) == 2:
                draft.value = ">>".join(values)
            elif role.value == "Structure":
                draft.value = values[0]
            else:
                left, arrow, right = draft.value.strip().partition(">>")
                if not arrow:
                    left = right = ""
                if role.value == "Add to stock":
                    left = ".".join(filter(None, [left, values[0]]))
                else:
                    right = values[0]
                draft.value = left + ">>" + right
            status.value = ("Copied to Problem text. Complete both sides before opening a scheme. "
                            "The arrow requests a stock search; no reagents were inferred.")
        except (ValueError, RuntimeError) as exc:
            status.value = escape(str(exc))

    for control in (x, y, photo):
        control.observe(invalidate, "value")
    page.observe(load, "value")
    pages.observe(jump, "value")
    index_pdf.on_click(index_exam)
    find_questions.on_click(extract)
    questions.observe(inspect_question, "value")
    copy_question.on_click(copy_selected)
    pick.observe(choose, "value")
    upload.observe(load, "value")
    for widget, handler in ((example, load), (install, download), (install_labels, download),
                            (single, read), (pair, read), (handwriting, read), (label_only, read),
                            (find, read), (read_row, read), (accept, use)):
        widget.on_click(handler)
    invalidate()
    box = w.Accordion(children=[w.VBox([
        w.HTML("Use <b>Find reaction rows</b> for a column of product questions with blank right sides. "
               "For a completed scheme crop one molecule or a single right arrow with one molecule on each side. "
               "For handwriting use <b>Read hand drawing</b> for bonds or <b>Read chemical label</b> "
               "for one abbreviation such as MeOH. Images stay in the notebook kernel. "
               "MolVec uses Java (1.4 MB engine from Maven Central). Optional label OCR uses "
               "ONNX Runtime and a 21 MB model from ModelScope. Downloads are one-time."),
        line(install, install_labels, setup), line(upload, page, example), line(index_pdf, find_questions),
        pages, question_panel, controls, status, review, actions,
    ])], selected_index=None)
    box.set_title(0, "Read molecular drawings · photo, scan or PDF")
    return box
