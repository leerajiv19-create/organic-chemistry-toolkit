"""Selectable exam prompts on one page. Diagram labels are not structures."""

from contextlib import closing
import re
import unicodedata

from ._exam_sheet import _TOPICS


_NUMBER = re.compile(r"^(?:(?:question|q)\s*)?(\d{1,3})(?:[.):](?!\d)|(?=\s+\(\d+\s*(?:pts?|points?)))\s*", re.I)
_PART = re.compile(r"^\(?([A-Za-z])[.)]\s+")
_POINTS = re.compile(r"\(\d+\s*(?:pts?\.?|points?)(?: total)?\)", re.I)
_WORDS = re.compile(r"\b[A-Za-z][a-z]{2,}\b")
_INSTRUCTION = re.compile(
    r"^(?:what|which|why|how|is|are|do|add|give|rank|circle|draw|label|indicate|show|"
    r"provide|identify|describe|predict|complete|name|explain|assign|calculate|for|on|"
    r"match|determine|write|propose|arrange|order|compare|classify|sketch|state)\b", re.I)
_ALCOHOLS = {"CH3OH": "CO", "CH3CH2OH": "CCO", "(CH3)2CHOH": "CC(C)O",
             "(CH3)3COH": "CC(C)(C)O"}


def _lines(text):
    """Order separate text objects vertically; subscripts may be emitted last."""
    count = text.count_chars()
    if not count:
        return []
    bounded = text.get_text_bounded()
    raw = text.get_text_range(0, count) if "alcohols" in bounded.lower() else ""
    if len(raw) != count:
        # Character offsets aren't reliable for every font. Keep prose only.
        return [(line.strip(), []) for line in bounded.splitlines() if line.strip()]
    rows = []
    for match in re.finditer(r"[^\r\n]+", raw):
        line = match.group().strip()
        if not line:
            continue
        first = match.start() + len(match.group()) - len(match.group().lstrip())
        left, _, _, top = text.get_charbox(first)
        glyphs = []
        if len(line) < 160 and re.fullmatch(r"[CHO0-9₂₃(),;\s]+", line) and "H" in line:
            for i in range(first, match.end()):
                if not raw[i].isspace():
                    x, _, right, _ = text.get_charbox(i)
                    glyphs.append((x, right, raw[i]))
        rows.append((-top, left, line, glyphs))
    return [(line, glyphs) for _, _, line, glyphs in sorted(rows)]


def _alcohol_set(glyphs):
    # Require the entire row, including stoichiometric subscripts. Never
    # recover a familiar substring from a longer or substituted alcohol.
    tokens = []
    previous = None
    for left, right, char in sorted(glyphs):
        if previous is None or left - previous > 2.5:
            tokens.append("")
        tokens[-1] += unicodedata.normalize("NFKC", char)
        previous = right
    formulas = " ".join(tokens).replace(",", " ").replace(";", " ").split()
    if len(formulas) == len(_ALCOHOLS) and set(formulas) == set(_ALCOHOLS):
        return [_ALCOHOLS[s] for s in formulas]
    return []


def _task(prompt):
    # Do not classify a multiple-choice stem from vocabulary in a distractor.
    words = re.split(r"\s+(?:i|a)[.)]\s+", prompt, maxsplit=1)[0].lower()
    if re.search(r"\bcurved-arrow|\bmechanisms?\b", words):
        return "mechanism"
    if re.search(r"\bproducts?\b", words) and "reaction" in words:
        return "products"
    if re.search(r"\b(?:correct name|following names|name the following)\b", words):
        return "naming"
    return next((task for task, pattern in _TOPICS.items() if re.search(pattern, words)), "other")


def _question(label, parts, rows):
    prompt = " ".join(parts)
    task = _task(prompt)
    structures = []
    if task == "proton nmr":
        from ._exam_names import _from_name
        name = re.search(r"\bNMR spectrum of ([a-z]+ [a-z]+) (?:would|should) look like\b", prompt, re.I)
        if name:
            try:
                structures.append(_from_name(name[1])[0])
            except ValueError:
                pass
    if (task == "acidity" and len(rows) == 1
            and re.search(r"\b(?:aqueous|water)\b", prompt, re.I)
            and re.search(r"\balcohols\b", prompt, re.I)
            and re.search(r"\b(?:order|rank|arrange|increasing|decreasing)\b", prompt, re.I)):
        structures = _alcohol_set(rows[0])
    return label, task, prompt, structures


def _prompts(lines):
    number = label = ""
    parts = []
    rows = []
    for line, glyphs in [*lines, ("", [])]:
        marker = _NUMBER.match(line)
        body = line[marker.end():] if marker else line
        if marker and _POINTS.match(body):
            body = _POINTS.sub("", body, count=1).lstrip(" .:")
        sub = _PART.match(body)
        if sub and not marker and parts and _task(parts[0]) == "draw name":
            parts.append(line)
            continue
        if sub:
            body = body[sub.end():]
        clean = _POINTS.sub("", body).strip()
        directive = _INSTRUCTION.match(clean) or clean.endswith("?")
        prose = directive or len(_WORDS.findall(clean)) >= 2
        if not line or marker or (sub and (directive or clean.startswith("The "))):
            if parts:
                yield _question(label, parts, rows)
            parts, rows = [], []
            if marker:
                number = marker[1]
            label = number + (sub[1].upper() if sub else "")
            if prose:
                parts.append(body)
        elif not parts or re.match(r"^(?:Initials Points|Page \d+ of \d+)", line, re.I):
            continue
        elif glyphs or re.search(r"(?:OH|CH[₂₃23])", line):
            # An extra, even unrecognized, formula row blocks autofill.
            rows.append(glyphs)
            if prose:
                parts.append(line)
        elif (directive or _POINTS.search(body) or re.search(r"\d[-,].*[a-z]{3}", line)
              or (prose and not re.search(r"\(\d+ (?:pts?|points?)\)[.?!]?$", parts[-1]))):
            parts.append(line)


def _questions(data, page_number):
    """Return label, task, prompt and editable inputs for one 1-based page."""
    import pypdfium2 as pdf
    from ._spectrum_image import _PDF_LOCK

    try:
        with _PDF_LOCK, closing(pdf.PdfDocument(data)) as document:
            if not 1 <= page_number <= len(document):
                raise ValueError("Choose a page in this PDF, starting at 1.")
            with closing(document[page_number - 1]) as page, closing(page.get_textpage()) as text:
                lines = _lines(text)
    except pdf.PdfiumError as exc:
        raise ValueError("Unable to read exam PDF.") from exc
    result = []
    for label, task, prompt, inputs in _prompts(lines):
        if task == "draw name":
            pieces = re.split(r"\s+\(?([A-Za-z])[.)]\s+", prompt)
            if len(pieces) > 1:
                for letter, name in zip(pieces[1::2], pieces[2::2]):
                    result.append((label + letter.upper(), task, pieces[0] + " " + name, [name]))
                continue
        result.append((label, task, prompt, inputs))
    return result
