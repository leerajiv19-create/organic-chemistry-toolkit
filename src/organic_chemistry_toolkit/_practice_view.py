"""Offline question library. Keep attempts local to one dashboard."""

from dataclasses import dataclass
from html import escape
import random
import re
from string import ascii_uppercase

from rdkit import Chem

from ._exam import _bank, _key, _levels
from ._practice_reactions import _reaction_library, _Question
from ._reaction_view import _drawing
from .prediction import reagent_reference


@dataclass(frozen=True)
class _Exercise:
    course: str
    chapter: str
    topic: str
    level: str
    source: str
    prompt: str
    structures: tuple
    original: object


def _library():
    from ._concept_examples import _CONCEPTS

    roles = reagent_reference().set_index("reagent").role
    for q in _reaction_library():
        source = q.source.split(" · ")[-1]
        if source.startswith("Clayden"):
            course, chapter = "Clayden", source.split()[1].split(".")[0]
        else:
            course = "CHEM 3371" if "3371" in source else "CHEM 3451"
            chapter = source.rsplit(" ", 1)[0]
        # Study labels, not inferred yields or measured difficulty.
        level = "Intermediate"
        if " then " in q.reagent or q.reagent in {"ICH2ZnI/ether", "alkoxide/OTs", "BD3"}:
            level = "Advanced"
        elif not q.partner and len(q.answers) == 1 and q.reagent in {"HBr", "HCl", "NaBH4", "H2/Pd-C"}:
            level = "Introductory"
        role = roles[q.reagent]
        yield _Exercise(course, chapter, role[:1].upper() + role[1:], level, q.source, q.prompt,
                        tuple(filter(None, (q.substrate, q.partner))), q)
    for q in _CONCEPTS:
        yield _Exercise("Clayden", q.source.split()[1].split(".")[0], q.topic, q.difficulty,
                        q.source, q.prompt, q.structures, q)
    for q in _bank:
        chapter, _, topic = q.topic.partition(" · ")
        yield _Exercise(q.course, chapter, topic or q.topic, q.level,
                        f"{q.course} · {q.topic}", q.question, (), q)


def _grade_products(text, answers):
    """Compare full sets without losing isotope, geometry or tetrahedral tags."""
    entries = [s.strip() for s in text.split(";")]
    if not all(entries) or len(text) > 4000 or len(entries) > 24:
        raise ValueError("Enter each product once, separated by semicolons.")
    with Chem.rdBase.BlockLogs():
        actual = {_key(s) for s in entries}
    if len(actual) != len(entries):
        raise ValueError("One product was entered twice. Include each structure only once.")
    expected = {_key(s) for s in answers}
    if actual == expected:
        return True, ""
    if actual < expected:
        return False, "Your structures match part of the set. Check for another product or mirror image."
    if expected < actual:
        return False, "The reference is present, but your answer includes extra structures."

    def skeleton(s):
        mol = Chem.MolFromSmiles(s)
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(mol)

    if {skeleton(s) for s in actual} == {skeleton(s) for s in expected}:
        return False, "Connectivity matches. Check missing or different stereochemistry."
    return False, "Check the reacting atoms, bond orders, charges and carbon count."


def _grade_concept(q, text):
    """Accept formatting variants while preserving case-sensitive chemical notation."""
    def normalize(value):
        value = value.translate(str.maketrans("−²³₀₁₂₃₄₅₆₇₈₉", "-230123456789"))
        if q.kind in ("acidity", "basicity"):
            return re.sub(r"\s*>\s*", ">", value.upper())
        if q.kind in ("aromaticity", "meso", "hybridization"):
            value = value.lower().replace("non-aromatic", "nonaromatic")
        return re.sub(r"\s*,\s*", ",", value.strip())

    value = normalize(text)
    if q.kind in ("acidity", "basicity"):
        labels = value.split(">")
        if sorted(labels) != list(ascii_uppercase[:len(q.structures)]):
            raise ValueError("Use each structure letter once, separated by >.")
    elif q.kind in ("charge7", "charge12"):
        if not re.fullmatch(r"[+-]?\d{1,4}", value):
            raise ValueError("Enter the net charge as a signed integer or zero.")
        value = str(int(value))
    elif q.kind in ("base_sites", "lone_pairs", "resonance", "conjugation",
                    "isomers", "pairs", "carbons", "integrals"):
        if not re.fullmatch(r"\d+(?:,\d+)*|none", value):
            raise ValueError("Use whole numbers, separated by commas for a list.")
    if value == normalize(q.expected):
        return True, ""
    if q.kind in ("acidity", "basicity"):
        return False, "Compare the relevant pKa values. Use > with the strongest first."
    if "," in q.expected:
        if len(text.split(",")) != len(q.expected.split(",")):
            return False, "Check the number of entries. Separate the values with commas."
        return False, "Check the sequence against the requested order and the numbered atoms."
    return False, "Check the requested quantity. Choose Show solution for the reasoning."


def _practice_view(w, field, select, button, line, shared, go):
    from ._concept_examples import _Concept, _solve
    from ._problem import _structure

    deck = tuple(_library())
    attempts = {}
    filters = []
    for name, attr in (("Course", "course"), ("Chapter / paper", "chapter"),
                       ("Topic", "topic"), ("Difficulty", "level")):
        options = _levels if attr == "level" else sorted({getattr(q, attr) for q in deck},
                                                        key=lambda x: (not x.isdigit(), int(x) if x.isdigit() else x))
        control = select(name, ["All", *options])
        control.layout.width = "290px"
        filters.append((control, attr))
    picker = select("Question", [])
    picker.layout.width = "98%"
    shuffle = button("Random question", "random")
    clear = button("Clear filters", "undo")
    restart = button("Reset score", "refresh")
    grade = button("Check answer", "check", True)
    reveal = button("Show solution", "eye")
    transfer = button("Run in Reactions", "exchange")
    score, prompt, feedback = w.HTML(), w.HTML(), w.HTML()
    images, solution, response = w.VBox(), w.VBox(), w.VBox()
    answer = field(w.Text, "Your answer")
    answer.layout.width = "98%"
    choices = w.RadioButtons(layout=w.Layout(width="98%"))
    for entry in (answer, choices):
        entry.observe(lambda _: setattr(feedback, "value", ""), "value")
    custom = field(w.Text, "Try other structures")
    custom.layout.width = "98%"
    calculate = button("Calculate", "calculator")
    calculation = w.VBox()
    custom.observe(lambda _: setattr(calculation, "children", ()), "value")
    exercise = w.VBox([prompt, images, response, line(grade, reveal, transfer), feedback, solution])

    def pictures(structures, labels):
        return line(*(w.Image(value=_drawing(Chem.MolFromSmiles(s), label, True), format="png")
                      for s, label in zip(structures, labels)))

    def update_score():
        scored = [result for result in attempts.values() if result is not None]
        score.value = (f"<b>{len(picker.options)} of {len(deck)} questions</b> · Session score: "
                       f"{sum(scored)} / {len(scored)} first attempts · "
                       f"{len(attempts)-len(scored)} revealed without an attempt")

    def display(*_):
        i = picker.value
        exercise.layout.display = "none" if i is None else ""
        shuffle.disabled = not picker.options
        update_score()
        if i is None:
            return
        item = deck[i]
        q = item.original
        answer.value = feedback.value = ""
        solution.children = calculation.children = ()
        reaction = isinstance(q, _Question)
        transfer.layout.display = "" if reaction else "none"
        tags = f"{item.source} · {item.topic} · {item.level}"
        prompt.value = f"<p>{escape(tags)}</p><b>{escape(item.prompt)}</b>"
        labels = ascii_uppercase
        if reaction:
            labels = ["Substrate", "Partner"]
            conditions = " · ".join(filter(None, [q.reagent, q.solvent, "Major product requested" if q.major else ""]))
            prompt.value += "<br>" + escape(conditions)
        if item.structures:
            prompt.value += "<br>" + " · ".join(
                f"{label}: <code>{escape(s)}</code>" for label, s in zip(labels, item.structures))
        images.children = (pictures(item.structures, labels),) if item.structures else ()
        if getattr(q, "alternatives", ()):
            options = [q.answer, *q.alternatives]
            random.shuffle(options)
            choices.options = options
            choices.index = None
            response.children = (choices,)
        else:
            if isinstance(q, _Concept):
                answer.placeholder = {
                    "acidity": "Strongest first, using > between letters",
                    "basicity": "Strongest first, using > between letters",
                    "aromaticity": "aromatic, nonaromatic, antiaromatic or unresolved",
                    "meso": "yes, no or unresolved",
                    "formula": "Case-sensitive molecular formula",
                    "cip": "CIP letters, separated by commas",
                    "hybridization": "Comma-separated, e.g. sp2, sp3",
                }.get(q.kind, "Enter a number or comma-separated list")
            else:
                answer.placeholder = "Product SMILES · separate stereoisomers with semicolons"
                prompt.value += "<br>Enter the complete reference product set as SMILES."
            response.children = (answer,)
        if i in attempts:
            feedback.value = "Already reviewed. Further attempts are unscored."

    def filter_deck(*_):
        options = [(f"{i+1} · {item.source} · {item.prompt}", i) for i, item in enumerate(deck)
                   if all(control.value == "All" or control.value == getattr(item, attr)
                          for control, attr in filters)]
        picker.options = options
        picker.index = 0 if options else None
        display()

    def random_question(_):
        ids = [i for _, i in picker.options if i != picker.value]
        if ids:
            picker.value = random.choice([i for i in ids if i not in attempts] or ids)

    def reset_filters(_):
        for control, _ in filters:
            control.value = "All"

    def compare(_):
        i = picker.value
        if i is None:
            return
        q = deck[i].original
        selection = getattr(q, "alternatives", ())
        text = choices.value if selection else answer.value.strip()
        if not text:
            feedback.value = "Enter or select an answer before checking."
            return
        note = ""
        try:
            if isinstance(q, _Concept):
                ok, note = _grade_concept(q, text)
            elif selection:
                ok = text == q.answer
                if not ok:
                    note = q.hint
            else:
                ok, note = _grade_products(text, q.answers if isinstance(q, _Question) else (q.answer,))
        except (ValueError, RuntimeError) as exc:
            feedback.value = escape(str(exc))
            return
        scored = i not in attempts
        attempts.setdefault(i, ok)
        feedback.value = ("<b>Correct.</b> " if ok else "<b>Not a match.</b> ") + escape(note)
        if not scored:
            feedback.value += " Unscored review."
        update_score()

    def solve_custom(_):
        calculation.children = ()
        item = deck[picker.value]
        try:
            values = tuple(s.strip() for s in custom.value.split(";"))
            if len(values) != len(item.structures):
                raise ValueError(f"Supply {len(item.structures)} structures separated by semicolons.")
            for value in values:
                _structure(value)
            result = _solve(item.original.kind, values)
            calculation.children = (w.HTML("<b>Custom calculation:</b> " + escape(result)),
                                    pictures(values, ascii_uppercase))
        except (RuntimeError, ValueError, IndexError) as exc:
            calculation.children = (w.HTML(escape(str(exc))),)

    def show_solution(action):
        i = picker.value
        if i is None:
            return
        q = deck[i].original
        attempts.setdefault(i, None)
        update_score()
        if action is transfer:
            go("Reactions")
            shared["run_question"](q)
            return
        explanation = q.explanation if hasattr(q, "explanation") else q.solution
        if isinstance(q, _Concept):
            custom.value = "; ".join(q.structures)
            calculation.children = ()
            try:
                result = _solve(q.kind, q.structures)
                live = f"Live calculation: {escape(result)}"
                if result != q.expected:
                    live += " · Disagrees with reference"
            except (RuntimeError, ValueError, IndexError) as exc:
                live = "Calculation unavailable: " + escape(str(exc))
            body = [w.HTML(f"<b>Reference: {escape(q.expected)}</b><br>{escape(explanation)}<br>{live}"),
                    custom, calculate, calculation]
            if q.kind in ("acidity", "basicity"):
                body.insert(1, w.HTML("Class midpoints only. Overlapping ranges do not establish an order. "
                                      "An equals sign means tied estimates. Keep structures in A, B, … order."))
        elif getattr(q, "alternatives", ()):
            body = [w.HTML(f"<b>Answer: {escape(q.answer)}</b><br>{escape(explanation)}")]
        else:
            products = q.answers if isinstance(q, _Question) else (q.answer,)
            body = [w.HTML("<b>Reference:</b> <code>" + escape("; ".join(products)) + "</code><br>"
                           + escape(explanation)),
                    pictures(products, [f"Product {j+1}" for j in range(len(products))])]
        solution.children = tuple(body)

    def reset_score(_):
        attempts.clear()
        display()

    for control, _ in filters:
        control.observe(filter_deck, "value")
    picker.observe(display, "value")
    for control, handler in ((shuffle, random_question), (clear, reset_filters), (grade, compare),
                             (reveal, show_solution), (transfer, show_solution), (calculate, solve_custom),
                             (restart, reset_score)):
        control.on_click(handler)
    filter_deck()
    return w.VBox([w.HTML("First valid answers count once. Showing a solution or running a reaction first "
                          "marks that question as unscored. Scores last for this dashboard."),
                   line(*(control for control, _ in filters)), line(clear, shuffle, restart), score,
                   picker, exercise])
