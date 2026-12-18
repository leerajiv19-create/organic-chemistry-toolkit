"""Original, offline self-assessment cards and Jupyter study sessions."""

import asyncio
from collections import Counter
from dataclasses import dataclass
from html import escape
from math import ceil
import random
from time import monotonic

from rdkit import Chem

from ._course_examples import _course_lessons
from .chmc42 import _course_topics


@dataclass(frozen=True)
class _Card:
    course: str
    topic: str
    level: str
    question: str
    answer: str
    hint: str
    solution: str
    alternatives: tuple = ()  # Empty for structure entry.


_levels = ("Introductory", "Intermediate", "Advanced")


def _cards(course, rows):
    topics = _course_lessons.get(course, _course_topics)
    for chapter, level, question, answer, hint, solution, *others in rows:
        topic = next(t for t in topics if t.split(" · ")[0] == chapter)
        yield _Card(course, topic, _levels[level - 1], question, answer, hint, solution, tuple(others))


_bank = [
    *_cards("CHMB41", [
        ("1", 1, "How many lone pairs are on neutral nitrogen in methylamine?", "1",
         "Nitrogen contributes five valence electrons.", "Three electrons form bonds to C and two H atoms. The remaining two form one pair.", "0", "2"),
        ("2", 2, "Which acid has the lowest pKa?", "Cl2CHCOOH",
         "Compare stabilization after loss of H⁺.", "Two nearby chlorines withdraw more electron density than one, stabilizing the carboxylate.", "ClCH2COOH", "CH3COOH"),
        ("3", 1, "Which methyl position minimizes crowding in methylcyclohexane?", "Equatorial",
         "Look along the ring axis.", "An axial methyl encounters axial hydrogens at C3 and C5. A chair flip relieves both contacts.", "Axial", "Both equal"),
        ("4", 3, "Draw the mirror image of C[C@H](F)CO.", "C[C@@H](F)CO",
         "Keep the neighbor order fixed.", "There is one stereocenter. Exchange two groups, or reverse @ with the same atom order."),
        ("5", 1, "How many degrees of unsaturation does C5H8 have?", "2",
         "Compare with the saturated open chain.", "C5H12 has four more hydrogens. Divide the deficit by two.", "1", "4"),
        ("6", 2, "Draw the hydration product of 2-methylpropene under aqueous acid.", "CC(C)(C)O",
         "Which protonation gives a tertiary cation?", "Protonate the terminal carbon. Water attacks the tertiary center, then loses a proton."),
        ("7", 2, "Draw the product of but-2-yne with H₂ and Lindlar catalyst. Specify geometry.", "C/C=C\\C",
         "Both hydrogen atoms arrive from one face.", "Syn delivery leaves both methyl groups on the same side. Stop at Z-but-2-ene."),
        ("7", 3, "But-2-yne → ? → trans-but-2-ene. Choose the reducing system.", "Na in liquid NH₃",
         "Distinguish surface addition from stepwise electron transfer.", "Successive electron transfers and protonations favor anti addition. Lindlar instead gives Z.", "H₂, Lindlar", "Excess H₂, Pd"),
        ("8", 3, "Draw the 1,4-adduct of HBr and buta-1,3-diene with E geometry.", "C/C=C/CBr",
         "Number the diene from the protonated end.", "Add H at C1 and Br at C4. Place CH₃ and CH₂Br opposite across C2=C3."),
        ("9", 2, "Draw the organic product of SN2 displacement on bromoethane by iodide.", "CCI",
         "Keep the carbon skeleton.", "Iodide attacks the carbon bonded to bromine. Bromide leaves in the same step."),
        ("9", 3, "Which step determines the rate of an ideal SN1 solvolysis?", "Ionization",
         "The rate law contains only substrate concentration.", "Leaving-group departure forms the cation. Solvent capture and deprotonation follow.", "Solvent capture", "Deprotonation"),
        ("10", 1, "Draw the carbonyl product of oxidizing butan-2-ol.", "CCC(C)=O",
         "Is the alcohol primary or secondary?", "Remove H from oxygen and C2. The new C=O remains at C2, giving butan-2-one."),
    ]),
    *_cards("CHMB42", [
        ("1", 1, "How many π electrons does pyridine have?", "6",
         "The nitrogen lone pair occupies an in-plane orbital.", "Each of three π bonds supplies two electrons. The lone pair is outside the ring π system.", "4", "8"),
        ("2", 2, "Draw the major mononitration product of benzoic acid.", "O=C(O)c1cccc([N+](=O)[O-])c1",
         "Consider the effect of COOH on the arenium ion.", "COOH withdraws density. Meta attack avoids a resonance contributor with positive charge at the carbon bearing COOH."),
        ("3", 2, "An M:M+2:M+4 cluster is roughly 1:2:1. Which halogens fit?", "Two Br",
         "Use two nearly equal-abundance isotopes.", "Two bromines give light/light, two mixed combinations and heavy/heavy. This produces 1:2:1.", "Two Cl", "One Br"),
        ("4", 1, "Which group best fits a very broad 2500–3300 cm⁻¹ band plus a strong 1710 cm⁻¹ band?", "Carboxylic acid",
         "Look for both OH and C=O.", "The unusually broad acid OH accompanies a carbonyl. A simple ketone lacks OH.", "Ketone", "Ether"),
        ("5", 3, "Draw C4H8O with a strong 1715 cm⁻¹ band and ¹H signals: 3H singlet, 2H quartet, 3H triplet.", "CCC(C)=O",
         "Pair the quartet with the triplet.", "One unsaturation is the carbonyl. An ethyl group and an isolated methyl complete butan-2-one."),
        ("5", 2, "How many distinct ¹³C environments are in para-xylene?", "3",
         "Use both mirror planes of the substituted ring.", "Both methyl carbons match, both substituted ring carbons match, and all four CH carbons match.", "4", "5"),
        ("6", 1, "Draw the ester formed from ethanoyl chloride and excess methanol.", "COC(C)=O",
         "Retain the acyl carbon.", "Methanol adds to the carbonyl. Chloride departure and proton transfer leave methyl ethanoate."),
        ("7–8", 2, "Draw the product of propanal plus ethylmagnesium bromide after aqueous workup.", "CCC(O)CC",
         "Count three carbons plus two.", "Ethyl adds to the aldehyde carbon. Protonating the alkoxide gives pentan-3-ol with two identical ethyl groups."),
        ("9", 3, "Which methylene is most easily deprotonated?", "Between two ketones",
         "Draw the conjugate bases.", "The central enolate can place charge on either oxygen. A single carbonyl offers only one such oxygen.", "Beside one ketone", "Between two alkyl groups"),
        ("10", 3, "Draw the self-aldol addition product of acetone before dehydration.", "CC(=O)CC(C)(C)O",
         "One acetone supplies the enolate; one supplies the electrophile.", "Link the donor alpha carbon to the other carbonyl carbon. Protonate that oxygen to obtain a beta-hydroxy ketone."),
        ("11", 1, "Which nitrogen lone pair completes an aromatic sextet?", "Pyrrole",
         "Count the π bonds before including a lone pair.", "Pyrrole has four electrons in two π bonds. The nitrogen pair supplies the last two.", "Pyridine", "Piperidine"),
        ("11", 3, "Nitrobenzene → ? → benzenediazonium chloride. Draw the neutral intermediate before diazotization.", "Nc1ccccc1",
         "What functional group reacts with nitrous acid here?", "Reduce NO₂ to NH₂ while retaining the ring. Aniline is the primary aromatic amine needed for diazotization."),
    ]),
    *_cards("CHMC42", [
        ("28", 1, "A linear sequence gives 75% then 80%. What is the overall yield?", "60%",
         "Carry the isolated material into step two.", "Start with 100 equivalents. Recover 75, then 0.80 × 75 = 60.", "77.5%", "80%"),
        ("28", 2, "Bromomethane → ? → acetic acid. Draw the intermediate formed with NaCN before hydrolysis.", "CC#N",
         "The route must gain one carbon.", "Cyanide displaces bromide through carbon. Hydrolysis converts the nitrile carbon to COOH."),
        ("23", 2, "Protect an aldehyde as a cyclic acetal before hydride reduction elsewhere. Which workup restores it?", "Aqueous acid",
         "Reverse acetal formation.", "Protonation enables C–O cleavage. Water then regenerates the carbonyl and releases the diol.", "Aqueous base", "Dry ether"),
        ("23", 3, "Draw the cyclic acetal of acetone with ethylene glycol.", "CC1(C)OCCO1",
         "Both glycol oxygens bond to the former carbonyl carbon.", "Keep both methyl groups. Connect the carbon to both ends of O–CH₂–CH₂–O to close a five-membered ring."),
        ("24 & 37", 2, "Which radical is favored by selective H abstraction from isobutane?", "Tertiary",
         "Compare the possible carbon radicals.", "Removing the central hydrogen gives a tertiary radical. Removing any methyl hydrogen instead gives a less stable primary radical.", "Primary", "Secondary"),
        ("32", 3, "In the reactive chair of trans-1-bromo-2-methylcyclohexane, which beta carbon has the anti H for E2?", "C6 only",
         "Place bromine axial first.", "Trans-1,2 forces methyl axial at C2 when Br is axial. C6 retains an axial H opposite Br.", "C2 only", "Both"),
        ("33", 3, "For a simple Z boron enolate and an aldehyde in the standard chair aldol model, which relative product is expected?", "Syn",
         "Place the large aldehyde substituent pseudo-equatorial.", "In the preferred chair the Z enolate places the alpha substituent and new beta OH on the same side of the extended chain.", "Anti", "No model preference"),
        ("34 & 35", 1, "Which motion is allowed for thermal ring closure of a 4π diene?", "Conrotatory",
         "Classify the electron count as 4n or 4n+2.", "Four is 4n with n=1. Same-direction terminal rotations give constructive overlap.", "Disrotatory", "Neither"),
        ("34 & 35", 2, "Draw the Diels–Alder product of butadiene and ethene.", "C1=CCCCC1",
         "Keep one double bond.", "Join each diene terminus to one ethene carbon. The middle diene bond becomes the alkene in cyclohexene."),
        ("40", 1, "Which coupling partner identifies a Suzuki coupling with an aryl halide?", "Organoboron",
         "Identify the element transferred from in transmetalation.", "An organoboron reagent supplies the carbon group. Zinc and tin instead suggest Negishi and Stille.", "Organozinc", "Organotin"),
        ("40", 3, "Draw the cross-coupled product of 4-bromoanisole and phenylboronic acid.", "COc1ccc(-c2ccccc2)cc1",
         "Identify both carbons attached to leaving groups.", "Replace C–Br and C–B with a bond between those two aryl carbons. The methoxy group remains para."),
        ("Lab", 1, "A TLC spot travels 3 cm while the front travels 5 cm. What is Rf?", "0.60",
         "Measure both distances from the baseline.", "Divide the spot distance by the solvent-front distance: 3/5 = 0.60, without units.", "1.67", "0.40"),
    ]),
]


def _key(smiles):
    parser = Chem.SmilesParserParams()
    parser.parseName = False
    mol = Chem.MolFromSmiles(smiles, parser)
    if not mol or not mol.GetNumAtoms():
        raise ValueError("Enter valid SMILES or use the drawing editor.")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def _partial_feedback(card, response):
    if card.alternatives or not response:
        return ""
    # Remove only stereo, preserving isotope labels, charge and bond orders.
    def connectivity(smiles):
        mol = Chem.MolFromSmiles(_key(smiles))
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(mol)

    if connectivity(response) == connectivity(card.answer):
        return ("<p><b>Partial-credit feedback (no points):</b> Connectivity matches. "
                "Check missing or different stereochemistry.</p>")
    return ""


def _study(w, line, select, text, button, field, visible, *, profile=None, save=None):
    """Keep per-question counts and latest outcome, never drafts or raw answers."""
    if profile is None:
        profile = {}
    history = profile.setdefault("questions", {})
    courses = list(dict.fromkeys(c.course for c in _bank))
    keys = {c: f"{c.course}:{c.question}" for c in _bank}
    course = select("Course", courses)
    topic = select("Chapter", [])
    level = select("Difficulty", ["All", *_levels])
    from ._tutor import _diagnosis, _lesson_guess, _priority
    mode = select("Mode", ["Practice", "Timed exam", "Adaptive tutor"])
    size = field(w.BoundedIntText, "Questions", min=1, max=len(_bank), value=5)
    minutes = field(w.BoundedIntText, "Minutes", min=1, max=180, value=10)
    start = button("Start session", "play", True)
    retry = button("Retry missed", "repeat")
    revisit = button("Review missed", "book")
    setup = w.VBox([line(course, topic), line(mode, level), line(size, minutes)])
    available, progress, clock, prompt, feedback, review = (w.HTML() for _ in range(6))
    submit = button("Submit answer", "check", True)
    hint = button("Hint", "lightbulb-o")
    advance = button("Next question", "arrow-right")
    skip = button("Skip", "forward")
    finish = button("Finish session", "stop")
    intro = w.HTML("Practice gives immediate feedback. Exams grade at the end; unanswered questions count as missed.")
    focus = w.Checkbox(description="Focus mode", indent=False)
    navigator = select("Question navigator", [])
    flag = button("Flag question", "flag")
    navigation = w.VBox([line(navigator, flag), w.HTML(
        "Jump between questions without submitting. Flag a question to keep the exam open "
        "for review after the last submission. Resubmit edits before finishing.")])
    inputs = w.VBox()
    play = w.VBox([line(clock, focus), navigation, prompt, inputs,
                   line(submit, hint, skip, advance, finish), feedback])
    menu = w.VBox([setup, available, line(start, retry, revisit), progress])
    attempts, correct = Counter(), Counter()
    missed = set()
    deck, results, drafts, flags = [], {}, {}, set()
    current = 0
    updating = False
    deadline = timer = answer = None
    coached = False
    first_tries, hints = {}, Counter()

    def summarize():
        attempts.clear()
        correct.clear()
        missed.clear()
        totals = {name: dict(attempted=0, correct=0, total=0) for name in courses}
        for card in _bank:
            row = totals[card.course]
            row["total"] += 1
            record = history.get(keys[card])
            if not record:
                continue
            row["attempted"] += 1
            row["correct"] += int(record["latest"])
            if not record["latest"]:
                missed.add(card)
            key = (card.course, card.topic)
            attempts[key] += record["attempted"]
            correct[key] += record["correct"]
        profile["courses"] = totals

    def pool():
        return [c for c in _bank if c.course == course.value
                and topic.value in ("All", c.topic) and level.value in ("All", c.level)]

    def refresh(_=None):
        cards = pool()
        n = len(cards)
        start.disabled = not n
        pending = len(missed.intersection(cards))
        retry.disabled = revisit.disabled = not pending
        visible(minutes, mode.value == "Timed exam")
        available.value = (f"{n} available · {min(n, size.value)} drawn without repeats · "
                           f"{pending} to retry with these filters. Retry starts untimed practice.")
        rows = sorted((key for key in attempts if key[0] == course.value),
                      key=lambda k: correct[k] / attempts[k])
        recommendation = ""
        if pending:
            weak = next(k for k in rows if any(c.topic == k[1] and c in missed for c in cards))
            recommendation = f"Review {escape(weak[1])}, then use Retry missed."
        elif any(keys[c] not in history for c in cards):
            recommendation = "Try a new question from this selection."
        elif cards:
            recommendation = "Try a timed exam or choose another chapter."
        progress.value = ("<b>Topic breakdown · correct / attempted (all sessions)</b><br>"
                          + "<br>".join(f"{escape(k[1])}: {correct[k]}/{attempts[k]}" for k in rows)
                          + (f"<p><b>Recommended:</b> {recommendation}</p>" if recommendation else ""))
        if mode.value == "Adaptive tutor":
            errors = Counter(history.get(keys[c], {}).get("mistake") for c in cards)
            errors.pop(None, None)
            progress.value += ("<p>Missed questions first, then unseen material. Use Hint twice for "
                               "progressive help. A retry teaches the correction; the first answer counts.</p>")
            if errors:
                progress.value += "<b>Last unresolved errors</b> · " + escape(
                    " · ".join(f"{kind}: {n}" for kind, n in errors.most_common()))
        if not deck:
            review.value = ""

    def chapters(_=None):
        topic.options = ["All", *dict.fromkeys(c.topic for c in _bank if c.course == course.value)]
        topic.index = 0
        refresh()

    def explain(card, response, ok):
        return (f"<b>{'Correct' if ok else 'Missed'}</b> · {escape(card.question)}<br>"
                f"Your answer: {escape(response or 'Unanswered')} · Answer: <b>{escape(card.answer)}</b>"
                + ("" if ok else _partial_feedback(card, response))
                + (f"<p>{escape(_diagnosis(card, response)[1])}</p>" if coached and not ok else "")
                + f"<br>{escape(card.solution)}")

    def review_missed(_):
        if not deck:
            review.value = "<h3>Missed questions</h3>" + "<hr>".join(
                f"<b>{escape(c.topic)}</b> · {escape(c.question)}<br>"
                f"Answer: <b>{escape(c.answer)}</b><br>{escape(c.solution)}"
                for c in pool() if c in missed)

    def end(reason="Finished"):
        nonlocal timer, deadline
        if not deck:
            return
        if timer:
            timer.cancel()
        if deadline is not None:
            for i in range(len(deck)):
                results.setdefault(i, ("", False))
        deadline = timer = None
        details = []
        counts, scores = Counter(), Counter()
        if coached:
            results.update(first_tries)
        for i, (response, ok) in sorted(results.items()):
            card = deck[i]
            record = history.setdefault(keys[card], dict(attempted=0, correct=0))
            record["attempted"] += 1
            record["correct"] += int(ok)
            record["latest"] = ok
            if ok:
                record.pop("mistake", None)
            elif coached:
                record["mistake"] = _diagnosis(card, response)[0]
            counts[card.topic] += 1
            scores[card.topic] += ok
            details.append((f"Q{i+1} · Flagged · " if i in flags else f"Q{i+1} · ")
                           + explain(card, response, ok))
        summarize()
        deck.clear()
        drafts.clear()
        flags.clear()
        inputs.children = ()
        clock.value = prompt.value = feedback.value = ""
        visible(play, False)
        course.disabled = False
        visible(intro, True)
        visible(menu, True)
        refresh()
        breakdown = " · ".join(f"{escape(t)}: {scores[t]}/{counts[t]}" for t in counts)
        review.value = (f"<h3>{course.value} · {reason} · {sum(scores.values())}/{len(results)} correct</h3>"
                        f"<p><b>Session by topic:</b> {breakdown}</p>" + "<hr>".join(details))
        if results and save is not None:
            save()

    def expired():
        if deadline is not None and monotonic() >= deadline:
            end("Time expired")
            return True
        return not deck

    def tick():
        nonlocal timer
        if expired():
            return
        left = max(0, ceil(deadline - monotonic()))
        clock.value = f"<b>{left // 60}:{left % 60:02d} remaining</b> · Only submitted answers count."
        timer = asyncio.get_running_loop().call_later(1, tick)

    def make_input(card):
        # Keep the same widgets (including the drawing canvas) on a return visit.
        box = w.VBox()
        if card.alternatives:
            options = [card.answer, *card.alternatives]
            random.shuffle(options)
            answer = w.RadioButtons(options=options, index=None, description="Answer")
            box.children = (answer,)
        else:
            answer = text("Answer SMILES")
            draw = button("Draw answer", "pencil")

            def open_editor(_):
                from ._retro_extras import _drawing
                try:
                    canvas = _drawing(answer)
                except (ImportError, OSError) as exc:
                    feedback.value = f"Use SMILES instead. {escape(str(exc))}"
                    return
                box.children = (answer, w.HTML("Click <b>Use drawing</b> before submitting."), canvas)

            draw.on_click(open_editor)
            box.children = (line(answer, draw), w.HTML("Match the structure including any specified stereochemistry."))
        return answer, box

    def display_question(_=None):
        nonlocal updating
        if expired():
            return
        card = deck[current]
        visible(intro, not focus.value)
        visible(navigation, deadline is not None and not focus.value)
        context = "" if focus.value else f"{card.course} · {escape(card.topic)} · {card.level} · "
        prompt.value = f"{context}{current+1}/{len(deck)}<h3>{escape(card.question)}</h3>"
        if deadline is None:
            return
        flag.description = "Unflag question" if current in flags else "Flag question"
        options = []
        for i in range(len(deck)):
            status = "Open" if i not in results else ("Submitted" if results[i][0] else "Skipped")
            mark = " · Flagged" if i in flags else ""
            options.append((f"Q{i+1} · {status}{mark}", i))
        updating = True
        try:
            navigator.options = options
            navigator.value = current
        finally:
            updating = False

    def show(index):
        nonlocal answer, current
        if expired():
            return
        if index == len(deck):
            end()
            return
        current = index
        feedback.value = ""
        if deadline is not None and index in results and results[index][0]:
            feedback.value = f"Last submission: {escape(results[index][0])}. Submit again to replace it."
        visible(advance, False)
        visible(hint, deadline is None)
        submit.disabled = skip.disabled = hint.disabled = False
        if current not in drafts:
            drafts[current] = make_input(deck[current])
        answer, box = drafts[current]
        inputs.children = (box,)
        display_question()

    def jump(change):
        if not updating and deadline is not None and change.new is not None:
            show(change.new)

    def toggle_flag(_):
        if deadline is not None and not expired():
            flags.symmetric_difference_update({current})
            display_question()

    def begin(retry_only=False):
        nonlocal deadline, coached
        if deck:
            return
        cards = [c for c in pool() if not retry_only or c in missed]
        if not cards:
            return
        results.clear()
        first_tries.clear()
        hints.clear()
        coached = mode.value == "Adaptive tutor"
        if coached:
            deck.extend(sorted(cards, key=lambda c: _priority(history.get(keys[c])))[:size.value])
        else:
            deck.extend(random.sample(cards, min(size.value, len(cards))))
        review.value = clock.value = ""
        visible(menu, False)
        course.disabled = True
        visible(play, True)
        if mode.value == "Timed exam" and not retry_only:
            deadline = monotonic() + minutes.value * 60
            tick()
        show(0)

    def grade(skipped=False):
        if expired() or submit.disabled:
            return
        card = deck[current]
        response = "" if skipped else (answer.value or "").strip()
        if not skipped and not response:
            feedback.value = "Enter an answer or choose Skip."
            return
        try:
            ok = response == card.answer if card.alternatives or skipped else _key(response) == _key(card.answer)
        except ValueError as exc:
            feedback.value = escape(str(exc))
            return
        if coached and not skipped and not ok and current not in first_tries:
            first_tries[current] = response, False
            category, clue = _diagnosis(card, response)
            feedback.value = (f"<b>{category} · try again</b><br>{escape(clue)} "
                              "Edit and submit once more, or skip to see the solution.")
            return
        results[current] = (response, ok)
        if deadline is not None:
            # Move forward, wrapping to any untouched questions skipped by a jump.
            order = [(current + step) % len(deck) for step in range(1, len(deck) + 1)]
            remaining = next((i for i in order if i not in results), None)
            if remaining is not None:
                show(remaining)
            elif flags:
                show(next(i for i in order if i in flags))
                feedback.value += "<p>Review flagged questions, resubmit any changes, then choose Finish session.</p>"
            else:
                end()
        else:
            submit.disabled = skip.disabled = hint.disabled = True
            inputs.children = ()
            feedback.value = explain(card, response, ok)
            if coached and current in first_tries:
                feedback.value += "<p>The first attempt remains marked for review.</p>"
            advance.description = "View results" if len(results) == len(deck) else "Next question"
            visible(advance, True)

    def reveal(_):
        if deck and deadline is None and not hint.disabled:
            card = deck[current]
            hints[current] += 1
            feedback.value = "Hint: " + escape(card.hint)
            if coached and hints[current] >= 2:
                feedback.value += "<br>Next step: " + escape(_lesson_guess(card, _bank))

    def next_practice(_):
        if deadline is None and current in results:
            show(current + 1)

    course.observe(chapters, "value")
    for control in (topic, level, mode, size):
        control.observe(refresh, "value")
    start.on_click(lambda _: begin())
    retry.on_click(lambda _: begin(True))
    revisit.on_click(review_missed)
    navigator.observe(jump, "value")
    flag.on_click(toggle_flag)
    focus.observe(display_question, "value")
    submit.on_click(lambda _: grade())
    skip.on_click(lambda _: grade(True))
    advance.on_click(next_practice)
    finish.on_click(lambda _: end())
    hint.on_click(reveal)
    summarize()
    chapters()
    visible(play, False)
    panel = w.VBox([intro, menu, play, review])
    panel.course = course
    return panel
