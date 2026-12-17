"""Page navigation and editable offline exam questions."""
from contextlib import closing
from html import escape
import re

from rdkit import Chem
from rdkit.Chem import Draw


_TOPICS = {
    "proton nmr": r"\b(?:predict|draw|sketch)\b.{0,100}\b(?:1h|¹h|proton)\s*nmr\b",
    "spectra": r"\b(?:propose|deduce|identify|determine)\b.{0,140}\b(?:spectra|spectrum)\b",
    "draw name": r"\bdraw the structures? of the following compounds?\b",
    "relationship": r"\brelationship\b.{0,100}\b(?:pairs?|structures?|isomers?)\b",
    "configuration": r"\bconfiguration\b.{0,80}\b(?:stereocenters?|chiral centers?|r/s)\b",
    "carbon classes": r"\bprimary\b.{0,80}\bsecondary\b.{0,80}\btertiary\b.{0,50}\bcarbons?\b",
    "hybridization": r"\bhybridi[sz]ation\b",
    "basicity": r"\bbasicity\b|\b(?:strongest|weakest|rank|order)\b.{0,60}\bbases?\b",
    "carbocation stability": r"\bcarbocations?\b.{0,65}\bstab(?:ility|le)\b|\bstab(?:ility|le)\b.{0,65}\bcarbocations?\b",
    "aromaticity": r"\baromaticity\b|\b(?:anti|non)[- ]?aromatic\b|\b(?:is|are)\s+aromatic\b",
    "acidity": r"\bacidity\b|\bpka\b|\b(?:strongest|weakest|rank|order)\b.{0,60}\bacids?\b",
    "resonance": r"\bresonance\b",
    "conformation": r"\b(?:conformations?|conformers?|newman|chair)\b",
    "naming": r"\b(?:iupac|nomenclature|systematic name)\b",
    "mechanism": r"\b(?:mechanisms?|curved arrows?|arrow[- ]pushing)\b",
    "synthesis": r"\b(?:syntheses|synthesis|synthesize|missing reagents?|intermediates?)\b",
    "products": r"\bproducts?\b",
}


def _index_pdf(data):
    """Use text only for navigation. A topic hint is not a solved question."""
    import pypdfium2 as pdf
    from ._spectrum_image import _PDF_LOCK

    pages = []
    try:
        with _PDF_LOCK, closing(pdf.PdfDocument(data)) as document:
            if len(document) > 100:
                raise ValueError("Choose an exam of at most 100 pages.")
            for i in range(len(document)):
                with closing(document[i]) as page, closing(page.get_textpage()) as text:
                    words = " ".join(text.get_text_bounded().lower().split())
                topics = [name for name, pattern in _TOPICS.items() if re.search(pattern, words)]
                pages.append((f"Page {i+1} · " + (", ".join(topics) or "inspect page"), i+1))
    except pdf.PdfiumError as exc:
        raise ValueError("Unable to index this PDF.") from exc
    return pages


def _items(text):
    result = [s.strip() for s in text.split(";")]
    if not all(result):
        raise ValueError("Separate entries with semicolons. Use ? for a missing clue.")
    return result


def _solve(data):
    from ._problem import _structure
    task = data["task"].lower()
    drawings = []
    if task == "proton nmr":
        from ._worked_evidence import _proton_answer
        if set(data) != {"task", "structures"} or len(_items(data["structures"])) != 1:
            raise ValueError("Supply one structure for proton NMR.")
        _structure(data["structures"])
        return _proton_answer(data["structures"])
    if task == "draw name":
        from ._exam_names import _from_name
        if set(data) != {"task", "name"}:
            raise ValueError("Supply one compound after Name.")
        smiles, answer = _from_name(data["name"])
        return dict(task=task, answer=answer, smiles=smiles), answer, [(smiles, "Structure")]
    if task == "arrows":
        from ._exam_arrows import _replay
        if set(data) != {"task", "move", "structures"}:
            raise ValueError("Use Task: arrows, Move and Structures.")
        return _replay(data["move"].lower(), _items(data["structures"]))
    if task == "synthesis":
        from .puzzles import solve_synthesis_puzzle
        if set(data) - {"task", "structures", "reagents", "choices", "partners", "starts"}:
            raise ValueError("Use Structures, Reagents and optional Choices, Partners or Starts.")
        options = {key: _items(data[key]) for key in ("choices", "partners", "starts") if key in data}
        if "partners" in options:
            options["partners"] = [None if s == "-" else s for s in options["partners"]]
        result = solve_synthesis_puzzle(_items(data.get("structures", "")),
                                        _items(data.get("reagents", "")), **options)
        lines = [result["status"], *result["notes"]]
        for step in result["steps"].itertuples():
            label = f"Route {step.answer}, step {step.step}"
            lines.append(f"{label}: {step.substrate} → {step.product} via {step.reagent} "
                         f"({step.rank}). {step.reason}")
            if step.step == 1:
                drawings.append((step.substrate, f"Start {step.answer}"))
            drawings.append((step.product, label))
    elif task == "mechanism":
        from .electron_flow import generate_mechanism
        if set(data) - {"task", "substrate", "reagent", "solvent", "temperature", "path", "partner",
                        "product formula"}:
            raise ValueError("Use Substrate, Reagent and optional Partner, Product formula, Solvent, Temperature or Path.")
        result = generate_mechanism(_structure(data.get("substrate", "")), data.get("reagent", ""),
                                     solvent=data.get("solvent", ""), show=False,
                                     second=_structure(data["partner"]) if "partner" in data else None,
                                     product_formula=data.get("product formula", ""),
                                    temperature=float(data["temperature"]) if "temperature" in data else None,
                                    path_number=int(data["path"]) if "path" in data else None)
        lines = [result["status"], result["reasoning"], *result["notes"]]
        if result.get("surface_paths"):
            drawings.append((data["substrate"], "Alkene"))
            for number, stages in result["surface_paths"].items():
                product = result["candidates"].iloc[number-1].products[0]
                lines.append(f"Surface path {number}: {product}")
                lines.extend(f"{i}. {stage}" for i, stage in enumerate(stages, 1))
                drawings.append((product, f"Surface path {number}"))
        for step in result["steps"].itertuples():
            label = f"Path {step.path}, step {step.step}"
            lines.append(f"{label} ({step.rank}): {step.action}\n{step.electrons_per_arrow} electron(s) "
                         f"per arrow: {step.arrow_guide}\n{step.before} → {step.after}")
            if step.step == 1:
                drawings.append((step.before, f"Start {step.path}"))
            drawings.append((step.after, label))
    else:
        if set(data) != {"task", "structures"} or task not in set(_TOPICS)-{"mechanism", "synthesis", "products", "spectra"}:
            raise ValueError("Choose a task from Problem example and enter its labelled fields.")
        from ._exam_concepts import _concept
        structures = _items(data["structures"])
        for s in structures:
            _structure(s)  # validate without changing atom order
        answer = _concept(task, structures)
        limited = any(x in answer for x in ("no specific chair", "Cannot assign", "Unassigned"))
        return dict(task=task, answer=answer, limited=limited), answer, [(s, f"Structure {i+1}") for i, s in enumerate(structures)]
    return result, "\n".join(lines), drawings


def _answer_images(structures, task):
    from ._resonance_reasoning import _resonance_reasoning
    for i, (s, label) in enumerate(structures, 1):
        mol = Chem.MolFromSmiles(s)
        if task == "resonance":
            result = _resonance_reasoning(mol)
            forms = result[1] if result else list(Chem.ResonanceMolSupplier(mol, maxStructs=6))
            if len(forms) > 1:
                for j, form in enumerate(forms, 1):
                    yield form, f"Structure {i}: drawing {j}"
                continue
        yield mol, label


def _show_answer(w, data, shared):
    report, explanation, structures = _solve(data)
    children = [w.HTML("<div style='white-space:pre-wrap'>" + escape(explanation) + "</div>")]
    if structures:
        options = Draw.MolDrawOptions()
        task = data["task"].lower()
        options.addAtomIndices = bool(report.get("surface_paths")) or task not in {"mechanism", "synthesis", "draw name"}
        images = list(_answer_images(structures[:13], task))
        truncated = len(images) > 12
        images = images[:12]
        png = Draw.MolsToGridImage([m for m, _ in images],
                                   legends=[name for _, name in images], drawOptions=options,
                                   molsPerRow=min(3, len(images)), subImgSize=(300, 185), returnPNG=True)
        children.append(w.Image(value=png, format="png"))
        if truncated:
            children.append(w.HTML("Only the first 12 drawings are shown. See the steps above for all results."))
    if report.get("spectrum_png"):
        children.append(w.Image(value=report["spectrum_png"], format="png"))
    shared["result_callback"](report)
    return children
