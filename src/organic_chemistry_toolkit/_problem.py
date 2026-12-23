"""Offline intake for explicit structures, stock schemes and labelled evidence."""

from html import escape
from io import BytesIO
import math
from pathlib import Path

from PIL import Image
from rdkit import Chem

from .analysis import _ION_OFFSETS


_SAMPLES = {
    "Combined spectra": "Formula: C4H8O2\nHRMS: [M+H]+ 89.059706\n"
                        "1H: 1.25 t 3; 2.05 s 3; 4.12 q 2\n13C: 14, 21, 60, 171\nIR: 1740, 1240",
    "Stock to target": "CC=O.CCBr>>CC(O)CC",
    "Predict products": "Substrate: CC(C)Br\nReagent: NaOEt\nTemperature: 80",
    "First ester intermediate": "Substrate: CCOC(=O)CC\nReagent: H3O+\nRequest: first step",
    "First lactone hydride addition": "Substrate: O=C1OCCC1\nReagent: LiAlH4\nRequest: first step",
    "First enol protonation": "Substrate: CC=CO\nReagent: H+\nRequest: first step",
    "Compare alcohol capture and migration": "Substrate: C=CC(C)CC\nReagent: methanol, sulfuric acid",
    "Protect, extend and oxidize": ("Substrate: CC(=O)CCCCBr\nReagent: ethylene glycol/H+ then Mg/THF "
                                    "then butanal then H3O+ then excess water, catalytic acid then PCC"),
    "Single structure": "C[C@H](O)CC",
    "Missing reagent and intermediate": "Task: synthesis\nStructures: C=CCC; ?; CCCC=O\nReagents: ?; PCC\nChoices: BH3; HBr",
    "Mechanism steps": "Task: mechanism\nSubstrate: CC1=CCCC=C1\nReagent: HCl (kinetic)\nPath: 1",
    "Hybridization": "Task: hybridization\nStructures: C=CC#N",
    "Acidity": "Task: acidity\nStructures: CCO; CC(=O)O; Oc1ccccc1",
    "Basicity": "Task: basicity\nStructures: Nc1ccccc1; CCN",
    "Carbocation stability": "Task: carbocation stability\nStructures: C[CH+]C; C[CH2+]; C[C+](C)C",
    "Aromaticity": "Task: aromaticity\nStructures: c1ccccc1; C1=CC=CC=CC=C1; [CH-]1C=CC=C1",
    "Resonance": "Task: resonance\nStructures: CC(=O)[O-]",
    "Conformation": "Task: conformation\nStructures: CCCC",
    "Chair flip": "Task: conformation\nStructures: C[C@H]1CCC[C@H](C)C1",
    "Draw from name": "Task: draw name\nName: (R)-3-methylpent-1-ene",
    "Isomer relationship": "Task: relationship\nStructures: C[C@H](F)CC; C[C@@H](F)CC",
    "Configuration": "Task: configuration\nStructures: C[C@H](F)CC",
    "Proton NMR": "Task: proton nmr\nStructures: CCC(=O)OC(C)C",
    "Naming": "Task: naming\nStructures: CCCCO",
    "Curved arrows: elimination": "Task: arrows\nMove: elimination\nStructures: C[O-]; CC(Br)C",
    "Curved arrows: addition": "Task: arrows\nMove: addition\nStructures: [OH-]; CB(C)C",
    "Carbon classes": "Task: carbon classes\nStructures: CC1CCC2CC1C2",
}


def _structure(value):
    if isinstance(value, str):
        if len(value.split()) != 1:
            raise ValueError("Supply one SMILES per structure, without a title.")
        value = Chem.MolFromSmiles(value)
    if value is None or value.GetStereoGroups() or not 1 <= value.GetNumAtoms() <= 250 or any(
            not a.GetAtomicNum() or a.HasQuery() for a in value.GetAtoms()):
        raise ValueError("Use a concrete structure with 1–250 atoms.")
    for atom in value.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(value)


def _png_problem(content):
    """Read textual RDKit fields only. Pixels cannot establish molecular connectivity."""
    from ._spectrum_image import _check_size
    with Image.open(BytesIO(content), formats=("PNG",)) as image:
        _check_size(*image.size)
        rows = [(key.split()[0], value) for key, value in image.text.items()
                if key.startswith(("SMILES rdkit ", "ReactionSmiles rdkit "))]
    if not rows:
        return None
    if len(rows) != 1 or len(rows[0][1]) > 64000:
        raise ValueError("Supply a single embedded structure or reaction.")
    kind, value = rows[0]
    if kind == "ReactionSmiles":
        _parse_problem(value)
        return value
    params = Chem.SmilesParserParams()
    params.parseName = False
    return _structure(Chem.MolFromSmiles(value, params))


def _reaction_inputs(data):
    """Resolve a copy so inferred partners never get supplied twice."""
    from ._reaction_audit import _prepare_inputs
    from .prediction import _profile_key

    fields = {"substrate": Chem.MolFromSmiles(data["substrate"]), "reagent": data["reagent"],
              "second": Chem.MolFromSmiles(data["partner"]) if "partner" in data else None,
              "solvent": data.get("solvent", ""),
              "temperature": float(data["temperature"]) if "temperature" in data else None}
    _prepare_inputs(fields)
    _profile_key(fields["reagent"], fields["second"])
    return fields


def _parse_problem(raw):
    if len(raw) > 64000 or not raw.strip():
        raise ValueError("Enter a problem up to 64,000 characters.")
    if "M  END" in raw:
        if raw.count("M  END") != 1 or raw.partition("M  END")[2].strip():
            raise ValueError("Use a single MOL file.")
        return "Workspace", _structure(Chem.MolFromMolBlock(raw))
    raw = raw.strip()
    if ">" in raw:
        stocks, arrow, target = raw.partition(">>")
        if not arrow or ">" in stocks + target or "." in target:
            raise ValueError("Use stock.stock>>target with one product and no reagent field.")
        return "Retrosynthesis", (_structure(target.strip()), [_structure(s.strip()) for s in stocks.split(".")])
    if ":" not in raw or not raw.partition(":")[0].strip().isalnum():
        from ._hand_labels import _LABELS, _normalize
        if len(raw.split()) == 1 and _normalize(raw) in _LABELS:
            return "Workspace", _structure(_LABELS[_normalize(raw)])
        return "Workspace", _structure(raw)
    data = {}
    for row in raw.splitlines():
        if not row.strip():
            continue
        key, _, value = row.partition(":")
        key = key.strip().lower()
        if key in data or (not value.strip() and key != "reagent"):
            raise ValueError("Use one nonempty line per label. Separate signals with semicolons.")
        data[key] = value.strip()
    if "task" in data:
        return "Exam", data
    if "substrate" in data or "reagent" in data:
        if (set(data) - {"substrate", "reagent", "partner", "temperature", "solvent", "product formula", "request"}
                or "substrate" not in data or "reagent" not in data):
            raise ValueError("Enter Substrate and Reagent. Optional: Partner, Temperature, Solvent, Product formula.")
        if "request" in data and data["request"].lower() not in {"major product", "first step", "first intermediate"}:
            raise ValueError("Use Request: major product or first step, or omit the request to compare all candidates.")
        if "product formula" in data:
            from ._product_review import _formula
            data["product formula"] = _formula(data["product formula"])
        for key in ("substrate", "partner"):
            if key in data:
                data[key] = _structure(data[key])
        if not math.isfinite(float(data.get("temperature", 0))):
            raise ValueError("Use a finite temperature in °C.")
        if data.get("request", "").lower() in {"first step", "first intermediate"}:
            from . import _ionic_event
            from ._reagent_interpreter import _text
            from ._condition_stages import _component
            label = _text(data["reagent"])
            if label in {"h+", "h3o+", "hydronium", "[oh3+]"} and _ionic_event._site(
                    Chem.MolFromSmiles(data["substrate"]), _ionic_event._ENOL_FIRST):
                profile = _ionic_event._ENOL_FIRST
            elif label in {"h3o+", "hydronium", "[oh3+]"}:
                profile = _ionic_event._HYDRONIUM
            elif label in {"ho-", "oh-", "-oh", "[oh-]"}:
                profile = _ionic_event._HYDROXIDE
            elif _component(label) == "lialh4":
                profile = _ionic_event._LAH_FIRST
            else:
                raise ValueError("Use H+ on an enol, hydronium on one ester or amide, or hydroxide or LiAlH4 on one ester.")
            if (not _ionic_event._site(Chem.MolFromSmiles(data["substrate"]), profile)
                    or set(data) - {"substrate", "reagent", "request"}):
                raise ValueError("Use one supported carbonyl without extra conditions for the first step.")
            data["printed_reagent"] = data["reagent"]
            data["reagent"] = profile
        if not data["reagent"]:
            from ._reaction_audit import _resolve_reagent
            profile, _, _, _ = _resolve_reagent("", None, "", data["substrate"])
            if set(data) != {"substrate", "reagent"} or not profile:
                raise ValueError("Enter a reagent unless drawing a supported lithium aluminate, imidic acid, enol or carbocation.")
            data["reagent"] = profile
        _reaction_inputs(data)
        return "Reactions", data
    labels = {"formula": "formula", "1h": "h", "13c": "c", "ir": "ir", "mass": "mass",
              "candidates": "pool", "dept": "dept", "links": "links"}
    if "hrms" in data:
        ion, _, mz = data.pop("hrms").partition(" ")
        if ion not in _ION_OFFSETS or "mass" in data:
            raise ValueError("Give either neutral Mass or HRMS: ion m/z. Supported: " + ", ".join(_ION_OFFSETS))
        neutral = float(mz) - _ION_OFFSETS[ion]
        if not math.isfinite(neutral) or min(float(mz), neutral) <= 0:
            raise ValueError("Check the monoisotopic m/z and adduct.")
        data["mass"] = f"{neutral:.9f}"
    unknown = data.keys() - labels.keys()
    if unknown:
        raise ValueError("Unknown label: " + ", ".join(sorted(unknown)))
    return "Spectroscopy", {labels[k]: v.replace(";", "\n") if k in ("1h", "links", "candidates") else v
                             for k, v in data.items()}


def _problem_panel(w, field, select, button, line, shared, go):
    from ._drawing_panel import _drawing_panel
    from ._paper_view import _paper_view
    example = select("Problem example", list(_SAMPLES))
    draft = field(w.Textarea, "Problem text", rows=7, value=_SAMPLES[example.value])
    upload = w.FileUpload(description="Import problem", accept=".txt,.smi,.mol,.rsmi,.png,.jpg,.jpeg,.pdf")
    message = w.HTML()
    answer = w.VBox()
    open_problem = button("Open problem", "arrow-right", True)
    restore = button("Load problem example", "undo")

    def load(_):
        draft.value = _SAMPLES[example.value]
        message.value = ""

    def ingest(change):
        if not change.new:
            return
        file = change.new[0]
        try:
            suffix = Path(file["name"]).suffix.lower()
            embedded = _png_problem(file["content"]) if suffix == ".png" else None
            if embedded:
                draft.value = embedded
                message.value = "Found embedded SMILES. Compare with the drawing before opening."
            elif suffix in (".png", ".jpg", ".jpeg", ".pdf"):
                go("Spectroscopy")
                shared["open_image"](file)
            else:
                if len(file["content"]) > 64000:
                    raise ValueError("Choose a text file under 64 kB.")
                draft.value = bytes(file["content"]).decode("utf-8-sig")
                message.value = "Review the text before opening."
        except (ValueError, OSError, Image.DecompressionBombError, RuntimeError) as exc:
            message.value = escape(str(exc))
        finally:
            upload.value = ()

    def route(_):
        answer.children = ()
        try:
            destination, payload = _parse_problem(draft.value)
            message.value = ""
            if destination == "Exam":
                from ._exam_sheet import _show_answer
                answer.children = _show_answer(w, payload, shared)
                return
            go(destination)
            handler = {"Workspace": "load_structure", "Reactions": "open_reaction",
                       "Spectroscopy": "open_evidence", "Retrosynthesis": "open_scheme"}[destination]
            shared[handler](payload)
        except (ValueError, RuntimeError, OverflowError) as exc:
            message.value = escape(str(exc))

    upload.observe(ingest, "value")
    draft.observe(lambda _: setattr(answer, "children", ()), "value")
    restore.on_click(load)
    open_problem.on_click(route)
    return w.VBox([
        w.HTML("<b>Open a chemistry problem</b> · Import a spectrum image or PDF for manual panel selection, "
               "or edit text below. Use SMILES, MOL, stock.stock&gt;&gt;target or labelled evidence. "
               "RDKit PNGs can carry embedded SMILES. For a photo or scan use Read molecular drawings."),
        line(upload, example, restore), _paper_view(w, field, select, button, line, draft),
        _drawing_panel(w, field, select, button, line, draft), draft,
        w.HTML("Use Mass for neutral Da or HRMS for a known singly charged monoisotopic ion and m/z. "
               "Opening replaces the destination inputs. Review them there before running the calculation."),
        line(open_problem, message), answer])
