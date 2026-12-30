"""Dashboard-only projection and conformation exercises."""

from html import escape

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from rdkit import Chem
from rdkit.Chem import AllChem, Draw, rdMolTransforms

from ._plots import _inline_plots, _show, _subplots
from ._stereo_analysis import _accessibility, _faces, _meso_report
from .carbohydrates import (
    _KETOSES, _LINKS, _draw_chain, _draw_haworth, _faces as _sugar_faces, _length, _linked_projection,
    _ring_forms,
    _monosaccharide_names, fischer_projection, sugar_configuration,
)
from .core import _embed_3d, _validate_dihedral_atoms
from .stereochemistry import chair_analysis, conformer_population
from .visualization import _newman_substituent_label


def _show_atom_indices(mol, *, hydrogens=False):
    """Draw the input in its original atom order, including any table H indices."""
    from IPython.display import display

    # AddHs appends atoms in the same order as the priority and 3D analyses.
    # Avoid a canonical SMILES round trip, which could reorder the input.
    reference = Chem.AddHs(mol) if hydrogens else Chem.Mol(mol)
    reference.RemoveAllConformers()
    options = Draw.MolDrawOptions()
    options.addAtomIndices = True
    options.annotationFontScale = 0.8
    options.setAtomNoteColour((0.0, 0.41, 0.38))
    legend = "Input atom indices (starting at 0)"
    if hydrogens:
        legend += "  |  Added H atoms are numbered last"
    size = (720, 420) if reference.GetNumAtoms() > 12 else (520, 300)
    display(Draw.MolToImage(reference, size=size, options=options, legend=legend))


def _structure(text, *, spatial=True):
    with Chem.rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text.strip())
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Enter one connected structure as SMILES.")
    if spatial and (
        any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol))
        or any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in mol.GetStereoGroups())
    ):
        raise ValueError("Specify stereochemistry before comparing 3D structures.")
    return mol


def _indices(text):
    try:
        return [int(i) for i in text.replace(",", " ").split()]
    except ValueError:
        raise ValueError("Separate zero-based integer atom indices with spaces or commas.") from None


def _newman_vectors(mol, path, angle):
    if len(path) != 4:
        raise ValueError("Choose four bonded atoms a b c d.")
    explicit = Chem.AddHs(mol)
    a, b, c, d = _validate_dihedral_atoms(explicit, *path)
    bond = explicit.GetBondBetweenAtoms(b, c)
    if (not bond or bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE
            or any(atom.GetAtomicNum() != 6 or atom.GetHybridization() != Chem.HybridizationType.SP3
                   for atom in (bond.GetBeginAtom(), bond.GetEndAtom()))):
        raise ValueError("Choose a non-ring single bond between two sp³ carbons.")
    model = _embed_3d(mol)
    conf = model.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, a, b, c, d, float(angle))
    xyz = conf.GetPositions()
    away = xyz[c] - xyz[b]
    away /= np.linalg.norm(away)
    # Screen right × up must point toward the viewer, opposite b → c.
    up = np.cross(xyz[a] - xyz[b], away)
    up /= np.linalg.norm(up)
    right = np.cross(away, up)
    vectors = {}
    for center, other in ((b, c), (c, b)):
        for atom in model.GetAtomWithIdx(center).GetNeighbors():
            i = atom.GetIdx()
            if i != other:
                delta = xyz[i] - xyz[center]
                point = np.array([delta @ right, delta @ up])
                vectors[center, i] = point / np.linalg.norm(point)
    return model, vectors


def _newman(mol, path, angle):
    model, vectors = _newman_vectors(mol, path, angle)
    a, b, c, d = path
    fig, ax = _subplots(figsize=(5, 5))
    ax.set(aspect="equal", xlim=(-1.8, 1.8), ylim=(-1.7, 1.7),
           title=f"Front #{b} → rear #{c}   ·   {angle}°")
    ax.axis("off")
    ax.add_patch(Circle((0, 0), .38, fill=False, color="#146384", lw=2))
    ax.scatter(0, 0, color="black", zorder=4)
    for (center, i), u in vectors.items():
        front = center == b
        color = "black" if front else "#146384"
        start, end, radius = (0, .72, .91) if front else (.38, 1.25, 1.46)
        ax.plot(*np.outer(u, [start, end]), color=color, lw=2, zorder=2 if front else 1)
        label = _newman_substituent_label(model.GetAtomWithIdx(i), center)
        ax.text(*(u * radius), f"{label} #{i}", ha="center", va="center",
                color=color, backgroundcolor="white", weight="bold" if i in (a, d) else "normal")
    _show(fig)
    kind = {0: "syn-periplanar", 60: "gauche", 180: "anti"}.get(abs(angle), "selected torsion")
    return (f"#{a}–#{b}–#{c}–#{d}: {angle}° · {kind}. Rear groups in blue; positive rotation "
            "is clockwise. Labels identify attached atoms by index. Fixed torsion, not a relaxed minimum.")


def _sugar_sites(series, config, anomer, chair):
    if len(config) != 4 or chair not in ("4C1", "1C4"):
        raise ValueError("Choose an aldohexose, alpha or beta, and a pyranose chair.")
    faces = _sugar_faces(series, config, anomer)
    # In 4C1, C4 is raised and C1 is lowered. Axial bonds alternate.
    axial = -1 if chair == "4C1" else 1
    return [(face, face == axial * (-1)**i) for i, face in enumerate(faces)]


def _ring(ax, sites, chair=None):
    """Same clockwise C1 → C5 numbering in both schematics."""
    if chair:
        x = np.array([1.65, .4, -.95, -1.65, -.4, .95])
        y = np.array([-.62, -.25, -.61, .62, .25, .61])
        if chair == "1C4":
            x, y = np.roll(x[::-1], 1), -np.roll(y[::-1], 1)
    else:
        t = np.deg2rad(-np.arange(6) * 60)
        x = 1.55 * np.cos(t)
        y = .82 * np.sin(t)
    ax.set(aspect="equal", xlim=(-2.7, 2.7), ylim=(-2, 2), title=chair or "Haworth")
    ax.axis("off")
    for i in range(6):
        ax.plot(x[[i, (i+1) % 6]], y[[i, (i+1) % 6]], color="black", lw=3 if i < 3 else 1.5)
        ax.text(x[i], y[i], f"C{i+1}" if i < 5 else "O", ha="center", va="center",
                backgroundcolor="white", fontsize=9)
    for i, (face, axial) in enumerate(sites):
        if not chair:
            dx, dy = 0, .5 * face
        elif axial:
            dx, dy = 0, 1.18 * face
        elif abs(x[i]) < .5:
            dx, dy = .44 * np.sign(x[i]), .85 * face
        elif i == 4:
            dx, dy = -1.12, .26 * face
        else:
            dx, dy = .74 * np.sign(x[i]), .32 * face
        color = "#146384" if face > 0 else "#a04013"
        ax.plot([x[i], x[i]+dx], [y[i], y[i]+dy], color=color, lw=1.8)
        ax.text(x[i]+dx, y[i]+dy, "CH₂OH" if i == 4 else "OH", color=color,
                ha="center", va="center", backgroundcolor="white")


def _sugar(name, anomer, chair):
    sugar, series, config = sugar_configuration(name)
    forms = _ring_forms(sugar)
    if not forms:
        fischer_projection(name)
        return ("No five- or six-membered ring can close. " +
                (f"Fischer OH sides: {config}." if series else "Achiral: no D/L series."))
    keto = sugar in _KETOSES
    if keto or _length(sugar) != 6 or chair == "Both rings":
        fig = Figure(figsize=(3 + 4.5 * len(forms), 4))
        axes = fig.subplots(1, len(forms) + 1, gridspec_kw={"width_ratios": [3] + [5] * len(forms)})
        _draw_chain(axes[0], sugar, config, True, size=10)
        axes[0].set_title("Fischer")
        for ax, form in zip(axes[1:], forms):
            _draw_haworth(ax, sugar, series, config, anomer, form, True, size=10)
        _show(fig)
        first = 2 if keto else 1
        face = "up" if _sugar_faces(series, config, anomer, 4)[0] > 0 else "down"
        closures = " ".join(f"C{first + 3 + i} oxygen closes the {form}." for i, form in enumerate(forms))
        return (f"Fischer OH sides: {config} (R = right, L = left). Anomeric C{first}: OH {face}. "
                + closures)
    fig = Figure(figsize=(12, 4))
    chain, haworth, seat = fig.subplots(1, 3, gridspec_kw={"width_ratios": [2, 5, 5], "wspace": .08})
    _draw_chain(chain, sugar, config, False, size=10)
    chain.set_title("Fischer")
    sites = _sugar_sites(series, config, anomer, chair)
    _ring(haworth, sites)
    _ring(seat, sites, chair)
    fig.suptitle(f"{name} → {anomer} pyranose (ring H omitted)")
    _show(fig)
    rows = [f"C{i}: {'up' if face > 0 else 'down'} {'axial' if axial else 'equatorial'}"
            for i, (face, axial) in enumerate(sites, 1)]
    return (f"Fischer OH sides C2–C5: {config} (R = right, L = left). C5 oxygen closes onto C1. "
            "C1–C4: OH; C5: CH₂OH. " + " · ".join(rows) +
            ". A flip preserves faces; changing anomer changes only C1. No energy ranking.")


def _sample(mol, n, chair, temperature, rms):
    from IPython.display import display

    model = Chem.AddHs(mol)
    if AllChem.MMFFHasAllMoleculeParams(model):
        method = "MMFF94"
    elif AllChem.UFFHasAllMoleculeParams(model):
        method = "UFF"
    else:
        raise ValueError("No complete MMFF94 or UFF parameters.")
    if chair:
        frame = chair_analysis(mol, n)
        # Equivalent added H atoms can be permuted between independent embeddings.
        heavy = frame[frame.element != "H"]
        if not heavy.empty:
            display(heavy.round(3))
        gap = frame.relative_kcal_mol.max()
        return (f"Opposite chairs · {method} · sampled gap {gap:.2f} kcal/mol. "
                "Non-H substituents: axial ⇄ equatorial, same face relative to ring traversal. "
                "The gap is not a flip barrier.")
    frame = conformer_population(mol, n, T=temperature, rms=rms)
    fig, ax = _subplots(figsize=(7, 2.8))
    ax.bar(range(1, len(frame)+1), frame.relative, color="#146384")
    ax.set(xlabel="Retained rank", ylabel="Relative energy (kcal/mol)", ylim=(0, None))
    _show(fig)
    display(frame.round(3))
    return (f"Retained conformers: {len(frame)} from {n} attempts · {method}. "
            "Boltzmann weights use only sampled, RMS-pruned minima; no entropy, solvent or "
            "degeneracy correction. These are not measured populations.")


def _stereo_studio(w, shared):
    modes = ("Newman rotation", "Fischer orientation", "Haworth and chair", "Chair flip",
             "Conformation analysis", "Meso recognition", "Newman accessibility", "Carbonyl faces",
             "Disaccharides")
    mode = w.Dropdown(description="Exercise", options=modes)
    torsion = w.Text(description="a b c d", value="0 1 2 3")
    angle = w.IntSlider(description="Angle (°)", min=-180, max=180, step=5, value=180,
                        continuous_update=False)
    chain = w.Text(description="Backbone", value="3 1 2", placeholder="Blank = automatic")
    reverse = w.Checkbox(description="Rotate Fischer 180°", value=False)
    sugar = w.Dropdown(description="Sugar", options=_monosaccharide_names())
    anomer = w.ToggleButtons(description="Anomer", options=["alpha", "beta"])
    chair = w.ToggleButtons(description="View", options=["4C1", "1C4", "Both rings"])
    pair = w.Dropdown(description="Sugar", options=[(k.capitalize(), k) for k in _LINKS])
    projection = w.ToggleButtons(description="Projection", options=["Haworth", "Fischer", "After hydrolysis"])
    reducing = w.ToggleButtons(description="Free C1", options=["alpha", "beta"])

    def configure_pair(_=None):
        reducing.layout.display = "none" if _LINKS[pair.value].fixed or projection.value != "Haworth" else ""

    configure_pair()
    pair.observe(configure_pair, "value")
    projection.observe(configure_pair, "value")
    count = w.BoundedIntText(description="Attempts", value=32, min=2, max=200)
    window = w.BoundedIntText(description="Within (°)", value=15, min=1, max=60)
    carbon = w.BoundedIntText(description="C=O carbon", value=3, min=0, max=9999)
    conditions = w.Checkbox(description="NaBH₄ in methanol, ordinary conditions", value=False)
    temp = w.BoundedFloatText(description="Kelvin", value=298.15, min=1, max=2000)
    rms = w.BoundedFloatText(description="RMSD (Å)", value=.4, min=.01, max=5)
    form = w.VBox()
    output = w.Output()
    status = w.HTML()
    run = w.Button(description="Update stereo", button_style="primary")
    inputs = {}
    for i, text in enumerate(("CCCC", "N[C@@H](C)C(=O)O", None, "CC1CCCCC1", "CCCC",
                              "C[C@H](O)[C@H](O)C", "CCCC", "C[C@H](F)C(=O)CC")):
        if text:
            control = w.Text(description="SMILES", value=text)
            inputs[i] = (control, shared["structure_picker"](control))

    sugar_hint = w.HTML()

    def configure_sugar(_=None):
        key = sugar_configuration(sugar.value)[0]
        forms = _ring_forms(key)
        seats = key not in _KETOSES and _length(key) == 6
        chair.layout.display = "" if seats else "none"
        anomer.layout.display = "" if forms else "none"
        sugar_hint.value = ("Compare chairs or choose Both rings for furanose and pyranose." if seats else
                            "Switch the anomer at the former carbonyl carbon." if forms else
                            "Open-chain Fischer projection only.")

    configure_sugar()
    sugar.observe(configure_sugar, "value")

    def select(_=None):
        i = mode.index
        fields = ((torsion, angle), (chain, reverse), (sugar, anomer, chair),
                  (count,), (count, temp, rms), (), (torsion, angle, count, window),
                  (carbon, conditions), (pair, projection, reducing))[i]
        hints = (
            "Zero-based a–b–c–d; look from b to c. Added hydrogens follow the original atoms.",
            "Zero-based top-to-bottom chain. Horizontal bonds point toward you; vertical bonds away.",
            sugar_hint.value,
            "Sample one isolated saturated six-carbon ring. Use explicit stereo for substituted sites.",
            "Compare optimized structures after heavy-atom RMSD pruning.",
            "Compare a single structure with its mirror. Specify all centers and double bonds.",
            "Look from b to c (zero-based). Compare the drawn angle to independently relaxed "
            "conformers within the selected angular tolerance.",
            "Enter the zero-based ketone carbon index. Compare hydride attack then protonation. "
            "Conditions only enable a bias for a supported tert-butyl-anchored chair.",
            "Fischer opens a free reducing end if present. After hydrolysis shows both separate Fischer projections.",
        )
        form.children = (sugar_hint if i == 2 else w.HTML(hints[i]), *inputs.get(i, ()), *fields)
        status.value = ""
        output.clear_output()

    def update(_=None):
        i = mode.index
        run.disabled = True
        status.value = "Calculating…"
        output.clear_output()
        with output, _inline_plots():
            try:
                if i in inputs:
                    mol = _structure(inputs[i][0].value, spatial=i not in (1, 5, 7))
                    if i != 1:  # Fischer already shows its numbered backbone.
                        _show_atom_indices(mol, hydrogens=i in (0, 6))
                if i == 0:
                    message = _newman(mol, _indices(torsion.value), angle.value)
                elif i == 1:
                    path = _indices(chain.value)
                    if reverse.value and not path:
                        raise ValueError("Enter the displayed backbone to rotate it.")
                    result = fischer_projection(mol, backbone=(path[::-1] if reverse.value else path) or None)
                    message = result["reason"] or (
                        "Top to bottom: " + " → ".join(map(str, result["backbone"])) +
                        ". A 180° turn swaps both ends and both sides, preserving configuration. "
                        "A 90° turn reinterpreted as a Fischer projection inverts specified centers.")
                elif i == 2:
                    message = _sugar(sugar.value, anomer.value, chair.value)
                elif i == 5:
                    message = _meso_report(mol)[1]
                elif i == 6:
                    path = _indices(torsion.value)
                    message = _newman(mol, path, angle.value)
                    message += " " + _accessibility(mol, path, angle.value, count.value, window.value)
                elif i == 7:
                    message = _faces(mol, carbon.value, conditions.value)
                elif i == 8:
                    link = _LINKS[pair.value]
                    opened = projection.value == "Fischer"
                    hydrolyzed = projection.value == "After hydrolysis" or (opened and link.fixed)
                    message = f"{pair.value.capitalize()} · {link.notation}. "
                    if hydrolyzed:
                        fischer_projection(pair.value, hydrolyze=True)
                        message += "Showing separate sugars after hydrolysis. The glycosidic bond has been cleaved."
                    else:
                        _linked_projection(pair.value, anomer=reducing.value, open_chain=opened)
                        if link.fixed:
                            message += "Nonreducing: both anomeric carbons are linked."
                        else:
                            message += (f"Reducing: glucose C1 is free. The C1–O–C4 linkage stays fixed. "
                                        f"The linked {link.donor} ring stays closed.")
                else:
                    message = _sample(mol, count.value, i == 3, temp.value, rms.value)
                status.value = escape(message)
            except (ValueError, RuntimeError, TypeError, OverflowError) as exc:
                status.value = f"Check inputs: {escape(str(exc))}"
            finally:
                run.disabled = False

    mode.observe(select, "value")
    run.on_click(update)
    def invalidate(_):
        status.value = ""
        output.clear_output()

    for field in (torsion, chain, count, temp, rms, carbon, conditions, window,
                  *(pair[0] for pair in inputs.values())):
        field.observe(invalidate, "value")
    for field in (angle, reverse, sugar, anomer, chair, pair, projection, reducing):
        field.observe(update, "value")
    select()
    return w.VBox([mode, form, run, status, output])
