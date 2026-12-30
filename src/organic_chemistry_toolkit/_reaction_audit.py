"""Independent substrate features and inventory checks for prediction reports."""

from collections import Counter
from functools import wraps
from inspect import signature

from rdkit import Chem

from ._ionic_reagent import _ion_details
from ._condition_stages import _instruction, _program_text, _ramp_links, _temperature
from ._pair_paths import _PAIR, _donor, _simple
from ._reagent_interpreter import _interpret, _named_first, _reaction_solvent
from ._independent_review import _verify
from ._stereo_analysis import _stereo_sites
from ._electronic import _orbital_sites
from ._medium import _first_annotations, _medium

_patterns = {
    "polarized carbonyl carbon": "[CX3]=[OX1]",
    "potential leaving group on saturated carbon": "[CX4]-[F,Cl,Br,I]",
    "possible lone-pair donor": "[O,S,N;!$([N+]);!$(N-C=O);!$(O-C=O)]",
    "protic site (check acid/base compatibility)": "[O,N,S;!H0]",
    "alkene pi bond": "[C]=[C]",
    "alkyne pi bond": "[C]#[C]",
    "enolizable alpha carbon": "[C;!H0]-[CX3]=O",
    "allylic or benzylic leaving site": "[CX4](-[Cl,Br,I])-[c,$(C=C)]",
    "strained three-membered ether": "[Or3]1[#6][#6]1",
    "organometallic carbon donor": "[#6]-[Mg,Li]",
}
_queries = {label: Chem.MolFromSmarts(pattern) for label, pattern in _patterns.items()}


def _sites(mol):
    """Use the input atom indices, not a re-canonicalized atom order."""
    for label, query in _queries.items():
        matches = mol.GetSubstructMatches(query)
        if matches:
            indices = {idx for match in matches for idx in
                       (match[:2] if "pi bond" in label else match[:1])}
            yield f"{label}: {', '.join(map(str, sorted(indices)))}"
    for i, j in mol.GetSubstructMatches(_queries["potential leaving group on saturated carbon"]):
        center = mol.GetAtomWithIdx(i)
        beta = [n for n in center.GetNeighbors() if n.GetAtomicNum() == 6]
        from ._site_reasoning import _displacement_site
        _, available, _, tight = _displacement_site(center)
        if tight:
            yield f"C[{i}]: a three-membered ring constrains inversion with the ring intact."
        yield (f"C[{i}]–{mol.GetAtomWithIdx(j).GetSymbol()}[{j}]: {len(beta)} carbon neighbors; "
               + (f"beta H at {available}; E2 still needs suitable alignment." if available
                  else "no beta H for ordinary E2."))
        if len(beta) == 3:
            yield f"C[{i}]: tertiary crowding blocks ordinary backside SN2."


def _inventory(molecules):
    counts = Counter()
    for mol in molecules:
        if mol is None or not mol.GetNumAtoms():
            raise ValueError("Missing or invalid structure in atom inventory.")
        for atom in Chem.AddHs(mol).GetAtoms():
            isotope = atom.GetIsotope()
            counts[(atom.GetSymbol(), isotope)] += 1
        counts["charge", 0] += Chem.GetFormalCharge(mol)
    return counts


def _difference(before, after):
    return {f"{mass or ''}{symbol}": after[symbol, mass] - before[symbol, mass]
            for symbol, mass in sorted(before.keys() | after.keys())
            if before[symbol, mass] != after[symbol, mass]}


def _ledger(inputs, products):
    return _difference(_inventory(inputs), _inventory(products))


def _mirror_key(mol):
    """Invert tetrahedral centers together. Do not invert E/Z or infer missing labels."""
    sites = _stereo_sites(mol)
    if any(s.specified != Chem.StereoSpecified.Specified or s.type not in
           (Chem.StereoType.Atom_Tetrahedral, Chem.StereoType.Bond_Double) for s in sites):
        return None
    copy = Chem.Mol(mol)
    centers = [s.centeredOn for s in sites if s.type == Chem.StereoType.Atom_Tetrahedral]
    for i in centers:
        copy.GetAtomWithIdx(i).InvertChirality()
    return Chem.MolToSmiles(copy), len(centers)


def _relationships(molecules):
    """Compare only single-component outcomes, preserving isotopes and double bonds."""
    families = {}
    for i, mol in enumerate(molecules, 1):
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            continue
        info = _mirror_key(mol)
        if info is None:
            continue
        mirror, count = info
        identity = Chem.MolToSmiles(mol)
        skeleton = Chem.Mol(mol)
        Chem.RemoveStereochemistry(skeleton)
        family = families.setdefault(Chem.MolToSmiles(skeleton), {})
        if identity in family:
            continue
        if count >= 2 and identity == mirror:
            yield f"Path {i}: self-mirror with multiple tetrahedral centers (meso in this model)."
        if mirror in family:
            yield f"Paths {family[mirror]} and {i}: enantiomers; this alone does not establish a ratio."
        other = next((j for key, j in family.items() if key != mirror), None)
        if other:
            yield f"Paths {other} and {i}: diastereomers (including possible E/Z differences)."
        family[identity] = i


def _inspect(report, mol, partner=None):
    inputs = [mol] if partner is None else [mol, partner]
    features = [f"Input {i}: {feature}" for i, item in enumerate(inputs, 1)
                for feature in _sites(item)]
    context = report["reactivity"]
    features.insert(0, "Reagent and medium: " + "; ".join(context["roles"]))
    for i, groups in enumerate(context["features"], 1):
        features.extend(f"Input {i}: {name} at {sites}" for name, sites in groups.items())
    if report["reagent"] in {"Grignard", "RLi"} and any(
            item.HasSubstructMatch(_queries["protic site (check acid/base compatibility)"])
            for item in inputs):
        features.append("A protic group can quench an organometallic reagent before addition.")
    checks, singles = [], []
    if not report["candidates"].empty:
        before = _inventory(inputs)
        for row in report["candidates"].itertuples():
            products = [Chem.MolFromSmiles(s) for s in row.products]
            singles.append(products[0] if len(products) == 1 else None)
            after = _inventory(products)
            delta = _difference(before, after)
            unspecified = sum(site.specified == Chem.StereoSpecified.Unspecified
                              for product in products for site in _stereo_sites(product))
            labels = [name for name in delta if name[0].isdigit()]
            checks.append({"delta": delta, "isotope_changes": labels, "unspecified": unspecified,
                               "review": row.verification})
    return {"sites": features, "paths": checks, "stereo": list(_relationships(singles))}


def _resolve_reagent(supplied, second, solvent, substrate=None):
    if supplied == "" and substrate is not None and second is None and not solvent:
        from . import _aluminate_event, _carbonyl_tautomer, _polar_prediction
        from .core import molecule
        graph = molecule(substrate)
        if _polar_prediction._cation(graph):
            return _polar_prediction._SHIFT, None, solvent, [
                "No reagent given: assume a single rearrangement of the drawn carbocation before capture."]
        for key in (_carbonyl_tautomer._KEY, _carbonyl_tautomer._ENOL):
            if _carbonyl_tautomer._site(graph, key):
                return key, None, solvent, [f"No reagent given: assume {key} to the neutral carbonyl."]
        if _aluminate_event._site(graph):
            return _aluminate_event._KEY, None, solvent, [
                "No reagent given: assume one collapse of the drawn tetrahedral aluminate."]
    supplied, second, solvent, notes = _interpret(supplied, second, solvent, substrate)
    anion, profile = _ion_details(supplied)
    # A mismatched alcohol can supply a different alkoxide. Restrict this
    # handoff to the explicit pair domain; epoxides and esters have other models.
    if substrate is not None and second is None and isinstance(solvent, str):
        from ._pair_paths import _ALCOHOLS
        alcohol = _ALCOHOLS.get(solvent.casefold())
        salt = profile or supplied
        if (salt, alcohol) in (("NaOMe", "CCO"), ("NaOEt", "CO")):
            from .core import molecule
            graph = molecule(substrate)
            if (_simple(graph) and not any(a.GetFormalCharge() for a in graph.GetAtoms())
                    and [a.GetAtomicNum() for a in graph.GetAtoms() if a.GetAtomicNum() != 6]
                    in ([17], [35], [53])):
                anion = "C[O-]" if salt == "NaOMe" else "CC[O-]"
                return _PAIR, anion, solvent, [*notes, f"{supplied}: compare direct attack and alcohol exchange."]
    if substrate is not None and (profile == "NaBr" or supplied == "NaBr"):
        from ._ionic_event import _BROMIDE, _site
        from .core import molecule
        if _site(molecule(substrate), _BROMIDE):
            return _BROMIDE, second, solvent, [*notes, "Bromide attacks; spectator cations omitted."]
    if substrate is not None and (profile == "NaCCH" or supplied in ("NaCCH", "ethynyl anion")):
        from ._ionic_event import _ETHYNYL, _site
        from .core import molecule
        if _site(molecule(substrate), _ETHYNYL):
            return _ETHYNYL, second, solvent, [*notes, "Use the acetylide carbon; spectator cations omitted."]
        if supplied == _ETHYNYL:
            return "NaCCH", second, solvent, [*notes, "Use the acetylide anion model."]
    if anion and not profile:
        ion = Chem.MolFromSmiles(anion)
        if _simple(ion) and _donor(ion) is not None:
            if second is not None:
                raise ValueError("The reagent already specifies an anion. Leave Partner blank.")
            profile, second = _PAIR, anion
    if profile:
        note = f"{supplied}: using the {profile} anion model. No ion-pairing or counterion preference inferred."
        return profile, second, solvent, [*notes, note]
    return supplied, second, solvent, notes


def _prepare_inputs(values, *, context=None):
    """Resolve a complete set of input fields without running a prediction."""
    values["reagent"], instruction = _instruction(values["reagent"], values["temperature"], values["substrate"])
    if context is not None:
        context["conditions"] = values["reagent"]
        context["instructions"] = instruction
    label = _ramp_links(values["reagent"])
    conditions, values["solvent"] = _first_annotations(label, values["solvent"])
    # Removing a hold time can expose a new link: "0 °C for 1 h then warm".
    if conditions != label:
        conditions = _ramp_links(conditions)
    values["reagent"], values["temperature"], thermal, program = _temperature(conditions, values["temperature"])
    # An annotation can also precede the temperature, e.g. "for 1 h at 0 °C".
    if thermal or program:
        values["reagent"], values["solvent"] = _first_annotations(values["reagent"], values["solvent"])
    if context is not None:
        context["chemical_stages"] = values["reagent"]
    medium = _medium(values["solvent"]) if isinstance(values["solvent"], str) else None
    solvent = medium.solvent if medium else values["solvent"]
    named = _named_first(values["reagent"], values["substrate"])
    if named:
        if values["second"] is not None:
            raise ValueError("The reagent supplies the other reactant. Leave Partner blank.")
        solvent = _reaction_solvent(solvent, named[2])
        values["second"], values["substrate"] = values["substrate"], named[1]
        values["reagent"] = named[0]
    values["reagent"], values["second"], values["solvent"], notes = _resolve_reagent(
        values["reagent"], values["second"], solvent, values["substrate"])
    if program:
        from ._carbon_substitution import _EPOXIDE
        from .prediction import _profile_key
        profile = _profile_key(values["reagent"], values["second"])
        if profile not in {"NaBH4", "Grignard", _EPOXIDE, "BH3", "9-BBN/H2O2"}:
            raise ValueError("Unsupported temperature program for this reagent. Check temperature-dependent selectivity.")
        if context is not None:
            context["temperature_program"] = program
        thermal.append(f"{_program_text(program)}. "
                       "Using the ordinary endpoint model; no rate, conversion or ramp-dependent preference inferred.")
    if medium and (medium.duration or medium.concentration):
        values["solvent"] = ", ".join(filter(None, (values["solvent"], medium.concentration, medium.duration)))
    if named:
        notes.append(f"For atom indices, input 1 is {named[1]} and input 2 is your drawing.")
    return named, [*instruction, *notes, *thermal]


def _audited(fn):
    params = signature(fn)

    @wraps(fn)
    def checked(*args, **kwargs):
        from .core import molecule

        bound = params.bind(*args, **kwargs)
        bound.apply_defaults()
        values = bound.arguments
        printed = values["reagent"]
        context = {}
        named, notes = _prepare_inputs(values, context=context)
        report = fn(*bound.args, **bound.kwargs)
        if named:
            report["named_substrate"] = named[1]
        report["notes"].extend(notes)
        second = values.get("second")
        report["resolved_partner"] = (Chem.MolToSmiles(molecule(second), canonical=False)
                                      if second is not None else None)
        medium = _medium(str(values["solvent"]))
        report["resolved_solvent"] = medium.solvent
        if medium.duration or medium.concentration:
            report["notes"].append("Time or concentration recorded only; no kinetic or conversion model applied.")
        report["resolved_temperature"] = values["temperature"]
        inputs = [molecule(values["substrate"])]
        if second is not None:
            inputs.append(molecule(second))
        report["reactivity"]["orbitals"] = [_orbital_sites(m) for m in inputs]
        from ._site_reasoning import _analyze, _summarize
        from ._role_inputs import _describe
        sites = [_analyze(m) for m in inputs]
        report["reactivity"].update(printed=printed, components=_describe(context["chemical_stages"]),
                                    sites=sites, competition=[_summarize(s) for s in sites])
        report["context"] = dict(**context, solvent=medium.solvent, components=medium.components,
                                 protic=medium.protic,
                                 duration=medium.duration, concentration=medium.concentration,
                                 temperature_c=values["temperature"], stages=report["reactivity"]["components"])
        report["audit"] = _inspect(report, *inputs)
        report["audit"]["independent"] = _verify(report, inputs)
        from ._polar_prediction import _corroborate
        from ._approach import _prediction_geometry
        _corroborate(report, inputs[0], inputs[1] if second is not None else None, report["discovered_paths"])
        report["audit"]["geometry"] = _prediction_geometry(inputs[0], report["candidates"])
        status = report["status"]
        report["evidence"] = dict(
            basis="rule-based", outcome=(
                "conditions incompatible or unresolved" if report["reactivity"]["blocked"] else
                "outside supported scope" if status == "no prediction" else
                "ambiguous" if status == "unranked" else status),
            limitations=list(report["notes"]),
            endpoint_checks=[record["status"] for record in report["audit"]["independent"]],
        )
        return report

    return checked
