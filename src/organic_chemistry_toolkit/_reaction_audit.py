"""Independent substrate features and inventory checks for prediction reports."""

from collections import Counter
from functools import wraps
from inspect import signature

from rdkit import Chem

from ._ionic_reagent import _anions, _free_anion
from ._pair_paths import _PAIR, _donor, _simple
from ._reagent_interpreter import _interpret
from ._independent_review import _verify
from ._electronic import _orbital_sites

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
        available = [n.GetIdx() for n in beta if n.GetTotalNumHs(includeNeighbors=True)]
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
    sites = Chem.FindPotentialStereo(mol)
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
                              for product in products for site in Chem.FindPotentialStereo(product))
            labels = [name for name in delta if name[0].isdigit()]
            checks.append({"delta": delta, "isotope_changes": labels, "unspecified": unspecified,
                               "review": row.verification})
    return {"sites": features, "paths": checks, "stereo": list(_relationships(singles))}


def _resolve_reagent(supplied, second, solvent, substrate=None):
    supplied, second, solvent, notes = _interpret(supplied, second, solvent, substrate)
    anion = _free_anion(supplied)
    profile = _anions.get(anion)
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


def _audited(fn):
    params = signature(fn)

    @wraps(fn)
    def checked(*args, **kwargs):
        from .core import molecule

        bound = params.bind(*args, **kwargs)
        bound.apply_defaults()
        values = bound.arguments
        values["reagent"], values["second"], values["solvent"], notes = _resolve_reagent(
            values["reagent"], values["second"], values["solvent"], values["substrate"])
        report = fn(*bound.args, **bound.kwargs)
        report["notes"].extend(notes)
        second = values.get("second")
        report["resolved_partner"] = (Chem.MolToSmiles(molecule(second), canonical=False)
                                      if second is not None else None)
        report["resolved_solvent"] = values["solvent"]
        inputs = [molecule(values["substrate"])]
        if second is not None:
            inputs.append(molecule(second))
        report["reactivity"]["orbitals"] = [_orbital_sites(m) for m in inputs]
        report["audit"] = _inspect(report, *inputs)
        report["audit"]["independent"] = _verify(report, inputs)
        from ._polar_prediction import _corroborate
        from ._approach import _prediction_geometry
        _corroborate(report, inputs[0], inputs[1] if second is not None else None, report["discovered_paths"])
        report["audit"]["geometry"] = _prediction_geometry(inputs[0], report["candidates"])
        return report

    return checked
