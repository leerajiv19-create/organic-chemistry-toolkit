"""Fixed course exercises, not general prediction rules.

Atom indices follow the first snapshot (or explicit _starts entry), then the feeds.
Hydrogens are looked up on the current intermediate, never inferred from
the endpoint. The last snapshot supplies only the required product check.
"""

from functools import partial

_worked = {}
# Comparison lessons use (initial substrate, lesson name) to look up the
# individual inputs in their original order. Each path has its own feeds.
_comparisons = {}


def _attach(course, units):
    from ._lecture_arrows import _overall
    from ._lecture_structures import _frames
    from ._lecture_ions import _IONS, _LABEL, _report

    for unit, lessons in units.items():
        for i, row in enumerate(lessons):
            key = (course, unit, row[0])
            if key == ("CHMB41", "7", "32–33"):
                from ._lecture_sodium import _report as _sodium_report

                snapshots = _frames[course][unit][row[0]]
                inputs = snapshots.split()[0], _overall[course][unit][row[0]]
                if inputs in _worked:
                    raise ValueError(f"Ambiguous lecture inputs: {inputs}")
                _worked[inputs] = partial(_sodium_report, row[1], snapshots)
                lessons[i] = (*row, *inputs)
                continue
            if course == "CHMB42" and unit == "3" and row[0] in _IONS:
                ion = _IONS[row[0]]
                inputs = ion, _LABEL
                expected = _frames[course][unit][row[0]].split()[-1]
                _worked[inputs] = partial(_report, ion, row[1], expected)
                lessons[i] = (*row, *inputs)
                continue
            if len(row) == 3 and key in _branches:
                snapshots = _frames[course][unit][row[0]].split("|")
                conditions = _overall[course][unit][row[0]].split("|")
                choices = []
                for seq, label, (title, *recipe) in zip(snapshots, conditions, _branches[key], strict=True):
                    frames = seq.split()
                    inputs = frames[0].split(".")[0], label, title
                    if inputs in _worked:
                        raise ValueError(f"Ambiguous lecture branch: {inputs}")
                    _worked[inputs] = partial(_replay, title, frames[0], frames[-1], *recipe)
                    choices.append(inputs)
                inputs = choices[0][0], row[1]
                if inputs in _comparisons or inputs in _worked:
                    raise ValueError(f"Ambiguous lecture comparison: {inputs}")
                _comparisons[inputs] = tuple(choices)
                lessons[i] = (*row, *inputs)
                continue
            if len(row) != 3 or key not in _recipes:
                continue
            frames = _frames[course][unit][row[0]].split()
            source = _starts.get(key, frames[0])
            inputs = source.split(".")[0], _overall[course][unit][row[0]]
            if inputs in _worked:
                raise ValueError(f"Ambiguous lecture inputs: {inputs}")
            _worked[inputs] = partial(_replay, row[1], source, frames[-1], *_recipes[key])
            lessons[i] = (*row, *inputs)


def _comparison(choices):
    """Combine separately verified paths without combining reactants or products."""
    import pandas as pd

    steps, candidates, notes = [], [], []
    for number, inputs in enumerate(choices, 1):
        report = _worked[inputs]()
        steps.append(report["steps"].assign(path=number))
        candidates.append(report["candidates"])
        notes.extend(report["notes"])
    return dict(steps=pd.concat(steps, ignore_index=True),
                candidates=pd.concat(candidates, ignore_index=True),
                branch_inputs=dict(enumerate(choices, 1)), notes=list(dict.fromkeys(notes)))


def _localize(mol):
    from rdkit import Chem

    # Keep the same alternating bonds through substitution. Canonical ranking
    # can otherwise swap the Kekulé form after a substituent is introduced.
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True, canonical=False)
    except TypeError:  # Older RDKit used input order by default.
        Chem.Kekulize(mol, clearAromaticFlags=True)


class _Path:
    def __init__(self, source):
        from rdkit import Chem

        self.mol = Chem.AddHs(Chem.MolFromSmiles(source))
        _localize(self.mol)
        self.steps = []

    def h(self, donor):
        return next(a.GetIdx() for a in self.mol.GetAtomWithIdx(donor).GetNeighbors()
                    if a.GetAtomicNum() == 1 and not a.GetIsotope())

    def move(self, title, *pairs):
        from .electron_flow import _transfer

        moves = [(s, t, 0.32 if i % 2 == 0 else -0.32) for i, (s, t) in enumerate(pairs)]
        after = _transfer(self.mol, moves)
        _localize(after)
        self.steps.append((title, self.mol, moves, after))
        self.mol = after

    def proton(self, donor, base, title):
        h = self.h(donor)
        self.move(title, (base, (base, h)), ((donor, h), donor))

    def add(self, c, o, nu, title="Attack the carbonyl and move its π pair to oxygen"):
        self.move(title, (nu, (nu, c)), ((c, o), o))

    def collapse(self, c, o, leaving, title):
        self.move(title, (o, (o, c)), ((c, leaving), leaving))

    def enolate(self, alpha, c, o, base):
        h = self.h(alpha)
        self.move("Remove α-H and delocalize the negative charge onto oxygen",
                  (base, (base, h)), ((alpha, h), (alpha, c)), ((c, o), o))

    def trap(self, alpha, c, o, donor, title):
        h = self.h(donor)
        self.move(title, (o, (o, c)), ((alpha, c), (alpha, h)), ((donor, h), donor))


def _replay(name, source, expected, feeds, recipe, *args):
    import pandas as pd
    from rdkit import Chem
    from .electron_flow import _check_path, _inventory, _mapped_state, _point

    path = _Path(".".join(filter(None, (source, feeds))))
    recipe(path, *args)
    products = tuple(map(Chem.CanonSmiles, expected.split(".")))
    hooks = getattr(path, "fishhooks", set())
    if hooks:
        # Mixed widths share the same intermediate objects. Check each event
        # at its own width, and the required endpoint on the last event.
        checks = []
        for index, step in enumerate(path.steps):
            if index and step[1] is not path.steps[index-1][3]:
                raise ValueError("Disconnected mixed-width lecture path")
            checks.extend(_check_path([step], products if index == len(path.steps)-1 else (),
                                      1 if index in hooks else 2))
    else:
        checks = _check_path(path.steps, products, 2)
    rows = []
    for i, (title, before, moves, after) in enumerate(path.steps, 1):
        arrows = []
        for start, end, bend in moves:
            if i-1 not in hooks and isinstance(end, tuple) and not before.GetBondBetweenAtoms(*end):
                donors = start if isinstance(start, tuple) else (start,)
                end, = set(end).difference(donors)
            arrows.append((start, end, bend))
        _, charge, electrons = _inventory(after)
        rows.append(dict(
            path=1, step=i, mechanism=name, rank="worked example", action=title,
            before=Chem.MolToSmiles(before), after=Chem.MolToSmiles(after),
            mapped_before=_mapped_state(before), mapped_after=_mapped_state(after),
            transfers=[(s, t) for s, t, _ in moves], drawing_arrows=arrows,
            arrow_guide="; ".join(f"{j}: {_point(s)} → {_point(t)}"
                                  for j, (s, t, _) in enumerate(moves, 1)),
            electrons_per_arrow=1 if i-1 in hooks else 2, independent_electrons=checks[i-1],
            charge=charge, electrons=electrons, verified=True))
    notes = ["Worked examples do not rank products. Later reagents are reserved until "
             "their step. Proton transfers can represent solvent relays; spectator ions "
             "and unassigned stereochemistry are omitted."]
    if recipe in {_acid_reduction, _dibal, _nitrile_reduction, _cuprate, _friedel, _methyl_addition}:
        notes.append("Metal complexes illustrate formal transfers only. Neither aggregation "
                     "nor the final speciation of inorganic residues is assigned.")
    if recipe is _diazo:
        notes.append("Water capture and N₂ departure are grouped; the drawing does not "
                     "distinguish a tight ion pair from a concerted event.")
    if recipe is _sandmeyer:
        notes.append("CuCl and [CuCl]⁺ track Cu(I)/Cu(II) and the transferred chloride only. "
                     "Other ligands and spin states are unspecified. SET and N₂ loss are grouped.")
    if recipe is _fumarase:
        notes.append("Formal reverse E1cb model. N and NH₄⁺ stand for two enzyme proton sites, "
                     "not added ammonia. Neutral acid drawings follow the slides, not solution "
                     "ionization. The L face is supplied; residue identities, timing and the "
                     "route of the proton relay resetting the two sites are not assigned.")
    if recipe is _phase:
        notes.append("Only the covalent step has arrows. Ion pairing and phase exchange "
                     "are physical processes; all counterions remain in the ledger.")
    if recipe is _chlorosulfite:
        notes.append("This worked variant assumes pyridine as a proton acceptor with SOCl₂.")
    if recipe is _hvz:
        notes.append("A catalytic equivalent of HBr represents acid-assisted enolization. "
                     "Water is reserved for the hydrolysis stage.")
    if recipe is _stork:
        notes.append("Remove water and separate the enamine before adding the electrophile. "
                     "Water returns at hydrolysis; the proton shuttle represents separate stages.")
    return dict(steps=pd.DataFrame(rows), candidates=pd.DataFrame([dict(products=products)]), notes=notes)


def _exchange(p):
    p.move("Transfer D from deuterated hydronium to ethanol", (2, (2, 3)), ((3, 4), 4))
    p.proton(2, 4, "Water takes the original alcohol H; D stays on ethanol")


def _ring(p):
    h = p.h(7)
    p.move("Protonate the terminal alkene carbon", ((0, 1), (0, h)), ((7, h), 7))
    p.move("Expand the four-membered ring by migration of a ring C–C bond", ((2, 4), (1, 4)))
    p.move("Bromide traps the tertiary ring cation", (7, (7, 2)))


def _peracid(p):
    h = p.h(6)
    p.move("Concerted oxygen transfer, O–O cleavage and cyclic proton transfer",
           ((0, 1), (0, 6)), ((6, h), (6, 1)), ((3, 4), (4, h)), ((5, 6), (5, 3)))


def _geminal(p):
    for br in (3, 4):
        h = p.h(br)
        p.move("Add H to the terminal carbon", ((1, 2), (2, h)), ((br, h), br))
        p.move("Trap the internal cation with bromide", (br, (br, 1)))


def _dehydrate(p):
    p.proton(5, 4, "Protonate the primary alcohol")
    h = p.h(2)
    p.move("Water removes β-H as water leaves; no primary carbocation",
           (5, (5, h)), ((2, h), (2, 3)), ((3, 4), 4))
    h = p.h(5)
    p.move("Reprotonate but-1-ene at the terminal carbon", ((2, 3), (3, h)), ((5, h), 5))
    h = p.h(1)
    p.move("Lose H to form but-2-ene; geometry unspecified", (5, (5, h)), ((1, h), (1, 2)))


def _ether(p):
    p.proton(7, 2, "Protonate the ether with HI")
    p.move("Cleavage releases ethanol and a tertiary carbocation", ((2, 3), 2))
    p.move("Capture with iodide", (7, (7, 3)))


def _open(p):
    p.proton(5, 4, "Activate the epoxide")
    p.move("Water attacks the more substituted carbon opposite the ring oxygen",
           (6, (6, 1)), ((1, 4), 4))
    p.proton(6, 5, "Release the vicinal diol and regenerate acid")


def _acyl(p, c, o, leaving, nu, route):
    p.add(c, o, nu)
    if route == "ethanol":
        p.proton(nu, leaving, "Relay a proton from nitrogen to the ethoxy oxygen")
    p.collapse(c, o, leaving, "Restore C=O and release " + route)
    if route == "acetate":
        p.proton(nu, leaving, "Acetate deprotonates the protonated ester")


def _thermal(p):
    p.proton(3, 6, "Acid–base reaction gives the ammonium carboxylate")
    p.proton(6, 3, "Follow the neutral fraction at equilibrium under forcing conditions")
    p.add(1, 2, 6)
    p.proton(6, 2, "Proton relay gives the neutral tetrahedral intermediate")
    p.proton(2, 3, "Convert one OH to a water leaving group")
    p.collapse(1, 2, 3, "Eliminate water and restore C=O")


def _nitrile(p):
    p.proton(4, 3, "Protonate nitrile nitrogen")
    p.add(2, 3, 5, "Water adds to nitrilium carbon as a π pair moves to nitrogen")
    p.proton(5, 4, "Release the imidic acid")
    p.proton(4, 3, "Reprotonate nitrogen")
    h = p.h(5)
    p.move("Remove O–H as C=O forms and C=N opens to the amide",
           (4, (4, h)), ((5, h), (5, 2)), ((2, 3), 3))
    p.proton(4, 5, "Protonate the amide carbonyl")
    p.add(2, 5, 6)
    p.proton(6, 3, "Proton relay to the amide nitrogen")
    p.collapse(2, 5, 3, "Release ammonia")
    p.proton(5, 3, "Ammonia takes the extra proton to form ammonium")


def _cyanohydrin(p):
    p.proton(0, 9, "Hydroxide removes the alcohol proton")
    p.collapse(1, 0, 2, "Form the ketone and release cyanide")


def _hydrate(p):
    p.proton(3, 2, "Activate the aldehyde with acid")
    p.add(1, 2, 4)
    p.proton(4, 3, "Release the geminal diol and regenerate hydronium")


def _alkylate(p):
    for c, base in ((2, 8), (4, 9), (6, None)):
        p.move("Nitrogen displaces iodide at methyl carbon", (1, (1, c)), ((c, c+1), c+1))
        if base is not None:
            p.proton(1, base, "Base restores the nitrogen lone pair before further alkylation")


def _condense(p, c, o, n, acid, alpha=None):
    p.add(c, o, n)
    p.proton(n, o, "Relay H from N to O to form the carbinolamine")
    p.proton(acid, o, "Protonate OH to make water a leaving group")
    p.collapse(c, n, o, "Nitrogen forms C=N as water departs")
    if alpha is not None:
        h = p.h(alpha)
        p.move("Water removes α-H; the iminium ion becomes an enamine",
               (acid, (acid, h)), ((alpha, h), (alpha, c)), ((c, n), n))


def _oxime(p):
    _condense(p, 1, 3, 4, 6)
    p.proton(4, 6, "Remove N–H and release the oxime")


def _reductive(p):
    _condense(p, 1, 2, 4, 6)
    p.move("Transfer B–H from triacetoxyborohydride to iminium carbon",
           ((7, p.h(7)), (p.h(7), 1)), ((1, 4), 4))


def _stork(p, c, o, n, alpha, acid, electrophile, mode):
    _condense(p, c, o, n, acid, alpha)
    e = electrophile
    attack = ((n, (n, c)), ((alpha, c), (alpha, e)))
    if mode == "alkyl":
        p.move("Enamine displaces bromide by SN2", *attack, ((e, e+1), e+1))
    elif mode == "acyl":
        p.move("Enamine attacks acetyl chloride", *attack, ((e, e+1), e+1))
        p.collapse(e, e+1, e+2, "Re-form C=O and release chloride")
    else:
        p.move("Attack the enone β carbon and form the acceptor enolate", *attack,
               ((e, e+1), (e+1, e+2)), ((e+2, e+4), e+4))
        p.trap(e+1, e+2, e+4, acid, "Protonate the enolate at carbon")
    p.add(c, n, o, "Water attacks the iminium carbon during hydrolysis")
    p.proton(o, n, "Relay a proton to the departing amine")
    p.collapse(c, o, n, "Restore the carbonyl and release the amine")
    p.proton(o, n, "Transfer the remaining oxonium proton to the basic amine")


def _enol(p):
    p.enolate(2, 1, 0, 7)
    p.proton(7, 0, "Protonate oxygen to show the enol side of the equilibrium")


def _brominate(p):
    p.proton(4, 3, "Protonate acetone")
    h = p.h(0)
    p.move("Water removes α-H to form the enol", (4, (4, h)), ((0, h), (0, 1)), ((1, 3), 3))
    p.move("Enol attacks bromine while C=O reforms", (3, (3, 1)), ((0, 1), (0, 5)), ((5, 6), 6))
    p.proton(3, 7, "Water removes the oxonium proton")


def _alkyl_enolate(p, alpha, c, o, base, alkyl):
    p.enolate(alpha, c, o, base)
    p.move("Enolate carbon displaces bromide by SN2",
           (o, (o, c)), ((alpha, c), (alpha, alkyl)), ((alkyl, alkyl+1), alkyl+1))


def _michael(p, alpha, c, o, base):
    p.enolate(alpha, c, o, base)
    p.move("Form the C–C bond at the β carbon of methyl vinyl ketone",
           (o, (o, c)), ((alpha, c), (alpha, 7)), ((7, 8), (8, 9)), ((9, 11), 11))
    p.trap(8, 9, 11, base, "Protonate the acceptor enolate at carbon")


def _aldol(p, alpha, c, o, acceptor, oxygen, water):
    p.move("Add enolate carbon to the second carbonyl",
           (o, (o, c)), ((alpha, c), (alpha, acceptor)), ((acceptor, oxygen), oxygen))
    p.proton(water, oxygen, "Water protonates the aldolate")
    p.enolate(alpha, c, o, water)
    p.move("E1cb: restore C=O and expel hydroxide to give the conjugated enone",
           (o, (o, c)), ((alpha, c), (alpha, acceptor)), ((acceptor, oxygen), oxygen))


def _robinson(p):
    _michael(p, 2, 1, 0, 12)
    p.enolate(10, 9, 11, 12)
    _aldol(p, 10, 9, 11, 1, 0, 12)


def _claisen(p, alpha, c, o, ester, oxygen, leaving, base, acid):
    p.enolate(alpha, c, o, base)
    p.move("Enolate carbon attacks the ester carbonyl",
           (o, (o, c)), ((alpha, c), (alpha, ester)), ((ester, oxygen), oxygen))
    p.collapse(ester, oxygen, leaving, "Collapse the tetrahedral intermediate and expel ethoxide")
    p.enolate(alpha, c, o, leaving)
    p.trap(alpha, c, o, acid, "Acid workup protonates the stabilized enolate at carbon")


def _decarboxylate(p, c, o, alpha, acid, oh, shuttle):
    h = p.h(oh)
    p.move("Heat: cyclic proton transfer and loss of CO₂ give the enol",
           ((c, o), (o, h)), ((oh, h), (oh, acid)), ((alpha, acid), (alpha, c)))
    p.trap(alpha, c, o, shuttle, "Protonate the enol carbon as C=O reforms")
    p.proton(o, shuttle, "Remove the oxonium proton and regenerate acid")


def _ester_synthesis(p, alpha, c, o, base, alkyl, esters, shuttle):
    _alkyl_enolate(p, alpha, c, o, base, alkyl)
    for ester, oxygen, leaving, hydroxide, acid in esters:
        p.add(ester, oxygen, hydroxide)
        p.collapse(ester, oxygen, leaving, "Collapse the intermediate and expel ethoxide")
        p.proton(hydroxide, leaving, "Ethoxide removes the carboxylic proton")
    for _, _, _, hydroxide, acid in esters:
        p.proton(acid, hydroxide, "Acid workup protonates the carboxylate")
    ester, oxygen, _, hydroxide, _ = esters[-1]
    _decarboxylate(p, c, o, alpha, ester, hydroxide, shuttle)


def _crossed(p):
    p.enolate(0, 1, 3, 12)
    _aldol(p, 0, 1, 3, 5, 4, 12)


def _phosphorylate(p):
    p.move("Substitute at phosphorus and release chloride", (0, (0, 8)), ((8, 9), 9))
    p.proton(0, 12, "Pyridine deprotonates the activated alcohol")
    h = p.h(2)
    p.move("E2: assume a trans-diaxial H and leaving group in the reactive chair",
           (18, (18, h)), ((2, h), (2, 1)), ((1, 0), 0))


def _chlorosulfite(p):
    p.move("Substitute at sulfur and expel chloride", (3, (3, 5)), ((5, 6), 6))
    p.proton(3, 8, "Pyridine as added base removes the O–H proton")
    p.add(1, 2, 6, "Chloride attacks the activated acyl carbon")
    p.collapse(1, 2, 3, "Form the acid chloride and release chlorosulfite")
    p.collapse(5, 3, 7, "Fragment chlorosulfite into SO₂ and chloride")


def _acetal(p):
    p.proton(4, 3, "Protonate the conjugated aldehyde with HBr")
    p.move("Bromide adds at β carbon to form the enol", (4, (4, 0)),
           ((0, 1), (1, 2)), ((2, 3), 3))
    p.trap(1, 2, 3, 9, "Tautomerize by protonation at carbon")
    p.proton(3, 9, "Release the saturated aldehyde")
    p.proton(9, 3, "Activate the carbonyl for glycol addition")
    p.add(2, 3, 5)
    p.proton(5, 9, "Release the neutral hemiacetal")
    p.proton(9, 3, "Make water a leaving group")
    p.collapse(2, 5, 3, "Expel water with donation from the ether oxygen")
    p.add(2, 5, 8, "Close the five-membered ring at oxocarbenium carbon")
    p.proton(8, 9, "Release the cyclic acetal")


def _wolff(p):
    p.add(1, 3, 4)
    p.proton(4, 3, "Proton relay to the carbinolamine")
    h = p.h(4)
    p.move("Formal solvent-assisted dehydration to the hydrazone",
           (3, (3, h)), ((4, h), (4, 1)), ((1, 3), 3))
    h = p.h(5)
    p.move("Remove terminal N–H and delocalize onto carbon",
           (6, (6, h)), ((5, h), (5, 4)), ((4, 1), 1))
    p.proton(6, 1, "Protonate carbon to give the diazene")
    p.proton(5, 6, "Remove the remaining terminal N–H")
    p.collapse(4, 5, 1, "Form N₂ as the C–N pair moves to carbon")
    p.proton(6, 1, "Protonate carbon to release propane")


def _restore(p, site, other, base):
    h = p.h(site)
    p.move("Remove the ipso H to restore aromaticity", (base, (base, h)), ((site, h), (site, other)))


def _chlorinate(p):
    p.move("Coordinate chlorine to FeCl₃", (7, (7, 8)))
    p.move("A benzene π pair attacks chlorine and expels FeCl₄⁻",
           ((0, 1), (0, 6)), ((6, 7), 7))
    h = p.h(0)
    p.move("Regenerate FeCl₃ as the ring rearomatizes", ((8, 7), (7, h)), ((0, h), (0, 1)))


def _nitrate(p, site, other, n, acid):
    p.proton(acid, n+2, "Sulfuric acid protonates nitric acid")
    p.collapse(n, n+1, n+2, "Water leaves to give nitronium")
    p.move("Attack nitronium nitrogen and move one π pair to oxygen",
           ((site, other), (site, n)), ((n, n+1), n+1))
    _restore(p, site, other, acid)


def _sulfonate(p):
    p.move("Benzene attacks SO₃", ((0, 1), (0, 7)), ((7, 6), 6))
    _restore(p, 0, 1, 10)
    p.proton(10, 6, "Protonate sulfonate; this path follows the forward direction")


def _azo(p):
    p.move("Para attack on terminal diazonium nitrogen",
           ((11, 12), (12, 0)), ((0, 1), 1))
    _restore(p, 12, 11, 15)
    p.proton(16, 8, "Acid workup protonates phenoxide")


def _pyrrole(p):
    p.move("Attack Br₂ at C2 of pyrrole", ((1, 2), (2, 5)), ((5, 6), 6))
    _restore(p, 2, 1, 6)


def _snar(p):
    p.move("Methylamine attacks C2; relay the ring π pairs to N",
           (8, (8, 1)), ((1, 2), (2, 3)), ((3, 4), (4, 5)), ((5, 6), 6))
    p.proton(8, 10, "A second methylamine removes an ammonium proton")
    p.move("Restore the pyridine ring and release chloride",
           (6, (6, 5)), ((5, 4), (4, 3)), ((3, 2), (2, 1)), ((1, 0), 0))


def _phase(p):
    p.move("After ion exchange and phase transfer, cyanide displaces bromide",
           (9, (9, 7)), ((7, 8), 8))


def _alcohol_chloride(p):
    p.move("Form the protonated chlorosulfite", (2, (2, 6)), ((6, 7), 7))
    p.proton(2, 9, "Pyridine removes the alcohol proton")
    # Original neighbours [C0, O2, C3, H] become [C0, C3, H, Cl7].
    # Moving the replacement two slots is even, so invert the local tag.
    p.move("Backside chloride displacement inverts the alcohol center",
           (7, (7, 1)), ((1, 2), 2))
    p.mol.GetAtomWithIdx(1).InvertChirality()
    p.collapse(6, 2, 8, "Chlorosulfite decomposes to sulfur dioxide and chloride")


def _dibrominate(p):
    from rdkit import Chem

    for br in (4, 6):
        p.move("Form a cyclic bromonium ion (bridged model)",
               ((1, 2), (1, br)), ((br, br+1), br+1), (br, (br, 2)))
        p.move("Bromide opens the bridge from the opposite face",
               (br+1, (br+1, 2)), ((2, br), br))
        if br == 4:
            bond = p.mol.GetBondBetweenAtoms(1, 2)
            bond.SetStereoAtoms(4, 5)
            bond.SetStereo(Chem.BondStereo.STEREOE)
            Chem.SetDoubleBondNeighborDirections(p.mol)


def _friedel(p):
    p.move("Coordinate acyl chloride to AlCl₃", (9, (9, 10)))
    p.move("Release the acylium ion", ((7, 9), 9))
    p.move("A benzene π pair attacks acylium carbon", ((0, 1), (0, 7)))
    h = p.h(0)
    p.move("AlCl₄⁻ removes the ring proton and restores aromaticity",
           ((9, 10), (9, h)), ((0, h), (0, 1)))
    p.move("The ketone binds the Lewis acid", (8, (8, 10)))
    p.move("Water displaces the ketone at workup (formal ligand exchange)",
           (14, (14, 10)), ((8, 10), 8))


def _cuprate(p):
    p.move("Formal propyl transfer from copper to acyl carbon",
           ((5, 6), (6, 2)), ((2, 3), 3))
    p.collapse(2, 3, 4, "Release chloride and form the ketone; copper speciation is not assigned")


def _dibal(p):
    p.move("Bind ester oxygen to aluminum at low temperature", (3, (3, 6)))
    h = p.h(6)
    p.move("Transfer the single Al–H hydride to the acyl carbon", ((6, h), (h, 2)), ((2, 3), 3))
    p.move("Water attacks aluminum during workup", (15, (15, 6)), ((3, 6), 3))
    p.proton(15, 3, "Release the hemiacetal; subsequent aluminum hydrolysis is omitted")
    p.proton(3, 4, "Relay a proton to the methoxy group")
    p.collapse(2, 3, 4, "Release methanol and the aldehyde")


def _acid_reduction(p):
    h = p.h(4)
    hydride = p.h(5)
    p.move("An Al–H bond deprotonates the acid, evolving H₂",
           ((5, hydride), (hydride, h)), ((4, h), 4))
    p.move("Bind the carboxylate oxygen to aluminum", (4, (4, 5)))
    hydride = p.h(5)
    p.move("Transfer a second hydride into C=O", ((5, hydride), (hydride, 2)), ((2, 3), 3))
    p.collapse(2, 3, 4, "Expel aluminum-bound oxygen to form the aldehyde equivalent")
    hydride = p.h(6)
    p.move("Reduce the aldehyde before workup", ((6, hydride), (hydride, 2)), ((2, 3), 3))
    p.proton(7, 3, "Water gives the primary alcohol; residual aluminum hydrolysis is omitted")


def _nitrile_reduction(p):
    p.move("Cyanide displaces bromide by SN2", (3, (3, 1)), ((1, 2), 2))
    for al in (5, 6):
        h = p.h(al)
        p.move("Transfer Al–H to carbon; bind the resulting N to aluminum",
               ((al, h), (h, 3)), ((3, 4), (4, al)))
    for al, water in ((5, 7), (6, 8)):
        p.move("Formal hydrolysis: water displaces nitrogen at aluminum",
               (water, (water, al)), ((al, 4), 4))
        p.proton(water, 4, "Protonate nitrogen at workup; further aluminum hydrolysis is omitted")


def _hvz(p):
    p.move("Substitute at PBr₃ to activate the acid oxygen", (4, (4, 5)), ((5, 6), 6))
    p.add(2, 3, 6, "Bromide attacks acyl carbon")
    p.collapse(2, 3, 4, "Release the acyl bromide")
    p.proton(11, 3, "HBr catalyzes enolization")
    h = p.h(1)
    p.move("Remove α-H to form the enol", (11, (11, h)), ((1, h), (1, 2)), ((2, 3), 3))
    p.move("Brominate the enol carbon", (3, (3, 2)), ((1, 2), (1, 9)), ((9, 10), 10))
    p.proton(3, 10, "Restore the neutral acyl bromide")
    p.add(2, 3, 12, "Water attacks acyl carbon during workup")
    p.collapse(2, 3, 6, "Expel bromide")
    p.proton(12, 13, "Release α-bromopropanoic acid; neither enantiomer is selected")


def _diazonium(p):
    p.proton(10, 7, "Acidify nitrite to nitrous acid")
    p.proton(11, 7, "Protonate OH in cold acid")
    p.collapse(8, 9, 7, "Eliminate water to give nitrosonium")
    p.add(8, 9, 0, "Amine nitrogen attacks nitrosonium")
    p.proton(0, 10, "Remove the ammonium proton")
    p.proton(10, 9, "Protonate nitroso oxygen")
    h = p.h(0)
    p.move("Form the diazohydroxide by proton transfer and π rearrangement",
           (10, (10, h)), ((0, h), (0, 8)), ((8, 9), 9))
    p.proton(10, 9, "Protonate OH to make a water leaving group")
    p.collapse(8, 0, 9, "Lose water to form the diazonium ion")


def _diazo(p, pyridyl=False):
    _diazonium(p)
    p.move("Warm aqueous capture with loss of N₂ (net solvent substitution)",
           (12, (12, 1)), ((1, 0), 0))
    p.proton(12, 11, "Release the hydroxyarene")
    if pyridyl:
        p.proton(11, 6, "Protonate pyridine nitrogen")
        h = p.h(12)
        p.move("Deprotonate oxygen and redistribute the π pairs to give pyridone",
               (11, (11, h)), ((12, h), (12, 1)), ((1, 2), (2, 3)),
               ((3, 4), (4, 5)), ((5, 6), 6))


def _sandmeyer(p):
    from rdkit import Chem
    from .electron_flow import _inventory

    _diazonium(p)
    p.fishhooks = set()

    def event(title, mol, moves):
        Chem.SanitizeMol(mol)
        _localize(mol)
        if _inventory(mol) != _inventory(p.mol):
            raise ValueError("Unbalanced Sandmeyer step")
        p.fishhooks.add(len(p.steps))
        p.steps.append((title, p.mol, moves, mol))
        p.mol = mol

    radical = Chem.RWMol(p.mol)
    radical.RemoveBond(1, 0)
    radical.GetAtomWithIdx(0).SetFormalCharge(0)
    radical.GetAtomWithIdx(1).SetNumRadicalElectrons(1)
    radical.GetAtomWithIdx(12).SetFormalCharge(1)
    event("Cu(I) donates one electron as N₂ leaves; retain one electron on aryl carbon",
          radical, [(12, 0, .32), ((1, 0), 0, -.4), ((1, 0), 1, .4)])
    product = Chem.RWMol(radical)
    product.RemoveBond(12, 13)
    product.GetAtomWithIdx(1).SetNumRadicalElectrons(0)
    product.AddBond(1, 13, Chem.BondType.SINGLE)
    event("Transfer Cl to the aryl radical and return one electron to Cu(II)",
          product, [(1, (1, 13), .32), ((12, 13), (1, 13), -.32), ((12, 13), 12, .4)])
    p.move("Bind chloride from the acid medium to restore CuCl", (14, (14, 12)))


def _fumarase(p):
    from rdkit import Chem

    h = p.h(8)
    p.move("A model enzyme base activates water as OH adds on the L-malate path",
           (9, (9, h)), ((8, h), 8), (8, (8, 4)), ((3, 4), (3, 1)), ((1, 0), 0))
    # Persistent neighbours: left carbon, right carbon, original H, water O.
    p.mol.GetAtomWithIdx(4).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    p.trap(3, 1, 0, 10, "The opposite acid site protonates carbon; restore the carbonyl")
    p.move("Reset both proton sites by a net solvent relay after product release",
           (10, (10, h)), ((9, h), 9))


def _allylic(p, site):
    leaving = 4 if site == 1 else 3
    c = leaving - 1
    p.move("Heterolysis gives an allylic cation and bromide", ((c, leaving), leaving))
    if site != c:
        p.move("Resonance contributor of the same cation, not a second intermediate",
               ((site, site+1), (site+1, c)))
    if site == 1:
        h = p.h(0)
        p.move("Methanol removes β-H to form the conjugated diene",
               (7, (7, h)), ((0, h), (0, 1)))
    else:
        p.move("Water captures the allylic cation through oxygen", (6, (6, site)))
        p.proton(6, 7, "A second water releases the allylic alcohol")


def _ether_sn2(p, oxygen, excess):
    methyl, iodine = oxygen+1, oxygen+2
    p.proton(iodine, oxygen, "HI protonates ether oxygen")
    p.move("Iodide attacks the less hindered methyl group from behind",
           (iodine, (iodine, methyl)), ((methyl, oxygen), oxygen))
    if excess:
        p.proton(iodine+1, oxygen, "A second equivalent of HI protonates ethanol")
        p.move("Iodide displaces water from ethyl carbon; methyl iodide remains",
               (iodine+1, (iodine+1, 1)), ((1, oxygen), oxygen))


def _aminal(p):
    _condense(p, 8, 9, 1, 10)
    p.add(8, 1, 6, "The second nitrogen closes the five-membered ring at iminium carbon")
    p.proton(6, 10, "Release the cyclic aminal without breaking either stereocenter's bonds")


def _methyl_addition(p, conjugate):
    if conjugate:
        p.move("Formal methyl transfer from copper to β carbon gives an enolate",
               ((5, 6), (6, 0)), ((0, 1), (1, 2)), ((2, 4), 4))
        p.trap(1, 2, 4, 8, "Acid workup protonates the enolate at carbon")
    else:
        p.move("Transfer methyl from the polarized C–Li bond to carbonyl carbon",
               ((5, 6), (5, 2)), ((2, 4), 4))
        p.proton(7, 4, "Acid workup protonates the alkoxide; the alkene is intact")


def _acrylate(p):
    p.proton(6, 3, "Protonate the ester carbonyl with HBr")
    p.move("Bromide adds at the β carbon as the conjugated π pairs shift",
           (6, (6, 0)), ((0, 1), (1, 2)), ((2, 3), 3))
    p.trap(1, 2, 3, 7, "Acid-catalyzed tautomerization: protonate the enol at carbon")
    p.proton(3, 7, "Release the saturated β-bromo ester")


def _crotonate(p):
    p.add(3, 4, 7)
    p.collapse(3, 4, 5, "Re-form the carbonyl and expel methoxide")
    p.proton(7, 5, "Methoxide takes the acid proton, leaving crotonate and methanol")


def _ethanal(p, acid):
    if acid:
        p.proton(3, 2, "Activate ethanal by protonating carbonyl oxygen")
        h = p.h(0)
        p.move("Water removes α-H as the enol forms and hydronium returns",
               (3, (3, h)), ((0, h), (0, 1)), ((1, 2), 2))
    else:
        p.enolate(0, 1, 2, 3)
        p.proton(3, 2, "Protonate enolate oxygen and regenerate hydroxide")


def _alpha_bromination(p, haloform):
    if haloform:
        alpha, o, feed, cycles = 0, 3, 4, 3
    else:
        alpha, o, feed, cycles = 2, 0, 7, 2
    for cycle in range(cycles):
        base = feed + 3*cycle
        br = base+1
        p.enolate(alpha, 1, o, base)
        p.move("Carbon bromination restores C=O and releases bromide",
               (o, (o, 1)), ((alpha, 1), (alpha, br)), ((br, br+1), br+1))
    if haloform:
        p.add(1, 3, 13, "A fourth hydroxide adds to the tribromomethyl ketone")
        p.collapse(1, 3, 0, "Restore C=O and expel the tribromomethyl anion")
        p.proton(13, 0, "Proton transfer gives acetate and bromoform")


_branches = {
    ("CHMB41", "9", "118–120"): (
        ("Water capture at C3", "O.O", _allylic, 2),
        ("Water capture at C1", "O.O", _allylic, 0),
        ("E1 in methanol", "CO", _allylic, 1)),
    ("CHMB41", "10", "46–47"): (
        ("Methyl propyl ether · one HI", "I", _ether_sn2, 3, False),
        ("Methyl ethyl ether · excess HI", "I.I", _ether_sn2, 2, True)),
    ("CHMB42", "7–8", "49"): (
        ("Pyrrolidine · iminium", "[OH3+]", _condense, 0, 1, 2, 7),
        ("Diamine · cyclic aminal", "[OH3+]", _aminal)),
    ("CHMB42", "7–8", "74–79"): (
        ("MeLi · 1,2 addition", "C[Li].[OH3+]", _methyl_addition, False),
        ("Me₂CuLi · 1,4 addition", "[Cu-](C)C.[OH3+]", _methyl_addition, True)),
    ("CHMB42", "7–8", "80"): (
        ("Acrylate · conjugate addition", "Br.[OH3+]", _acrylate),
        ("Crotonate · acyl substitution", "[OH-]", _crotonate)),
    ("CHMB42", "9", "17"): (
        ("Acid-catalyzed enolization", "[OH3+]", _ethanal, True),
        ("Base-catalyzed enolization", "[OH-]", _ethanal, False)),
    ("CHMB42", "9", "23–25"): (
        ("Cyclohexanone · two cycles", "[OH-].BrBr.[OH-].BrBr", _alpha_bromination, False),
        ("Acetone · haloform cleavage", "[OH-].BrBr.[OH-].BrBr.[OH-].BrBr.[OH-]", _alpha_bromination, True)),
}


# Start before enolate formation when the slide begins at the enolate.
# For phase transfer show the reacting halide first, not the spectator salt.
_starts = {
    ("CHMB42", "2", "43–44"): "Nc1ccccc1",
    ("CHMB42", "1", "36–38, 43"): "c1ccccc1",
    ("CHMB42", "1", "44–50"): "c1ccccc1.CC(=O)Cl",
    ("CHMB42", "9", "63–64"): "CC(C)=O.O=Cc1ccccc1",
    ("CHMB42", "10", "9–13"): "CC(=O)OCC.CCOC(=O)c1ccccc1",
    ("CHMB42", "11", "28–29"): "CCCCCCCCBr.[C-]#N.C[N+](C)(C)Cc1ccccc1.[Cl-]",
}


_recipes = {
    ("CHMB41", "2", "10"): ("", _Path.proton, 3, 4, "Hydroxide takes the carboxyl proton"),
    ("CHMB41", "5", "34–39"): ("", _Path.proton, 4, 3, "Protonate the carbonyl oxygen"),
    ("CHMB41", "6", "16"): ("Br", _ring),
    ("CHMB41", "6", "47–48"): ("O.N.[NH4+]", _fumarase),
    ("CHMB41", "6", "50–51"): ("", _peracid),
    ("CHMB41", "7", "16–18"): ("Br.Br", _geminal),
    ("CHMB41", "7", "20"): ("BrBr.BrBr", _dibrominate),
    ("CHMB41", "10", "13"): ("O=S(Cl)Cl.n1ccccc1", _alcohol_chloride),
    ("CHMB41", "10", "30–32"): ("[OH3+]", _dehydrate),
    ("CHMB41", "10", "33–36"): ("O=P(Cl)(Cl)Cl.n1ccccc1.n1ccccc1", _phosphorylate),
    ("CHMB41", "10", "43–45"): ("I", _ether),
    ("CHMB41", "10", "50–52"): ("[OH3+].O", _open),
    ("CHMB42", "1", "17"): (
        "[NH2-]", _Path.proton, 0, 5, "Remove the methylene H to complete the aromatic sextet"),
    ("CHMB42", "1", "34"): ("[Fe](Cl)(Cl)Cl", _chlorinate),
    ("CHMB42", "1", "36–38, 43"): ("O=[N+]([O-])O.OS(=O)(=O)O", _nitrate, 0, 1, 7, 10),
    ("CHMB42", "1", "39–43"): ("[O-]S(=O)(=O)O", _sulfonate),
    ("CHMB42", "1", "44–50"): ("[Al](Cl)(Cl)Cl.O", _friedel),
    ("CHMB42", "2", "43–44"): ("[O-]N=O.[OH3+].[OH3+].[Cu]Cl.[Cl-]", _sandmeyer),
    ("CHMB42", "2", "45–46"): ("[OH-].[OH3+]", _azo),
    ("CHMB42", "5", "42"): ("", _exchange),
    ("CHMB42", "6", "16–23"): ("", _acyl, 1, 0, 2, 12, "chloride"),
    ("CHMB42", "6", "29–30"): ("", _acyl, 1, 2, 3, 9, "acetate"),
    ("CHMB42", "6", "31–32"): ("", _acyl, 1, 2, 3, 6, "ethanol"),
    ("CHMB42", "6", "39–41"): ("", _thermal),
    ("CHMB42", "6", "44–45"): ("[OH3+].O.O", _nitrile),
    ("CHMB42", "6", "49–51"): ("O=S(Cl)Cl.n1ccccc1", _chlorosulfite),
    ("CHMB42", "7–8", "21–23"): ("[Cu-](CCC)CCC", _cuprate),
    ("CHMB42", "7–8", "28"): ("[OH-]", _cyanohydrin),
    ("CHMB42", "7–8", "32–34"): ("[AlH4-].[AlH4-].O", _acid_reduction),
    ("CHMB42", "7–8", "34–35"): ("[AlH](CC(C)C)CC(C)C.O", _dibal),
    ("CHMB42", "7–8", "42–43"): ("[OH3+]", _oxime),
    ("CHMB42", "7–8", "45–47"): ("[OH-]", _wolff),
    ("CHMB42", "7–8", "47"): ("[OH3+]", _condense, 2, 3, 7, 9, 1),
    ("CHMB42", "7–8", "48–49"): ("[OH3+].[BH-](OC(C)=O)(OC(C)=O)OC(C)=O", _reductive),
    ("CHMB42", "7–8", "50–53"): ("[OH3+].O", _hydrate),
    ("CHMB42", "7–8", "83"): ("Br.OCCO.[OH3+]", _acetal),
    ("CHMB42", "9", "6–16"): ("[OH-]", _enol),
    ("CHMB42", "9", "18–21"): ("[OH3+].BrBr.O", _brominate),
    ("CHMB42", "9", "28–30"): ("P(Br)(Br)Br.BrBr.Br.O.O", _hvz),
    ("CHMB42", "9", "38–43"): ("[NH2-].CCBr", _alkyl_enolate, 0, 1, 3, 4, 6),
    ("CHMB42", "9", "44–46"): ("N1CCCC1.[OH3+].CCBr", _stork, 1, 0, 7, 2, 12, 14, "alkyl"),
    ("CHMB42", "9", "47"): ("N1CCCC1.[OH3+].CC(=O)Cl", _stork, 1, 0, 7, 2, 12, 14, "acyl"),
    ("CHMB42", "9", "49–51"): ("C=CC(C)=O.[OH-]", _michael, 3, 1, 2, 12),
    ("CHMB42", "9", "52–53"): ("CNC.[OH3+].C=CC(C)=O", _stork, 1, 3, 5, 0, 7, 8, "Michael"),
    ("CHMB42", "9", "63–64"): ("[OH-]", _crossed),
    ("CHMB42", "10", "3–7"): ("CC(=O)OCC.[O-]CC.[OH3+]", _claisen, 0, 1, 2, 7, 8, 9, 12, 15),
    ("CHMB42", "10", "9–13"): ("[O-]CC.[OH3+]", _claisen, 0, 1, 2, 9, 10, 8, 17, 20),
    ("CHMB42", "10", "11"): ("[O-]CC.[OH3+]", _claisen, 2, 1, 0, 10, 11, 9, 12, 15),
    ("CHMB42", "10", "14–16"): ("[O-]CC.[OH3+]", _claisen, 5, 3, 4, 9, 10, 11, 14, 17),
    ("CHMB42", "10", "21–28"): ("[OH-]", _robinson),
    ("CHMB42", "10", "30–33"): ("[OH3+]", _decarboxylate, 1, 2, 3, 4, 6, 7),
    ("CHMB42", "10", "35–41"): (
        "[O-]CC.CBr.[OH-].[OH-].[OH3+].[OH3+].[OH3+]", _ester_synthesis,
        5, 3, 4, 11, 14, ((3, 4, 2, 16, 18), (6, 7, 8, 17, 19)), 20),
    ("CHMB42", "10", "43–47"): (
        "[O-]CC.CBr.[OH-].[OH3+].[OH3+]", _ester_synthesis,
        3, 1, 2, 9, 12, ((4, 5, 6, 14, 15),), 16),
    ("CHMB42", "11", "10–14"): ("", _Path.proton, 3, 2, "Transfer H from hydronium to amine N"),
    ("CHMB42", "11", "15–18"): ("CI.CI.[OH-].[OH-]", _alkylate),
    ("CHMB42", "11", "19–21"): ("[O-]N=O.[OH3+].[OH3+].O", _diazo),
    ("CHMB42", "11", "28–29"): ("", _phase),
    ("CHMB42", "11", "32–35"): ("[AlH4-].[AlH4-].O.O", _nitrile_reduction),
    ("CHMB42", "11", "43–53"): ("BrBr", _pyrrole),
    ("CHMB42", "11", "56–62"): ("O=[N+]([O-])O.OS(=O)(=O)O", _nitrate, 2, 3, 7, 10),
    ("CHMB42", "11", "63–67"): ("CN", _snar),
    ("CHMB42", "11", "70"): ("[O-]N=O.[OH3+].[OH3+].O", _diazo, True),
}
