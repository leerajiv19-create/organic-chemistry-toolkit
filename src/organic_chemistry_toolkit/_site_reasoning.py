"""Local structural clues, not predictions. Proton indices name the H-bearing atom."""

from rdkit import Chem

from ._advanced_families import _ALKOXY_SITE, _AZOLE_SITE

# Match the local transfer bond only. Family-specific checks still decide
# whether other sites, proton sources or metal speciation exclude a pathway.
_GRIGNARD = Chem.MolFromSmarts("[#6]-[Mg;D2]-[Cl,Br,I;D1]")
_ORGANOLITHIUM = Chem.MolFromSmarts("[#6]-[Li;D1]")

_CARBONYL = Chem.MolFromSmarts("[CX3+0]=[OX1+0]")
_DONORS = (
    ("[O,N,S,C;-1;!$([O-]-C=O);!$([O-]-[N+]=O)]", "anion",
     "Negative charge can supply an electron pair; check resonance."),
    ("[NX3+0;!$(N-[C,S,P]=[O,S,N]);!$(N-N=*)]-[#6]", "amine",
     "Nitrogen has a lone pair; protonation would tie it up."),
    ("[nH0+0;X2]", "pyridine-like nitrogen", "The lone pair lies outside the aromatic pi system."),
    ("[OX2H+0]-[#6;!$(C=O)]", "hydroxyl oxygen", "Oxygen can donate a lone pair or lose H."),
    ("[SX2+0]-[#6;!$(C=O)]", "sulfur", "Divalent sulfur has polarizable lone pairs."),
    ("[#6]-[Li,Mg]", "organometallic carbon", "The metal bond is polarized toward carbon."),
)
_ACIDS = (
    ("[OH+0]-[CX3]=O", "carboxylic acid O-H", "The carboxylate shares charge over two oxygens."),
    ("[OH+0]-c", "phenol O-H", "Resonance spreads phenoxide charge into the ring."),
    ("[OH+0]-[CX4]", "alcohol O-H", "A strong base can form an alkoxide."),
    ("[SH+0]-[#6]", "thiol S-H", "Sulfur can accommodate the negative charge of a thiolate."),
    ("[N+;!H0]-[#6]", "ammonium N-H", "Proton loss neutralizes the positive nitrogen."),
    ("[NX3+0;!H0]-[CX3]=O", "amide N-H", "The negative charge can spread onto oxygen."),
    ("[NX3+0;!H0;!$(N-[C,S,P]=[O,S,N])]-[#6]", "amine N-H",
     "A very strong base can remove this proton."),
    ("[CH]#C", "terminal alkyne C-H", "An sp carbon holds the acetylide lone pair close to its nucleus."),
    ("[nH;+0;r5]", "aromatic N-H", "Deprotonation can expose a nitrogen donor; compare N sites."),
)
_RULES = [(role, Chem.MolFromSmarts(pattern), kind, clue)
          for role, rules in (("nucleophile", _DONORS), ("acidic proton", _ACIDS))
          for pattern, kind, clue in rules]
_ALPHA = Chem.MolFromSmarts("[CX4;!H0]-[$(C=O),$(C#N),$([N+](=O)[O-])]")
_CONJUGATED = Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=O")
_EPOXIDE = Chem.MolFromSmarts("[OX2]1[CX4][CX4]1")
_DISPLACE = Chem.MolFromSmarts("[CX4]-[Cl,Br,I,$([OX2]-S(=O)(=O)-[#6])]")
_AROMATIC_DISPLACEMENT = (
    Chem.MolFromSmarts(_ALKOXY_SITE + "-F"),
    Chem.MolFromSmarts(_AZOLE_SITE + "-[Cl,Br]"),
)


def _acyl_type(atom, oxygen, carbonyls):
    others = [a for a in atom.GetNeighbors() if a.GetIdx() != oxygen and a.GetAtomicNum() > 1]
    groups = sorted(a.GetSymbol() for a in others if a.GetAtomicNum() != 6)
    if not groups:
        return "aldehyde" if atom.GetTotalNumHs(True) else "ketone"
    if groups == ["O"]:
        o = next(a for a in others if a.GetSymbol() == "O")
        if o.GetFormalCharge() < 0:
            return "carboxylate"
        if o.GetTotalNumHs(True):
            return "carboxylic acid"
        if any(n.GetIdx() != atom.GetIdx() and n.GetIdx() in carbonyls for n in o.GetNeighbors()):
            return "anhydride"
        return "ester"
    if len(groups) == 1 and groups[0] in ("F", "Cl", "Br", "I"):
        return "acyl halide"
    return {("N",): "amide", ("S",): "thioester", ("N", "O"): "carbamate",
            ("O", "O"): "carbonate", ("N", "N"): "urea"}.get(tuple(groups), "carbonyl")


def _displacement_site(center: Chem.Atom) -> tuple[int, list[int], bool, bool]:
    """Carbon substitution, potential sp3 beta-H sites, quaternary adjacency and tight ring.

    The ring restriction concerns an external leaving group. Breaking a bond
    of a strained heterocycle instead releases strain and is a separate edit.
    """
    neighbors = [n for n in center.GetNeighbors() if n.GetAtomicNum() == 6]
    beta = [n.GetIdx() for n in neighbors if n.GetTotalNumHs(True)
            and n.GetHybridization() == Chem.HybridizationType.SP3]
    crowded = any(sum(a.GetAtomicNum() == 6 for a in n.GetNeighbors()) == 4 for n in neighbors)
    return len(neighbors), beta, crowded, center.IsInRingSize(3)


def _analyze(mol):
    """Return unranked sites for a concrete, closed-shell organic RDKit molecule."""
    if not isinstance(mol, Chem.Mol) or mol.HasQuery() or mol.NeedsUpdatePropertyCache():
        return []
    if not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()) or any(
            not a.GetAtomicNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return []
    sites = []
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False, includeAtomMaps=False)
    atom = mol.GetAtomWithIdx

    def add(role, kind, i, evidence, **extra):
        sites.append(dict(role=role, kind=kind, atom=i, evidence=evidence,
                          ring=atom(i).IsInRing(), symmetry=ranks[i], **extra))

    for role, query, kind, clue in _RULES:
        for i in sorted({match[0] for match in mol.GetSubstructMatches(query)}):
            add(role, kind, i, clue)

    carbonyls = dict(mol.GetSubstructMatches(_CARBONYL))
    for i, o in carbonyls.items():
        kind = _acyl_type(atom(i), o, carbonyls)
        if kind == "carboxylate":
            for n in atom(i).GetNeighbors():
                if n.GetAtomicNum() == 8:
                    add("nucleophile", "carboxylate oxygen", n.GetIdx(),
                        "Both oxygens share the negative charge.", resonance_center=ranks[i])
            continue
        clue = "Oxygen pulls electron density away from the carbonyl carbon."
        if kind in ("amide", "carbamate", "urea"):
            clue += " Nitrogen lone-pair donation reduces its electrophilicity."
        add("electrophile", kind, i, clue, oxygen=o)
        if kind in ("acyl halide", "anhydride", "thioester"):
            leaving = {"acyl halide": "halide", "anhydride": "carboxylate", "thioester": "thiolate"}
            for n in atom(i).GetNeighbors():
                if n.GetIdx() != o and n.GetAtomicNum() not in (1, 6):
                    add("leaving group", leaving[kind],
                        n.GetIdx(), "Collapse after acyl attack can expel this group.", center=i)

    anchors = {}
    for i, j in mol.GetSubstructMatches(_ALPHA):
        anchors.setdefault(i, []).append(j)
    for i, adjacent in anchors.items():
        count = len(adjacent)
        add("acidic proton", "alpha C-H", i,
            f"After proton loss, resonance can spread charge into {count} adjacent pi "
            + ("group." if count == 1 else "groups."), anchors=sorted(adjacent))

    for bond in mol.GetBonds():
        if (bond.GetBondTypeAsDouble() in (2, 3)
                and bond.GetBeginAtom().GetAtomicNum() == bond.GetEndAtom().GetAtomicNum() == 6):
            i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()), key=lambda k: (ranks[k], k))
            add("nucleophile", "alkene" if bond.GetBondTypeAsDouble() == 2 else "alkyne",
                i, "The carbon-carbon pi bond can donate to an electrophile.",
                partner=j, partner_symmetry=ranks[j])
    for beta, _, c, _ in mol.GetSubstructMatches(_CONJUGATED):
        add("electrophile", "conjugated beta carbon", beta,
            "The C=C shares a pi system with C=O, allowing conjugate attack.", carbonyl=c)
    for o, i, j in mol.GetSubstructMatches(_EPOXIDE):
        for c in (i, j):
            add("electrophile", "epoxide", c,
                "Backside attack can open the strained three-membered ring.", oxygen_ring=o)

    for pattern in _AROMATIC_DISPLACEMENT:
        for i, x in mol.GetSubstructMatches(pattern):
            add("electrophile", "activated aromatic carbon", i,
                "An ortho or para ring N or conjugated acceptor can stabilize nucleophilic addition.")
            add("leaving group", "aryl halide", x,
                "Loss of halide can restore aromaticity. This is not backside attack at sp3 carbon.",
                center=i)
    for i, x in mol.GetSubstructMatches(_DISPLACE):
        count, beta, crowded, tight = _displacement_site(atom(i))
        if count + atom(i).GetTotalNumHs(True) != 3:
            continue
        degree = ("methyl", "primary", "secondary", "tertiary")[count]
        if tight:
            clue = "Three-membered ring constrains inversion while the ring stays intact."
        elif count == 3:
            clue = "Three carbon neighbors block ordinary SN2 attack."
        elif atom(i).IsInRing():
            clue = "Ring geometry can restrict backside attack and anti elimination."
        elif crowded:
            clue = "Adjacent branching crowds the backside approach."
        else:
            clue = "Check space for backside attack opposite the leaving group."
        add("electrophile", degree + " sp3 carbon", i, clue, beta_h=bool(beta),
            beta_atoms=beta, adjacent_quaternary=crowded, inversion_constrained=tight)
        add("leaving group", "sulfonate" if atom(x).GetAtomicNum() == 8 else "halide",
            x, "This group can depart with the bonding electron pair.", center=i)
    return sorted(sites, key=lambda site: (site["atom"], site["role"], site["kind"]))


def _summarize(sites):
    """Highlight choices without inferring conditions, products or preferences."""
    def distinct(rows):
        return len({(s.get("resonance_center", s.get("symmetry", s["atom"])),
                     s.get("partner_symmetry")) for s in rows}) > 1

    targets = [s for s in sites if s["role"] == "electrophile"]
    donors = [s for s in sites if s["role"] == "nucleophile" and "partner" not in s]
    acids = [s for s in sites if s["role"] == "acidic proton"]
    notes = []
    if any("carbonyl" in s for s in targets):
        notes.append("Compare direct carbonyl attack (1,2) with attack at the beta carbon (1,4).")
    if distinct(s for s in targets if "carbonyl" not in s):
        kinds = ", ".join(sorted({s["kind"] for s in targets if "carbonyl" not in s}))
        notes.append(f"Compare attack at different electrophilic sites ({kinds}); the reagent matters.")
    if any(s.get("beta_h") for s in targets):
        notes.append("Compare substitution with elimination: check the base and the angle of the beta H.")
    if distinct(donors):
        notes.append("Several atoms can donate a pair. Check which are protonated or protected.")
    if distinct(s for s in sites if "partner" in s):
        notes.append("Compare addition at different carbon-carbon pi bonds and check reagent amounts.")
    if distinct(acids):
        notes.append("Compare proton loss at different sites: where can the negative charge spread?")
    if targets and acids:
        notes.append("A strongly basic nucleophile may remove a proton instead of attacking carbon.")
    if any("partner" in s for s in sites) and any("oxygen" in s for s in targets):
        notes.append("Check whether the reagent reacts with the carbon-carbon pi bond, the carbonyl or both.")
    return notes
