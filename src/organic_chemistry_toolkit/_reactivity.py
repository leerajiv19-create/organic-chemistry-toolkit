"""Local features, reagent roles and compatibility before product enumeration."""

from functools import lru_cache
from rdkit import Chem
from ._medium import _medium

_ARYL_X = Chem.MolFromSmarts("c-[F,Cl,Br]")
_AROYL = Chem.MolFromSmarts("c-C(=O)")
_TERMINAL_VINYL = Chem.MolFromSmarts("[CH2]=[CH]-[CX4]")
_TERMINAL_DIALKYL = Chem.MolFromSmarts("[CH2]=[C](-[CX4])-[CX4]")


def _remote_fluoride(m, center, atom):
    """A saturated C–F site at least three bonds from the reacting carbon."""
    if atom.GetAtomicNum() != 9 or atom.GetDegree() != 1:
        return False
    carbon = atom.GetNeighbors()[0]
    return (carbon.GetAtomicNum() == 6 and carbon.GetHybridization() == Chem.HybridizationType.SP3
            and carbon.GetIdx() != center and len(Chem.GetShortestPath(m, center, carbon.GetIdx())) >= 4)


def _remote_spectators(m, center, excluded=()):
    """Screen neutral ethers, aryl halides and remote saturated C–F bonds."""
    for a in m.GetAtoms():
        if a.GetFormalCharge() or a.GetNumRadicalElectrons():
            return False
        if a.GetAtomicNum() == 6 or a.GetIdx() in excluded:
            continue
        if a.GetAtomicNum() == 8 and a.GetDegree() == 2 and not a.IsInRing() and all(
                n.GetAtomicNum() == 6 for n in a.GetNeighbors()):
            continue
        if a.GetAtomicNum() in (9, 17) and a.GetDegree() == 1:
            neighbor = a.GetNeighbors()[0]
            if neighbor.GetIsAromatic() or _remote_fluoride(m, center, a):
                continue
        return False
    return True


def _isolated_terminal_alkene(m, *, dialkyl=False):
    """One unactivated terminal alkene without a competing unsaturated or protic site."""
    site = m.GetSubstructMatch(_TERMINAL_VINYL)
    if not site and dialkyl:
        site = m.GetSubstructMatch(_TERMINAL_DIALKYL)
    return (len(Chem.GetMolFrags(m)) == 1 and bool(site)
            and sum(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE
                    for b in m.GetBonds()) == 1
            and _remote_spectators(m, site[1]))


def _acyl_spectators(mol):
    """Halogen indices for otherwise simple acyl substrates screened by the caller."""
    sites = mol.GetSubstructMatches(_ARYL_X)
    # Do not assume aromatic substitution is negligible on polyfluorinated
    # rings or in the presence of a directly attached carbonyl.
    if not sites or len(sites) > 2 or mol.HasSubstructMatch(_AROYL):
        return set()
    return {x for _, x in sites}


_patterns = {
    "alkoxide donor": "[O-]-[CX4]",
    "thiolate donor": "[S-]-[CX4]",
    "alkyl electrophile": "[CX4]-[Cl,Br,I]",
    "crowded backside approach": "[CX4]([Cl,Br,I])-[CX4;H0]([#6])([#6])[#6]",
    "benzylic cation stabilization possible": "[C]=[C]-c",
    "conjugated diene": "[C]=[C]-[C]=[C]",
    "strained carbocycle": "[C;r3,r4]",
    "carbon donor": "[#6]-[Mg,Li]",
    "acid": "[CX3](=O)[OH]",
    "alcohol": "[CX4][OH]",
    "phenol": "c[OH]",
    "thiol": "[SH]",
    "amine or amide N–H": "[N,n;!H0]",
    "terminal alkyne": "[CH]#C",
    "acid halide": "[CX3](=O)[Cl,Br,F]",
    "ester": "[CX3](=O)O[#6]",
    "amide": "[CX3](=O)[N]",
    "aldehyde": "[$([CH](=O)[#6]),$([CH2]=O)](=O)",
    "ketone": "[#6][CX3](=O)[#6]",
    "nitrile": "[C]#N",
    "conjugated acceptor": "[C]=[C]-[C](=O)",
    "resonance-stabilized alpha site": "[C](=O)-[C;!H0]-[C](=O)",
    "allylic leaving group": "C=C-[CX4][Cl,Br,I]",
    "benzylic leaving group": "c-[CX4][Cl,Br,I]",
    "strained epoxide": "[O;r3]1CC1",
    "acetal or ketal": "[OX2;H0][CX4][OX2;H0]",
    "sulfonate": "[CX4]OS(=O)(=O)[#6]",
}
_queries = {name: Chem.MolFromSmarts(pattern) for name, pattern in _patterns.items()}
_acidic = {"acid", "phenol", "thiol", "alcohol", "amine or amide N–H", "terminal alkyne"}
_organometals = {"Grignard", "RLi", "Gilman", "Mg/ether"}
_electrophiles = {"aldehyde", "ketone", "ester", "acid halide", "nitrile", "strained epoxide"}


def _multiple_acceptors(features):
    return sum(len(features[0].get(key, ())) for key in _electrophiles) > 1


@lru_cache(maxsize=256)
def _feature_matches(graph: bytes) -> tuple:
    """Binary graph keys preserve input indices, unlike canonical SMILES."""
    mol = Chem.Mol(graph)
    return tuple((name, matches) for name, query in _queries.items()
                 if (matches := mol.GetSubstructMatches(query)))


def _features(mol):
    graph = mol.ToBinary(Chem.PropertyPickleOptions.NoConformers)
    return {name: [list(match) for match in matches] for name, matches in _feature_matches(graph)}


def _compatibility(key, medium, features):
    """Explicit exclusions vs competing possibilities. No yield or equivalents inferred."""
    blocks, cautions = [], []
    labels = set(features[0])
    if key in _organometals:
        for i, groups in enumerate(features, 1):
            risks = sorted(_acidic.intersection(groups))
            if risks:
                blocks.append(f"Input {i}: {', '.join(risks)} can consume the organometallic by proton "
                              "transfer. Protect the acidic site or specify a separate operation.")
        if medium in {"acetone", "dmf", "mecn", "acetonitrile", "ethylacetate", "etoac"}:
            blocks.append("The solvent is itself an electrophile for this carbon donor.")
        if _multiple_acceptors(features):
            cautions.append("Several electrophiles can consume the reagent. Protection or selective activation "
                            "may be needed; an isolated site match cannot establish selectivity.")
        if "acetal or ketal" in labels:
            cautions.append("Acetals generally mask carbonyls under basic conditions. "
                            "A separate acid workup may remove the mask.")
    if key in {"NaOH", "NaOMe", "NaOEt", "NaOPr", "KOtBu", "NaOtBu", "alkoxide or thiolate"}:
        if "acid" in labels:
            blocks.append("Free carboxylic acid consumes base. The amount remaining is unspecified.")
        if "acid halide" in labels:
            blocks.append("The nucleophile can attack the acyl halide. This alkyl substitution/elimination "
                          "model cannot assume the acyl halide survives. Check acyl substitution separately.")
    if key in {"NaBH4", "NaBH4 (excess)"} and "acid" in labels:
        cautions.append("Free carboxylic acid consumes hydride. Carbonyl reduction assumes enough "
                        "borohydride remains after proton transfer and an acidic workup restores COOH. "
                        "The acid itself is not a reduction target in this model.")
    if key in {"NaBH4", "NaBH4 (excess)"} and {"aldehyde", "ketone"} <= labels:
        cautions.append("Initial site selectivity does not guarantee selective isolation; excess can reduce both.")
    if key == "NaBH4" and labels & {"aldehyde", "ketone"} and labels & {"ester", "amide"}:
        cautions.append("Ordinary borohydride reduction targets the aldehyde or ketone; "
                        "resonance donation reduces the electrophilicity of the ester or amide.")
    if key in {"PCC", "PCC (excess)", "DMP"} and len(features[0].get("alcohol", [])) > 1:
        cautions.append("More than one alcohol is present. Compare single events with an explicit excess profile.")
    if key in {"HCl", "HBr", "H2O/H+", "H2SO4"} and "acetal or ketal" in labels:
        cautions.append("Acetals are acid-sensitive; aqueous acid can remove this protecting group.")
    return blocks, cautions


def _roles(key, family, medium):
    traits = [family]
    if family == "small base":
        traits += ["strong base", "potential backside nucleophile"]
    elif family == "bulky base":
        traits += ["strong base", "crowded nucleophile"]
    elif key in _organometals - {"Mg/ether"}:
        traits += ["carbon donor", "proton sensitive"]
    elif key in {"KH", "NaH"}:
        traits += ["strong base", "proton sensitive"]
    elif key in {"NaBH4", "NaBH4 (excess)", "LiAlH4", "DIBAL-H"}:
        traits += ["hydride donor", "reducing agent"]
    elif key in {"DMP", "PCC", "PCC (excess)", "Jones"}:
        traits.append("oxidizing agent")
    if _medium(medium).protic:
        traits.append("protic medium")
    elif medium in {"acetone", "dmso", "dmf", "acetonitrile", "mecn"}:
        traits.append("polar aprotic medium")
    return list(dict.fromkeys(traits))


def _compare_pi_sites(mol, key, rows, medium, temperature, notes):
    if not rows or medium or temperature is not None:
        return
    templates = {r["template"] for r in rows}
    if templates == {"aromatic nitration"}:
        from ._aromatic_preference import _aryl_ester_para
        para = _aryl_ester_para(mol)
        if para is not None and any(r["sites"][1][1] == para for r in rows):
            for r in rows:
                r["within"] = int(r["sites"][1][1] == para)
                if not r["within"]:
                    r["site_disadvantage"] = ("This site lacks the para resonance advantage of the "
                                              "oxygen-bound ring in the intact ester.")
            notes.append("For nitration of the intact ester, the oxygen attached directly to the "
                         "phenoxy ring can donate by resonance. Both ortho sites are blocked. "
                         "Prefer para there over the carbonyl-deactivated benzoyl ring.")
    if key != "HBr" or templates != {"alkene hydrohalogenation", "terminal alkyne hydrobromination"}:
        return
    if (any(a.GetAtomicNum() != 6 or a.GetIsAromatic() or a.GetFormalCharge()
            or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or len(Chem.GetMolFrags(mol)) != 1
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 2
            or mol.HasSubstructMatch(Chem.MolFromSmarts("C=C-C#C"))
            or any(len(r) < 5 for r in mol.GetRingInfo().AtomRings())):
        return
    alkene = mol.GetSubstructMatch(Chem.MolFromSmarts("[C;D3]=[CH,CH2]"))
    if not alkene or any(mol.GetRingInfo().NumAtomRings(i) > 1 for i in alkene):
        return
    for row in rows:
        row["priority"] = int(row["template"] == "alkene hydrohalogenation")
        if not row["priority"]:
            row["site_disadvantage"] = "Electrophilic attack at the alkyne develops vinyl cation character."
        elif row["sites"][1][1] != alkene[0]:
            row["site_disadvantage"] = "This orientation lacks the competing tertiary cation stabilization."
    notes.append("For one ionic HBr addition, prefer the isolated alkene: protonation can "
                 "generate a tertiary carbocation, whereas the terminal alkyne would develop "
                 "less favorable vinyl cation character. No peroxide or excess HBr assumed.")


def _compare_sites(mol, key, rows, notes):
    """Compare like pathways before formula filtering; return whether to withhold ranking."""
    if key in {"MeOH/H+", "EtOH/H+"} and len(rows) == 2:
        aldehyde, ketone = sorted(rows, key=lambda r: r["template"])
        if (aldehyde["template"].startswith("aldehyde di") and ketone["template"].startswith("ketone di")
                and mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2,CH3]-[CH]=O"))
                and sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) == 2
                and all(a.GetAtomicNum() in (6, 8) for a in mol.GetAtoms())
                and not mol.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
            aldehyde["selectivity"] = ("The accessible aldehyde is less shielded than the ketone. "
                                       "Initial alcohol addition can favor this site.")
            ketone["selectivity"] = "The ketone can also react during prolonged exposure to acidic alcohol."
            notes.append(aldehyde["selectivity"] + " Reversible addition and water removal do not "
                         "guarantee selective isolation of the monoacetal.")
            return True
    if key not in {"HBr", "HCl", "H2O/H+"} or not rows:
        return False
    if (any(r["template"] not in {"alkene hydration", "alkene hydrohalogenation", "HCl addition"}
            for r in rows) or len(mol.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) != 1):
        return False
    centers = {r["sites"][1][1] for r in rows}
    if len(centers) != 2:
        return False
    resonance = {i for i in centers if any(n.GetIsAromatic() and n.GetAtomicNum() == 6
                                          for n in mol.GetAtomWithIdx(i).GetNeighbors())}
    if len(resonance) != 1:
        return False
    benzyl = next(iter(resonance))
    other = next(iter(centers - resonance))
    conflict = mol.GetAtomWithIdx(other).GetDegree() > mol.GetAtomWithIdx(benzyl).GetDegree()
    if conflict:
        notes.append("Benzylic resonance and greater alkyl substitution favor opposite orientations. "
                     "The simple substitution rule cannot resolve this competition.")
    for row in rows:
        i = row["sites"][1][1]
        row["selectivity"] = (f"Positive charge at C[{i}] can delocalize into the aromatic ring."
                              if i == benzyl else f"C[{i}] lacks direct benzylic resonance stabilization.")
    return conflict
