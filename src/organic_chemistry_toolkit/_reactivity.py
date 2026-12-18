"""Local features, reagent roles and compatibility before product enumeration."""

from rdkit import Chem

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
_protic = {"water", "h2o", "aqueous", "meoh", "methanol", "etoh", "ethanol",
           "ch3oh", "ch3ch2oh", "iproh", "isopropanol", "tbuoh", "tertbutanol", "hoac", "aceticacid"}
_electrophiles = {"aldehyde", "ketone", "ester", "acid halide", "nitrile", "strained epoxide"}


def _multiple_acceptors(features):
    return sum(len(features[0].get(key, ())) for key in _electrophiles) > 1


def _features(mol):
    features = {}
    for name, query in _queries.items():
        matches = mol.GetSubstructMatches(query)
        if matches:
            features[name] = [list(match) for match in matches]
    return features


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
        if medium in _protic:
            blocks.append("Protic solvent would quench the carbon donor before addition. "
                          "Enter the reaction solvent separately from the workup.")
        if medium in {"acetone", "dmf", "mecn", "acetonitrile", "ethylacetate", "etoac"}:
            blocks.append("The solvent is itself an electrophile for this carbon donor.")
        if _multiple_acceptors(features):
            cautions.append("Several electrophiles can consume the reagent. Protection or selective activation "
                            "may be needed; an isolated site match cannot establish selectivity.")
        if "acetal or ketal" in labels:
            cautions.append("Acetals generally mask carbonyls under basic conditions. "
                            "A separate acid workup may remove the mask.")
    if key in {"LiAlH4", "DIBAL-H", "NaNH2", "NaCCH"} and medium in _protic:
        blocks.append("Proton transfer consumes this reagent. Do not enter the later aqueous workup as solvent.")
    if key in {"NaOH", "NaOMe", "NaOEt", "NaOPr", "KOtBu", "NaOtBu"} and "acid" in labels:
        blocks.append("Free carboxylic acid consumes base. The amount remaining is unspecified.")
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
    if medium in _protic:
        traits.append("protic medium")
    elif medium in {"acetone", "dmso", "dmf", "acetonitrile", "mecn"}:
        traits.append("polar aprotic medium")
    return list(dict.fromkeys(traits))


def _compare_sites(mol, key, rows, notes):
    """Compare like pathways before formula filtering; return whether to withhold ranking."""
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
