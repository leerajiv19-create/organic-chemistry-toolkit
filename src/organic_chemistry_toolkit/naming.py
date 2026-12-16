"""Exact structure naming for the drawing workspace."""

from functools import lru_cache

import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .planning import _syn_key


@lru_cache(maxsize=1)
def _names():
    """Index simple homologous series once, retaining explicit stereochemistry."""
    names = {}

    def add(smiles, name, common=None):
        mol = Chem.MolFromSmiles(smiles)
        names[_syn_key(mol)] = (name, common)

    roots = ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"]
    for n, root in enumerate(roots, 1):
        chain = "C" * n
        add(chain, root + "ane")
        add(chain + "=O", root + "anal")
        add(chain + "(=O)O", root + "anoic acid")
        add(chain + "(=O)N", root + "anamide")
        if n >= 2:
            add(chain + "#N", root + "anenitrile")
            add("O=C(O)" + chain[2:] + "C(=O)O", root + "anedioic acid")
            add(chain + "c1ccccc1", root + "ylbenzene")
        if n >= 3:
            ring = "C1" + chain[1:] + "1"
            add(ring, "cyclo" + root + "ane")
            add(ring + "O", "cyclo" + root + "anol")
            add(ring + "=O", "cyclo" + root + "anone")
            add("O" + chain + "O", f"{root}ane-1,{n}-diol")
            add("N" + chain + "N", f"{root}ane-1,{n}-diamine")
        if n >= 4:
            for pos in range(2, (n + 1) // 2 + 1):
                add(chain[:pos] + "(C)" + chain[pos:], f"{pos}-methyl{root}ane")
                add(chain[:pos] + "(C)(C)" + chain[pos:], f"{pos},{pos}-dimethyl{root}ane")
        for m, alkyl in enumerate(roots[:min(n, 4)], 1):
            add("C" * m + "O" + chain, ("" if n < 3 else "1-") + alkyl + "oxy" + root + "ane")
        for m, alkyl in enumerate(roots[:5], 1):
            add(chain + "(=O)O" + "C" * m, alkyl + " " + root + "anoate")
        for pos in range(1, (n + 1) // 2 + 1):
            left, right = chain[:pos-1], chain[pos:]
            loc = f"-{pos}-" if n > 2 else ""
            if pos > 1:
                add(left + "C(=O)" + right, root + "an" + loc + "one")
            for group, label in [("O", "ol"), ("N", "amine"), ("F", "fluoro"),
                                 ("Cl", "chloro"), ("Br", "bromo"), ("I", "iodo")]:
                name = (root + "an" + loc + label if group in ("O", "N")
                        else (f"{pos}-" if n > 2 else "") + label + root + "ane")
                add(left + f"C({group})" + right, name)
                if left and left != right:
                    for tag in ("@", "@@"):
                        s = left + f"[C{tag}H]({group})" + right
                        _, cip = Chem.FindMolChiralCenters(Chem.MolFromSmiles(s))[0]
                        add(s, f"({pos}{cip})-{name}")
        for pos in range(1, n // 2 + 1):
            left, right = chain[:pos-1], chain[pos+1:]
            prefix = root + (f"-{pos}-" if n > 3 else "")
            add(left + "C=C" + right, prefix + "ene")
            add(left + "C#C" + right, prefix + "yne")
            if left:
                for slash, geom in [("/", "E"), ("\\", "Z")]:
                    add(left + "/C=C" + slash + right, f"({pos}{geom})-{prefix}ene")
    for suffix, parent in (("O", "phenol"), ("N", "aniline"), ("C=O", "benzaldehyde"),
                           ("C(=O)O", "benzoic acid"), ("C", "methylbenzene")):
        for group, prefix in (("Cl", "chloro"), ("Br", "bromo"), ("F", "fluoro"),
                              ("[N+](=O)[O-]", "nitro"), ("C", "methyl")):
            for loc in (2, 3, 4):
                ring = f"c1({suffix})" + "c" * (loc - 1) + f"({group})" + "c" * (6 - loc) + "1"
                name = f"{loc}-{prefix}{parent}"
                if suffix == "C":
                    name = (f"1,{loc}-dimethylbenzene" if group == "C"
                            else f"1-{prefix}-{loc}-methylbenzene" if prefix < "methyl"
                            else f"1-methyl-{loc}-{prefix}benzene")
                add(ring, name)
    for smiles, name, common in [
        ("ClCCl", "dichloromethane", "methylene chloride"),
        ("ClC(Cl)Cl", "trichloromethane", "chloroform"),
        ("CS(C)=O", "methylsulfinylmethane", "dimethyl sulfoxide"),
        ("CCN(CC)CC", "N,N-diethylethanamine", "triethylamine"),
        ("CC(C)(C)OC", "2-methoxy-2-methylpropane", "MTBE"),
        ("CC(C)CO", "2-methylpropan-1-ol", "isobutanol"),
        ("C1CCOC1", "oxolane", "tetrahydrofuran"),
        ("CC(C)(C)C", "2,2-dimethylpropane", "neopentane"),
        ("CC(=O)O", "ethanoic acid", "acetic acid"),
        ("CC(C)=O", "propan-2-one", "acetone"),
        ("CCOC(C)=O", "ethyl ethanoate", "ethyl acetate"),
        ("CC(C)O", "propan-2-ol", "isopropanol"),
        ("CC(C)C", "2-methylpropane", "isobutane"),
        ("CC(C)(C)O", "2-methylpropan-2-ol", "tert-butanol"),
        ("OCCO", "ethane-1,2-diol", "ethylene glycol"),
        ("CCOCC", "ethoxyethane", "diethyl ether"),
        ("O1CCOCC1", "1,4-dioxane", None),
        ("c1ccccc1", "benzene", None),
        ("n1ccccc1", "pyridine", None),
        ("c1ccsc1", "thiophene", None),
        ("c1ccoc1", "furan", None),
        ("c1cc[nH]c1", "1H-pyrrole", "pyrrole"),
        ("Fc1ccccc1", "fluorobenzene", None),
        ("Clc1ccccc1", "chlorobenzene", None),
        ("Brc1ccccc1", "bromobenzene", None),
        ("Ic1ccccc1", "iodobenzene", None),
        ("O=[N+]([O-])c1ccccc1", "nitrobenzene", None),
        ("Cc1ccccc1", "methylbenzene", "toluene"),
        ("Oc1ccccc1", "phenol", None),
        ("Nc1ccccc1", "aniline", None),
        ("O=Cc1ccccc1", "benzaldehyde", None),
        ("O=C(O)c1ccccc1", "benzoic acid", None),
        ("CC(=O)Oc1ccccc1C(=O)O", "2-(acetyloxy)benzoic acid", "aspirin"),
    ]:
        add(smiles, name, common)
    return names


def _structure_mol(structure):
    if isinstance(structure, Chem.Mol):
        mol = Chem.Mol(structure)
    elif isinstance(structure, str) and "M  END" in structure:
        mol = Chem.MolFromMolBlock(structure)
    elif isinstance(structure, str) and len(structure.split()) == 1:
        mol = Chem.MolFromSmiles(structure.strip())
    else:
        mol = None
    if not mol or not mol.GetNumAtoms() or any(not a.GetAtomicNum() or a.HasQuery() for a in mol.GetAtoms()):
        raise ValueError("Draw a complete molecule or enter valid SMILES or a Molfile.")
    if mol.GetStereoGroups():
        raise ValueError("Enhanced stereo groups are not supported for naming.")
    return Chem.RemoveHs(mol)


def structure_name(structure, *, online=False):
    """Identify a drawing from SMILES, Molfile text or an RDKit molecule.

    Use online=True to query PubChem by InChIKey for structures outside the
    offline library. Accept only an exact isomeric structure match. A missing
    name is returned as None. The PubChem title may be a common name.
    """
    if not isinstance(online, bool):
        raise TypeError("online must be True or False.")
    mol = _structure_mol(structure)
    smiles = _syn_key(mol)
    name, title = _names().get(smiles, (None, None))
    result = {
        "name": name, "title": title, "smiles": smiles,
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molar_mass": round(Descriptors.MolWt(mol), 3),
        "source": "offline" if name else None, "cid": None,
        "status": "matched" if name else "outside offline library",
    }
    if name or not online:
        return result
    key = Chem.MolToInchiKey(mol)
    if not key:
        return {**result, "status": "no InChIKey available"}
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{key}/property/IUPACName,Title,SMILES/JSON"
    try:
        response = requests.get(url, timeout=8)
        if response.status_code == 404:
            return {**result, "status": "no PubChem record"}
        response.raise_for_status()
        for record in response.json()["PropertyTable"]["Properties"]:
            candidate = Chem.MolFromSmiles(record.get("SMILES") or "")
            if candidate and _syn_key(candidate) == smiles and record.get("IUPACName"):
                return {**result, "name": record["IUPACName"], "title": record.get("Title"),
                        "cid": record.get("CID"), "source": "PubChem", "status": "matched"}
    except (requests.RequestException, ValueError, TypeError, KeyError):
        return {**result, "status": "PubChem unavailable"}
    return {**result, "status": "no exact named structure in PubChem"}
