"""Read selected printed electron moves, independently of reagent predictions."""
import re

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from scipy import ndimage

from ._drawing_reader import _arrows


def _replay(move, structures):
    """Apply the indicated electron pairs. Do not infer selectivity from a drawing."""
    if len(structures) != 2 or any(not s or "." in s or any(c.isspace() for c in s) for s in structures):
        raise ValueError("Enter two structures: oxygen donor; acceptor.")
    donor, acceptor = map(Chem.MolFromSmiles, structures)
    if donor is None or acceptor is None or Chem.MolToSmiles(donor) not in {"[OH-]", "C[O-]", "CC[O-]"}:
        raise ValueError("Use hydroxide, methoxide or ethoxide as the oxygen donor.")
    before = Chem.CombineMols(donor, acceptor)
    mol = Chem.RWMol(before)
    offset = donor.GetNumAtoms()
    oxygen = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 8)
    oxygen.SetFormalCharge(0)
    if move == "addition":
        if Chem.MolToSmiles(acceptor) not in {"CB(C)C", "CCB(CC)CC"}:
            raise ValueError("Use trimethylborane or triethylborane for this Lewis addition.")
        boron = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 5)
        mol.AddBond(oxygen.GetIdx(), boron.GetIdx(), Chem.BondType.SINGLE)
        boron.SetFormalCharge(-1)
        arrows = ["Donate one oxygen lone pair to the empty orbital on boron, forming an O–B bond."]
        reason = "Oxygen becomes neutral. Boron now has four bonds and formal charge −1."
    elif move == "elimination":
        if Chem.MolToSmiles(acceptor) not in {"CC(C)Br", "CC(C)Cl", "CC(C)I"}:
            raise ValueError("Use a 2-halopropane (Cl, Br or I) with equivalent methyl ends.")
        beta, alpha, halide = (i+offset for i in acceptor.GetSubstructMatch(
            Chem.MolFromSmarts("[CH3]-[CH]-[Cl,Br,I]")))
        for i, count in ((beta, 2), (oxygen.GetIdx(), oxygen.GetTotalNumHs()+1)):
            atom = mol.GetAtomWithIdx(i)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(count)
        mol.GetBondBetweenAtoms(beta, alpha).SetBondType(Chem.BondType.DOUBLE)
        mol.RemoveBond(alpha, halide)
        leaving = mol.GetAtomWithIdx(halide)
        leaving.SetFormalCharge(-1)
        arrows = ["An oxygen lone pair forms a bond to the indicated beta hydrogen.",
                  "The C–H pair forms the C=C pi bond.",
                  f"The C–{leaving.GetSymbol()} pair leaves with the halide."]
        reason = ("All three moves occur together (E2). Rotate to place H and the leaving group anti. "
                  "The arrows specify this pathway; they do not establish which reaction dominates.")
    else:
        raise ValueError("Use Move: addition or Move: elimination.")
    Chem.SanitizeMol(mol)
    if (CalcMolFormula(before, separateIsotopes=True) != CalcMolFormula(mol, separateIsotopes=True)
            or Chem.GetFormalCharge(before) != Chem.GetFormalCharge(mol)):
        raise ValueError("The proposed moves do not conserve atoms and charge.")
    products = Chem.MolToSmiles(mol).split(".")
    report = dict(task="arrows", move=move, structures=structures, products=products,
                  arrows=arrows, charge=Chem.GetFormalCharge(mol))
    drawings = [(s, "Reactant") for s in structures] + [(s, "Product") for s in products]
    return report, "\n".join([*arrows, reason, "Products: " + " + ".join(products)]), drawings


def _arc(ink, start, end, baseline, unit):
    """Require an arch from the left site and a filled, tapering right head."""
    if end-start < .7*unit or start < unit or baseline < 4*unit:
        return False
    left = int(start-.55*unit)
    top = int(baseline-3.5*unit)
    area = ink[top:int(baseline), left:int(end+.55*unit)]
    labels, count = ndimage.label(area, np.ones((3, 3)))
    if count > 100:
        return False
    for index, (y, x) in enumerate(ndimage.find_objects(labels), 1):
        if (abs(left+x.start-start) > .5*unit or abs(left+x.stop-end) > .52*unit
                or y.stop-y.start < unit or x.stop-x.start < .8*unit):
            continue
        shape = labels[y, x] == index
        width = shape.shape[1]
        depth = max(3, round(.45*unit))
        if not shape[depth:, :width//4].any() or not shape[depth:, -width//4:].any():
            continue
        # Exclude the horizontal bond occasionally touching the tip.
        head = shape[:, -max(5, round(.55*unit)):].sum(1)
        peak = head.argmax()
        if (peak >= depth and head[peak] >= .25*unit
                and (head[peak:] >= .19*unit).sum() >= .23*unit
                and (head[peak+1:] <= .13*unit).any()):
            return True
    return False


def _curved_rows(image):
    """Only accept a complete label layout, explicit negative sign and matching arcs."""
    spans = image.info.get("reaction_spans")
    if not spans:
        return
    ink = np.asarray(image.convert("L")) < 155
    for y, x in _arrows(ink):
        mid = (y.start+y.stop)//2
        if mid < 100 or mid+90 > image.height or ink[mid-75:mid+85, x.stop:].any():
            continue
        row = sorted((a, b, c, d, s) for a, b, c, d, s in spans
                     if c <= x.start and abs((b+d)/2-mid) < 18)
        if not row:
            continue
        text = "".join(s for *_, s in row)
        unit = max(d-b for a, b, c, d, s in row if s)
        if not 16 <= unit <= 34:
            continue
        match = re.fullmatch(r"(HO|CH3O|CH3CH2O)(?:[-−])?(\+B\(CH3\)3|HCH2CH(Br|Cl|I))", text)
        if not match:
            continue
        donor = {"HO": "[OH-]", "CH3O": "C[O-]", "CH3CH2O": "CC[O-]"}[match[1]]
        pos = next((i for i, item in enumerate(row) if item[-1].endswith("O")), None)
        if pos is None:
            continue
        right = row[pos][2]
        # A minus must be printed adjacent to O, not inferred from the expected product.
        signs = ink[int(row[pos][1]-.55*unit):int(row[pos][1]), int(right-.3*unit):int(right+unit)]
        if not any(.3*unit <= u.stop-u.start < .85*unit and v.stop-v.start <= .14*unit
                   for v, u in ndimage.find_objects(ndimage.label(signs)[0])):
            continue
        branch = sorted((a, b, s) for a, b, c, d, s in spans
                        if c <= x.start and 18 <= (b+d)/2-mid < 86)
        if match[3]:
            groups = row[pos+1:]
            if [s for *_, s in groups] != ["H", "CH", "2", "CH", match[3]]:
                continue
            hydrogen, beta, sub, alpha, halide = groups
            if "".join(s for _, _, s in branch) != "CH3" or abs(branch[0][0]-alpha[0]) > .5*unit:
                continue
            bonds = [(hydrogen[2], beta[0]), (sub[2], alpha[0]), (alpha[2], halide[0])]
            if not all(b-a > max(11, .5*unit) and ink[mid-6:mid+4, int(a)+5:int(b)-5].mean(1).max() > .85
                       for a, b in bonds):
                continue
            if branch[0][1]-alpha[3] < unit or not ink[
                    int(alpha[3])+8:int(branch[0][1])-7, int(alpha[0]):int(alpha[2])].all(0).any():
                continue
            links = [(right-.35*unit, hydrogen[0]+.3*unit),
                     ((bonds[0][0]+bonds[0][1])/2, sum(bonds[1])/2),
                     (sum(bonds[2])/2, halide[0]+.35*unit)]
            move, acceptor = "elimination", f"CC({match[3]})C"
        else:
            if branch or len(row) <= pos+2 or row[pos+1][-1] != "+":
                continue
            links = [(right-.6*unit, row[pos+2][0]+.3*unit)]
            move, acceptor = "addition", "CB(C)C"
        if all(_arc(ink, a, b, mid-4, unit) for a, b in links):
            yield (image.crop((0, mid-98, x.stop+8, mid+90)),
                   f"Task: arrows\nMove: {move}\nStructures: {donor}; {acceptor}")
