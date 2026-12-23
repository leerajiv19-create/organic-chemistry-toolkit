"""Representative structures for the lecture pathways without mapped playback.

These are selected structural snapshots, not atom-balanced reaction equations.
Spaces separate frames; dots keep simultaneous fragments in a single frame.
"""

_frames = {
    "CHMB41": {
        "2": {"10": "CC(=O)O.[OH-] CC(=O)[O-].O"},
        "5": {"34–39": "CC(C)=O.[OH3+] CC(C)=[OH+].O"},
        "6": {
            "16": "C=CC1(C)CCC1 C[CH+]C1(C)CCC1 CC1CCC[C+]1C CC1CCCC1(C)Br",
            "32–36": "C=CC CC1C[Hg+]1OC(C)=O CC([OH2+])C[Hg]OC(C)=O CC(O)C[Hg]OC(C)=O CC(O)C",
            "47–48": "O=C(O)/C=C/C(=O)O O=C(O)C[C@H](O)C(=O)O",
            "50–51": "C=C.CC(=O)OO C1CO1.CC(=O)O",
            "56–58": "C=CC.[H][H] CCC",
        },
        "7": {
            "16–18": "CC#C C[C+]=C CC(Br)=C C[C+](Br)C CC(Br)(Br)C",
            "20": "CC#CC C/C(Br)=C(Br)/C CC(Br)(Br)C(Br)(Br)C",
            "30–31": r"CC#CC C/C=C\C",
            "32–33": "CC#CC C[C-]=[C]C CC=[C]C CC=[C-]C C/C=C/C",
        },
        "9": {"118–120": "C=CC(Br)CC C=C[CH+]CC C=CC([OH2+])CC C=CC(O)CC | C=CC(Br)CC C=C[CH+]CC [CH2+]C=CCC [OH2+]CC=CCC OCC=CCC | CC=CC(Br)C CC=C[CH+]C C[CH+]C=CC C=CC=CC.C[OH2+]"},
        "10": {
            "13": "C[C@H](O)CC C[C@H]([OH+]S(=O)Cl)CC C[C@H](OS(=O)Cl)CC C[C@@H](Cl)CC.O=S=O",
            "30–32": "CCCCO CCCC[OH2+] CCC=C CC[CH+]C CC=CC",
            "33–36": "OC1CCCCC1 O=P(Cl)(Cl)OC1CCCCC1 C1=CCCCC1",
            "43–45": "CCOC(C)(C)C CC[OH+]C(C)(C)C CCO.C[C+](C)C CC(C)(C)I.CCO",
            "46–47": "CCCOC CCC[OH+]C CI.CCCO | CCOC CC[OH+]C CI.CCO CI.CC[OH2+] CI.CCI.O",
            "50–52": "CC1(C)CO1 CC1(C)C[OH+]1 CC(C)([OH2+])CO CC(C)(O)CO",
        },
    },
    "CHMB42": {
        "1": {
            "17": "C1C=CC=C1 [cH-]1cccc1",
            "34": "c1ccccc1.ClCl ClC1[CH+]C=CC=C1 Clc1ccccc1",
            "36–38, 43": "O=[N+]([O-])O O=[N+]([O-])[OH2+] O=[N+]=O.c1ccccc1 O=[N+]([O-])C1[CH+]C=CC=C1 O=[N+]([O-])c1ccccc1",
            "39–43": "c1ccccc1.O=S(=O)=O [O-]S(=O)(=O)C1[CH+]C=CC=C1 [O-]S(=O)(=O)c1ccccc1 OS(=O)(=O)c1ccccc1",
            "44–50": "CC(=O)Cl C[C+]=O.c1ccccc1 CC(=O)C1[CH+]C=CC=C1 CC(=O)c1ccccc1",
        },
        "2": {
            "43–44": "Nc1ccccc1.N#[O+] O=N[NH2+]c1ccccc1 O=NNc1ccccc1 ON=Nc1ccccc1 N#[N+]c1ccccc1 [c]1ccccc1.N#N Clc1ccccc1",
            "45–46": "N#[N+]c1ccccc1.[O-]c1ccccc1 [O-]C1=C[CH+]C(N=Nc2ccccc2)C=C1 [O-]c1ccc(N=Nc2ccccc2)cc1 Oc1ccc(N=Nc2ccccc2)cc1",
            "46": "O=C(O)c1cccc([N+](=O)[O-])c1 O=C(O)c1cccc(N=O)c1 O=C(O)c1cccc(NO)c1 O=C(O)c1cccc(N)c1 O=C(O)c1cccc(N=NO)c1 O=C(O)c1cccc([N+]#N)c1 O=C(O)c1cccc(O)c1",
        },
        "3": {
            "8–25": "CCCc1ccccc1 [CH2+]c1ccccc1.C[CH2]",
            "33–34": "CCBr CC[Br+] C[CH2+].[Br]",
            "35–36": "CCOC CC[O+]C C=[O+]C.[CH3]",
            "37": "CCO CC[OH+] [CH2+][CH2].O",
            "38–39": "CC(=O)C CC(=[O+])C CC#[O+].[CH3]",
            "40–41": "CC(=O)CCC CC(=[O+])CCC C=C(C)[OH+].C=C",
        },
        "5": {"42": "CCO.[2H][OH2+] CC[OH+][2H].O CCO[2H].[OH3+]"},
        "6": {
            "16–23": "O=C(Cl)c1ccccc1.CC(=O)[O-] CC(=O)OC(Cl)([O-])c1ccccc1 CC(=O)OC(=O)c1ccccc1",
            "29–30": "CC(=O)OC(C)=O.CCO CC([O-])([OH+]CC)OC(C)=O CC(=O)[OH+]CC.CC(=O)[O-] CC(=O)OCC.CC(=O)O",
            "31–32": "CC(=O)OCC.N CC([O-])([NH3+])OCC CC([O-])(N)[OH+]CC CC(N)=O.CCO",
            "39–41": "CC(=O)O.CCN CC(=O)[O-].CC[NH3+] CC(O)(O)NCC CC([O-])([OH2+])NCC CC(=O)NCC.O",
            "44–45": "CCC#N CCC#[NH+] CCC(=N)[OH2+] CCC(O)=N CCC(=[NH2+])O CCC(N)=O CCC(O)(O)[NH3+] CCC(=O)O.[NH4+]",
            "49–51": "CC(=O)O CC(=O)OS(=O)Cl CC(Cl)([O-])OS(=O)Cl CC(=O)Cl.O=S=O",
        },
        "7–8": {
            "21–23": "CCC(=O)Cl CCC(=O)CCC",
            "28": "OC1(C#N)CCCCC1 [O-]C1(C#N)CCCCC1 O=C1CCCCC1.[C-]#N",
            "32–34": "CCC(=O)O CCC(=O)[O-].[H][H] CCC=O CCC[O-] CCCO",
            "34–35": "CCC(=O)OC CCC([O-])OC CCC(O)OC CCC=O.CO",
            "42–43": "CC(C)=O.NO CC(C)(O)NO CC(C)([OH2+])NO CC(C)=[NH+]O CC(C)=NO",
            "45–47": "CC(C)=O.NN CC(C)(O)NN CC(C)=NN CC(C)=N[NH-] C[C-](C)N=N CC(C)N=N CC(C)N=[N-] C[CH-]C.N#N CCC",
            "48–49": "CC=O.CNC CC(O)N(C)C CC([OH2+])N(C)C CC=[N+](C)C CCN(C)C",
            "47": "CCC(=O)CC.CNC CCC(O)(N(C)C)CC CCC(=[N+](C)C)CC CC=C(N(C)C)CC",
            "49": "C=O.N1CCCC1 OCN1CCCC1 [OH2+]CN1CCCC1 C=[N+]1CCCC1 | CN[C@H](C)[C@@H](C)NC.C=O C=[N+](C)[C@H](C)[C@@H](C)NC CN1[C@H](C)[C@@H](C)[NH+](C)C1 CN1[C@H](C)[C@@H](C)N(C)C1",
            "50–53": "CC=O CC=[OH+] CC(O)[OH2+] CC(O)O",
            "61–64": "CC(C)=O.SCCS CC(C)(O)SCCS C[C+](C)SCCS CC1(C)SCCS1 CCC",
            "74–79": "C=CC(C)=O C=CC(C)(C)[O-] C=CC(C)(C)O | C=CC(C)=O CCC=C([O-])C CCCC(C)=O",
            "80": "C=CC(=O)OC C=CC(=[OH+])OC BrCC=C(O)OC BrCCC(=O)OC | CC=CC(=O)OC CC=CC([O-])(O)OC CC=CC(=O)O.C[O-] CC=CC(=O)[O-].CO",
            "83": "C=CC=O C=CC=[OH+] BrCC=CO BrCCC=O BrCCC(O)OCCO BrCC[CH+]OCCO BrCCC1OCCO1",
        },
        "9": {
            "6–16": "O=C1CCCCC1 [O-]C1=CCCCC1 OC1=CCCCC1",
            "17": "CC=O CC=[OH+] C=CO | CC=O C=C[O-] C=CO",
            "18–21": "CC(C)=O CC(C)=[OH+] C=C(O)C CC(=[OH+])CBr CC(=O)CBr",
            "23–25": "O=C1CCCCC1 [O-]C1=CCCCC1 O=C1[CH-]CCCC1 O=C1C(Br)CCCC1 [O-]C1=C(Br)CCCC1 O=C1C(Br)(Br)CCCC1 | CC(C)=O C=C(C)[O-] CC(=O)CBr CC([O-])=CBr CC(=O)C(Br)Br CC(=O)C(Br)(Br)Br CC(O)([O-])C(Br)(Br)Br CC(=O)O.[C-](Br)(Br)Br CC(=O)[O-].BrC(Br)Br",
            "28–30": "CCC(=O)O CCC(=O)Br CC=C(O)Br CC(Br)C(=O)Br CC(Br)C(O)(O)Br CC(Br)C(=O)O",
            "38–43": "CC(C)=O C=C(C)[O-].CCBr CC(=O)CCC",
            "44–46": "O=C1CCCCC1 C1CCC(N2CCCC2)=CC1 CCC1CCCCC1=[N+]1CCCC1 CCC1CCCCC1(O)N1CCCC1 CCC1CCCCC1=O",
            "47": "O=C1CCCCC1 C1CCC(N2CCCC2)=CC1 CC(Cl)([O-])C1CCCCC1=[N+]1CCCC1 CC(=O)C1CCCCC1=[N+]1CCCC1 CC(=O)C1CCCCC1=O",
            "49–51": "CC(=O)CC(C)=O CC(=O)[CH-]C(C)=O.C=CC(C)=O CC(=O)C(CC=C(C)[O-])C(C)=O CC(=O)C(CCC(C)=O)C(C)=O",
            "52–53": "CC(C)=O C=C(C)N(C)C.C=CC(C)=O CC(=[N+](C)C)CCC=C(C)[O-] CC(=[N+](C)C)CCCC(C)=O CC(=O)CCCC(C)=O",
            "63–64": "C=C(C)[O-].O=Cc1ccccc1 CC(=O)CC([O-])c1ccccc1 CC(=O)CC(O)c1ccccc1 CC(=O)C=Cc1ccccc1",
        },
        "10": {
            "3–7": "CC(=O)OCC C=C([O-])OCC.CC(=O)OCC CC([O-])(OCC)CC(=O)OCC CC(=O)CC(=O)OCC CC(=O)[CH-]C(=O)OCC CC(=O)CC(=O)OCC",
            "9–13": "C=C([O-])OCC.CCOC(=O)c1ccccc1 CCOC(=O)CC([O-])(OCC)c1ccccc1 CCOC(=O)CC(=O)c1ccccc1 CCOC(=O)[CH-]C(=O)c1ccccc1 CCOC(=O)CC(=O)c1ccccc1",
            "11": "O=C1CCCCC1.CCOC=O [O-]C1=CCCCC1 O=C1CCCCC1C([O-])OCC O=C1CCCCC1C=O O=C1CCCC[C-]1C=O O=C1CCCCC1C=O",
            "14–16": "CCOC(=O)CCCCC(=O)OCC CCOC(=O)[CH-]CCCC(=O)OCC CCOC(=O)C1CCCC1([O-])OCC CCOC(=O)C1CCCC1=O CCOC(=O)[C-]1CCCC1=O CCOC(=O)C1CCCC1=O",
            "21–28": "O=C1CCCCC1.C=CC(C)=O [O-]C1=CCCCC1 CC(=O)CCC1CCCCC1=O C=C([O-])CCC1CCCCC1=O O=C1CCC2CCCCC2(O)C1 O=C1CCC2CCCCC2=C1",
            "30–33": "CC(=O)CC(=O)O C=C(C)O.O=C=O CC(C)=O",
            "35–41": "CCOC(=O)CC(=O)OCC CCOC(=O)[CH-]C(=O)OCC.CBr CCOC(=O)C(C)C(=O)OCC OC(=O)C(C)C(=O)O CC=C(O)O.O=C=O CCC(=O)O",
            "43–47": "CC(=O)CC(=O)OCC CC(=O)[CH-]C(=O)OCC.CBr CC(=O)C(C)C(=O)OCC CC(=O)C(C)C(=O)O CC(O)=CC.O=C=O CC(=O)CC",
        },
        "11": {
            "10–14": "CCN.[OH3+] CC[NH3+].O",
            "15–18": "CN.CI C[NH2+]C CNC CN(C)C C[N+](C)(C)C",
            "19–21": "Nc1ccccc1 O=NNc1ccccc1 ON=Nc1ccccc1 N#[N+]c1ccccc1 Oc1ccccc1.N#N",
            "28–29": "C[N+](C)(C)Cc1ccccc1.[Cl-] C[N+](C)(C)Cc1ccccc1.[C-]#N.CCCCCCCCBr CCCCCCCCC#N.C[N+](C)(C)Cc1ccccc1.[Br-]",
            "32–35": "CCBr.[C-]#N CCC#N CCC=[N-] CCCN",
            "43–53": "c1cc[nH]c1 BrC1[CH+]C=CN1 BrC1=CC=C[NH]1",
            "56–62": "n1ccccc1 N1=C[CH]([N+](=O)[O-])[CH+]C=C1 O=[N+]([O-])c1cccnc1",
            "63–67": "Clc1ccccn1.CN ClC1([NH2+]C)C=CC=C[N-]1 CNC1(Cl)C=CC=C[N-]1 CNc1ccccn1",
            "68–69": "CCc1ccccn1 C[CH]c1ccccn1 CC(Br)c1ccccn1",
            "70": "Nc1ccccn1 N#[N+]c1ccccn1 Oc1ccccn1 O=c1cccc[nH]1",
        },
    },
}


def _lecture_grid(molecules, labels, *, overall=False, start=1):
    """Keep each arrow and both endpoints on one line, repeating the join at wraps."""
    from io import BytesIO
    from PIL import Image, ImageDraw, ImageFont
    from matplotlib.font_manager import findfont
    from rdkit.Chem.Draw import rdMolDraw2D
    from rdkit.Chem import rdDepictor
    from rdkit import Chem
    from ._charge_marks import _charge_labels, _charged_image
    from ._reaction_focus import _draw

    if not labels or len(labels) != len(molecules) - 1:
        raise ValueError("Each pair of lecture structures needs a transition label.")
    cols = min(3, len(molecules))
    width, height = (410, 260) if cols == 2 else (318, 224)
    gap = 264 if cols == 2 else 212
    rows = (len(labels) + 1) // 2
    grid = Image.new("RGB", (cols * width + (cols-1) * gap, rows * height), "white")
    draw = ImageDraw.Draw(grid)
    face = findfont("DejaVu Sans:bold")
    ink = "#183952"
    cells = []
    previous = None
    for j, source in enumerate(molecules):
        mol = Chem.Mol(source)
        if j and labels[j-1] == "resonance":
            # These paired structures use the same atom order. Bond orders
            # and charges change, but nuclei must remain in the same places.
            mol.RemoveAllConformers()
            mol.AddConformer(Chem.Conformer(previous.GetConformer()))
        elif j < len(labels) and labels[j] == "resonance":
            rdDepictor.Compute2DCoords(mol)
        previous = mol
        drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
        options = drawer.drawOptions()
        options.padding = .09
        options.maxFontSize = 24
        options.legendFontSize = 17
        _charge_labels(mol, options)
        legend = ("Starting material" if not j else "Product(s)") if overall else f"Structure {start+j}"
        _draw(drawer, mol, legend)
        cells.append(_charged_image(drawer, mol, 11))
    for row in range(rows):
        top = row * height
        y = top + height // 2 - 8
        if row:
            draw.line((12, top, grid.width-12, top), fill="#d9e3ea", width=2)
        for col, label in enumerate(labels[2*row:2*row+2]):
            j = 2*row + col
            x = col * (width + gap)
            if not col:
                grid.paste(cells[j], (x, top))
            grid.paste(cells[j+1], (x+width+gap, top))
            left, right = x+width+5, x+width+gap-5
            center = (left + right)//2
            for size in range(22, 11, -1):
                font = ImageFont.truetype(face, size)
                if max(font.getlength(line) for line in label.splitlines()) <= gap-6:
                    break
            draw.multiline_text((center, y-16), label, font=font, fill=ink,
                                anchor="md", align="center", spacing=5)
            draw.line((left, y, right-12, y), fill=ink, width=4)
            draw.polygon([(right, y), (right-22, y-9), (right-17, y), (right-22, y+9)], fill=ink)
            if label == "resonance":
                draw.polygon([(left, y), (left+22, y-9), (left+22, y+9)], fill=ink)
    data = BytesIO()
    grid.save(data, format="PNG")
    return data.getvalue()


def _reaction_images(w, course, unit, pages):
    """Use the reacting substrate, not a reagent activation frame, on the left."""
    from ._lecture_arrows import _overall
    from ._lecture_focus import _sites

    branches = _frames[course][unit][pages].split("|")
    conditions = _overall[course][unit][pages].split("|")
    for branch, label, sites in zip(branches, conditions, _sites(course, unit, pages), strict=True):
        frames = branch.split()
        source = frames[0].split(".")[0]
        start = sites[0]
        if course == "CHMB42":
            if unit == "1" and pages in ("36–38, 43", "44–50"):
                source = "c1ccccc1"
                start = "0-1"
            elif unit == "11" and pages == "28–29":
                source = "CCCCCCCCBr"
                start = "7-8"
        yield _reaction_image(w, source, frames[-1], label, focus=(start, sites[-1]))


def _reaction_image(w, source, product, label, *, path=None, focus=None):
    from rdkit import Chem
    from ._reaction_focus import _net_focus

    molecules = [Chem.MolFromSmiles(source), Chem.MolFromSmiles(product)]
    if path is not None:
        _net_focus(molecules, path)
    elif focus:
        from ._lecture_focus import _annotate
        _annotate(molecules[0], focus[0], first_fragment=True)
        _annotate(molecules[1], focus[1])
    data = _lecture_grid(molecules, [label], overall=True)
    image = w.Image(value=data, format="png", layout=w.Layout(max_width="100%"))
    image.add_class("octk-lecture-reaction")
    return image


def _illustration(w, course, unit, pages):
    from rdkit import Chem
    from ._lecture_arrows import _labels
    from ._lecture_focus import _annotate, _sites

    items = [w.HTML("Follow the numbered structures from left to right. Each row resumes at the "
                    "previous endpoint. Labels show reagents, conditions or individual changes. "
                    "Selected snapshots omit spectators and are not a verified arrow replay.")]
    branches = _frames[course][unit][pages].split("|")
    arrows = _labels[course][unit][pages].split("|")
    for i, (branch, labels, sites) in enumerate(zip(branches, arrows, _sites(course, unit, pages), strict=True)):
        if i:
            items.append(w.HTML("<b>Comparison · separate sequence</b>"))
        frames = branch.split()
        molecules = [Chem.MolFromSmiles(s) for s in frames]
        for mol, site in zip(molecules, sites, strict=True):
            _annotate(mol, site)
        grid = _lecture_grid(molecules, labels.split(";"))
        items.append(w.Image(value=grid, format="png", layout=w.Layout(max_width="100%")))
    return w.VBox(items)
