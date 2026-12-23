"""Scoped reactions for interpreting undergraduate product questions."""

from rdkit import Chem

from ._ester_hydrolysis import _ESTER, _saponify
from ._exam_workups import _WORKUPS, _workup_rows

def _register(add):
    add("ketone dimethyl ketal formation",
        "[#6:2][C:1](=O)[#6:3]>>[*:2][C:1](OC)(OC)[*:3]",
        "Excess methanol and catalytic acid with water removal. Ketal formation is reversible.")
    add("LiAlH4 lactone reduction",
        "[#6:4][CX3:1](=[O:2])@[O;X2:3][CX4:5]>>([*:4][CH2:1][OH:2].[OH:3][*:5])",
        "Dry ether, then aqueous workup. The ester opens at the acyl–oxygen bond; "
        "further reduction of the aldehyde gives a diol.")
    add("terminal epoxide methoxide opening",
        "[CH2:1]1[CX4:2][O:3]1>>CO[CH2:1][C:2][OH:3]",
        "Methoxide attacks the terminal epoxide carbon from behind; protonate the alkoxide.")
    add("terminal epoxide Gilman opening",
        "[CH2:1]1[CX4:2][O:3]1.[CH2,CH3:4][Cu-][C]>>[C:4][CH2:1][C:2][OH:3]",
        "One alkyl group attacks the terminal epoxide carbon; assume aqueous workup.")
    add("aldehyde diethyl acetal formation",
        "[CH:1]([#6:2])=O>>[CH:1]([#6:2])(OCC)OCC",
        "Excess ethanol and acid; reversible addition, water loss and second alcohol capture.")
    add("ketone diethyl ketal formation",
        "[#6:2][C:1](=O)[#6:3]>>[*:2][C:1](OCC)(OCC)[*:3]",
        "Excess ethanol and catalytic acid with water removal. Ketal formation is reversible.")
    add("diethyl acetal hydrolysis",
        "[CX4;!$(C(O)(O)[!#6;!#1]):1]([#6:2])(O[CH2][CH3])O[CH2][CH3]>>[C:1]([#6:2])=O",
        "Aqueous acid; carbonyl fragment shown.")
    add("nitrile catalytic hydrogenation", "[#6:1][C:2]#[N:3]>>[#6:1][CH2:2][NH2:3]",
        "H2/Raney Ni; reduction through an imine. Further alkylation is possible.")
    add("dichlorocarbene cyclopropanation", "[CH;r6:1]=[CH;r6:2]>>[C:1]1[C:2]C1(Cl)Cl",
        "CHCl3, sodium tert-butoxide; syn addition of dichlorocarbene. Connectivity only.")
    add("alkoxide displacement of tosylate",
        "[CX4;H2,H3:1]OS(=O)(=O)c1[cH][cH]c([CH3])[cH][cH]1.[O-;X1:2][CX4;H2,H3:3]"
        ">>[C:1][O+0:2][C:3]",
        "The alkoxide oxygen attacks the alkyl carbon from behind as its C–O bond breaks. "
        "The original ester oxygen leaves with tosylate.")
    add("aryl Grignard protonation", "[c:1][Mg][Br,I]>>[cH:1]",
        "Water workup after Mg insertion in dry ether; replace C–Mg by C–H")
    add("dimethylammonium displacement", "[C@;X4;!H0;+0:1][Br,I]>>[C@@:1][NH+](C)C",
        "Dimethylamine, first substitution event before deprotonation; counterion omitted")
    for halogen in ("Cl", "Br"):
        add(f"cyclohexyl H{halogen} addition with hydride shift",
            "[CH;!R:1](=[CH2:2])[CH;R1:3]1[CH2:4][CH2:5][CH2:6][CH2:7][CH2:8]1"
            f">>[CH2:1]([CH3:2])[C;H0:3]1({halogen})[CH2:4][CH2:5][CH2:6][CH2:7][CH2:8]1",
            f"Polar H{halogen} addition to vinylcyclohexane; hydride migration before capture")
    add("five-membered thiolate closure",
        "[SH:1][CH2;!R:2][CH2;!R:3][CH,CH2:4][C@H:5]([Br,I])[#6:6]"
        ">>[S:1]1[CH2:2][CH2:3][*:4][C@@H:5]1[*:6]",
        "Ethoxide deprotonation then intramolecular SN2; inversion at the secondary halide")
    add("nitroaryl fluoride alkylamination",
        "[$(c1ccc([N+](=O)[O-])cc1),$(c1ccccc1[N+](=O)[O-]):1]F."
        "[NX3;+0;$([NH2]),$([NH]([CX4])[CX4]):2][CX4:3]>>[c:1][N:2][C:3]",
        "Primary or secondary alkylamine, base or excess amine; ortho/para nitro activation")
    add("nitroaryl chloride or bromide alkylamination",
        "[$(c1ccc([N+](=O)[O-])cc1),$(c1ccccc1[N+](=O)[O-]):1][Cl,Br]."
        "[NX3;+0;$([NH2]),$([NH]([CX4])[CX4]):2][CX4:3]>>[c:1][N:2][C:3]",
        "Primary or secondary alkylamine, base or excess amine; ortho/para nitro activation, heat may be needed")
    add("carboxylate O-methylation",
        "[#6:1][C:2](=[O:3])[OH:4]>>[#6:1][C:2](=[O:3])[O:4]C",
        "CH3I, K2CO3; carboxylate attacks methyl iodide by SN2")
    add("intramolecular aniline condensation",
        "[NH2;+0:1][c:2]1[c:3]([CH2:4][CH2:5][CH:6]=O)[c:7][c:8][c:9][c:10]1"
        ">>[N:1]2[c:2]1[c:3]([CH2:4][CH2:5][CH:6]=2)[c:7][c:8][c:9][c:10]1",
        "Catalytic acid, water removal; ortho aminoaryl propanal only")
    for size in (5, 6):
        chain = "-".join(f"[CX4;!R:{i}]" for i in range(6, size+3))
        product = "-".join(f"[*:{i}]" for i in range(6, size+3))
        add(f"{size}-membered anhydride closure",
            f"[OH:1][C:2](=[O:3])-{chain}-[C:4](=[O:5])[OH]"
            f">>[O:1]1[C:2](=[O:3])-{product}-[C:4]1=[O:5]",
            "P2O5 dehydration of a saturated, acyclic dicarboxylic acid")
    add("benzene alkylation by alkene",
        "[CH,CH2:1]=[C;H0:2]([#6:3])[#6:4].[cH:5]1[cH:6][cH:7][cH:8][cH:9][cH:10]1"
        ">>[C:1][C:2]([#6:3])([#6:4])[c:5]1[c:6][c:7][c:8][c:9][c:10]1",
        "Acid catalysis and excess benzene; attack at a tertiary carbocation")


_CYCLIC_HCL = {"HCl (cold)", "HCl/FeCl3", "HCl (kinetic)"}


def _profiles(add, partners):
    add("NaOH then HCl|NaOH then H3O+|NaOH/HCl", "acyl hydrolysis",
        "Hydroxide attacks the acyl group. Cleavage gives a carboxylate, then acid workup "
        "gives the carboxylic acid. Cyclic substrates open without splitting into two molecules.",
        "One ester or amide. Assumes sufficient heat and time, especially for amides. "
        "Neutral amine convention; actual protonation depends on final pH.",
        "O=C1CCCO1", "lactone hydrolysis", "lactam hydrolysis", "ester hydrolysis", "amide hydrolysis")
    add("H+ (cat)|catalytic acid", "lactonization",
        "The tethered alcohol attacks the activated acid carbonyl. Loss of water closes the ester ring.",
        "One gamma or delta hydroxy acid only. Reversible; assumes water removal.",
        "OCCCC(=O)O", "gamma lactonization", "delta lactonization")
    add("H2/Raney Ni", "nitrile hydrogenation",
        "Hydrogenation through an imine can give a primary amine.",
        "Simple saturated mononitriles only. Secondary amines can compete.",
        "CCC#N", "nitrile catalytic hydrogenation")
    add("CHCl3/NaOtBu", "carbene addition",
        "Deprotonation and chloride loss generate dichlorocarbene for concerted syn addition.",
        "Simple cyclohexenes only; cis fusion implied, stereochemistry not encoded.",
        "C1=CCCCC1", "dichlorocarbene cyclopropanation")
    add("alkoxide/OTs", "SN2",
        "A preformed alkoxide displaces tosylate in one step to form a Williamson ether.",
        "Use a straight-chain methyl or primary alkyl tosylate and a methyl or primary alkoxide "
        "anion without its counterion. Only the ether is listed; replay includes tosylate.",
        "CCOS(=O)(=O)c1ccc(C)cc1", "alkoxide displacement of tosylate")
    partners["alkoxide/OTs"] = "[O-]CCc1ccccc1"
    add("BD3|BD3/THF then H2O2/NaOH|BD3 in THF then alkaline peroxide", "deuteroboration–oxidation",
        "B and D add syn. Alkaline peroxide replaces B by OH with retention, so D and OH are syn.",
        "Dry THF then alkaline peroxide. Simple hydrocarbon monoalkenes, acyclic or one 5–7 membered "
        "ring; specify E/Z where applicable. Model the less substituted OH site; no face ranking.",
        "CC1=CCCCC1")
    add("Hg(OAc)2 then NaBH4|Hg(OAc)2/H2O/NaBH4|aqueous Hg(OAc)2 in THF then alkaline NaBH4",
        "oxymercuration–demercuration",
        "Water opens the mercurinium ion. NaBH4 replaces the mercury group with hydrogen.",
        "Aqueous THF then alkaline NaBH4. Simple hydrocarbon monoalkenes, acyclic or one 5–7 membered "
        "ring. Model the more substituted OH site; reduction need not preserve anti stereochemistry.",
        "C/C=C\\C")
    add("D2O|D₂O", "Grignard deuterolysis",
        "The carbon bonded to Mg takes D from heavy water, replacing C–Mg by C–D.",
        "Preformed methyl or primary saturated alkylmagnesium chloride, bromide or iodide only. "
        "Dry ether or THF before D2O; omit magnesium salts.",
        "CC(C)CC[Mg]Br")
    add("Mg then water", "Grignard formation then protonation",
        "Insert Mg into the aryl–halogen bond in dry ether. The polarized C–Mg bond makes carbon "
        "basic: it takes a proton from water at workup, replacing halogen with H. Water present "
        "during insertion would quench the Grignard reagent.",
        "One aryl Br or I on a simple alkylbenzene or benzene. No electrophile or acidic group.",
        "Cc1ccc(Br)cc1", "Grignard formation", "aryl Grignard protonation")
    add("dimethylamine", "nucleophile",
        "Neutral dimethylamine attacks from behind. The nitrogen now has four bonds and positive charge.",
        "First SN2 event only on simple acyclic alkyl bromides or iodides. Halide counterion omitted. "
        "A separate base step gives the neutral amine. Elimination and further alkylation can compete.",
        "CC[C@H](Br)C", "dimethylammonium displacement")
    add("Furan [4+2]", "Diels-Alder",
        "The two diene ends form bonds to the alkene in one concerted step. "
        "Furan's oxygen remains the one-atom bridge.",
        "Unsubstituted furan and a simple cyanoalkene with specified geometry. "
        "Keep both approaches; no endo/exo preference or conversion is assumed.",
        "c1ccoc1", "Diels-Alder")
    partners["Furan [4+2]"] = "C=CC#N"
    add("Diels-Alder|Diels–Alder", "Diels-Alder",
        "Concerted thermal [4+2] addition joins the diene ends to a two-carbon π bond.",
        "One diene with an alkene or, for terminal methylene dienes, a simple acyclic alkyne. Assumes s-cis access; "
        "formal possibilities only. No conversion, endo/exo or facial preference inferred.",
        "C=CC=C", "Diels-Alder")
    partners["Diels-Alder"] = "O=C1OC(=O)C=C1"
    add("HCl (kinetic)", "allylic capture",
        "Under irreversible conditions, nearby chloride can trap the allylic cation at the adjacent carbon.",
        "Simple cyclic dienes. Only a unique tertiary allylic site on an internally monoalkylated "
        "diene is preferred. No facial preference or yield is inferred.",
        "CC1=CCCC=C1", "HCl addition", "conjugated diene 1,4 HCl addition")
    for label in ("HCl (cold)", "HCl/FeCl3"):
        add(label, "allylic capture",
            "Protonate a diene terminus. Chloride can trap either end of the allylic cation.",
            "Simple cyclic conjugated dienes only. Both 1,2 and 1,4 pathways are shown; "
            "the conditions alone do not establish their ratio.",
            "CC1=CCCC=C1", "HCl addition", "conjugated diene 1,4 HCl addition")
    add("NaOH/H2O (excess)", "saponification",
        "Hydroxide cleaves each ester to an alcohol and a sodium carboxylate.",
        "Assumes complete hydrolysis, sufficient NaOH and no acid workup.",
        "CCOC(C)=O")
    add("NaOH/H2O then H3O+", "saponification",
        "Heat the ester with aqueous hydroxide, then acidify the carboxylate to give the acid.",
        "Assumes complete cleavage of simple esters with sufficient base, then sufficient acid. "
        "Spectator ions are omitted. Further reactions of the isolated acids are not modeled.",
        "CCOC(C)=O")
    add("Hg(OAc)2/H2O", "alkyne hydration",
        "Mercury(II) makes the alkyne more electrophilic toward water. Proton transfers and "
        "replacement of mercury by H yield an enol. Tautomerization puts the carbonyl at the "
        "carbon that received OH; equivalent alkyne ends give the same ketone.",
        "Aqueous hydration assumed. Internal regioisomers are not ranked.",
        "CCC#CCC", "internal alkyne hydration", "terminal alkyne hydration")
    add("CH3I/K2CO3", "carboxylate O-methylation",
        "Carbonate deprotonates the acid. Carboxylate displaces iodide at methyl carbon.",
        "Simple monocarboxylic acids only. Other nucleophiles can compete.",
        "CCC(=O)O", "carboxylate O-methylation")
    add("P2O5", "cyclic anhydride formation",
        "Phosphorus oxide promotes dehydration. An oxygen of one carboxyl group attacks the "
        "activated acyl carbon of the other. Collapse of the tetrahedral intermediate restores "
        "C=O and closes a five- or six-membered anhydride ring.",
        "Only saturated acyclic diacids with five- or six-membered closure.",
        "O=C(O)CCC(=O)O", "5-membered anhydride closure", "6-membered anhydride closure")
    add("alkylamine/SNAr", "nucleophilic aromatic substitution",
        "An ortho or para nitro group stabilizes the anionic addition intermediate; halide leaves.",
        "Primary or secondary alkylamine and activated aryl F, Cl or Br. Excess amine assumed; heat may be needed.",
        "Fc1ccc([N+](=O)[O-])cc1", "nitroaryl fluoride alkylamination",
        "nitroaryl chloride or bromide alkylamination")
    partners["alkylamine/SNAr"] = "CCN"
    add("H2SO4/benzene", "electrophilic aromatic substitution",
        "Benzene traps the tertiary carbocation; deprotonation restores aromaticity.",
        "Excess benzene, isolated monoalkene. No rearrangement or polyalkylation prediction.",
        "CC(C)=C", "benzene alkylation by alkene")
    partners["H2SO4/benzene"] = "c1ccccc1"
    add("H3O+ then TsOH", "acetal opening then imine closure",
        "Hydrolyze the dimethyl acetal, then remove water to form a cyclic imine.",
        "Requires an ortho aminoaryl propanal after hydrolysis. Separate stages.",
        "COC(OC)CCc1ccccc1N", "dimethyl acetal hydrolysis", "intramolecular aniline condensation")
    add("PBr3 then Mg then carbonyl", "alcohol to Grignard addition",
        "Convert a primary alcohol to a bromide, insert magnesium, then add to the carbonyl partner.",
        "Separate stages. Dry ether for Mg; acidic workup only after addition. Simple partners only.",
        "CCCO", "PBr3 alcohol substitution", "Grignard formation", "Grignard addition")
    partners["PBr3 then Mg then carbonyl"] = "CC=O"


def _in_scope(key, mol, partner):
    def count(pattern):
        return len(mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)))

    def simple(m, elements):
        return len(Chem.GetMolFrags(m)) == 1 and all(
            a.GetSymbol() in elements and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
            for a in m.GetAtoms())

    if key == "H2/Raney Ni":
        return (simple(mol, {"C", "N"}) and count("N") == count("[#6]C#N") == 1
                and all(b.GetBondType() == Chem.BondType.SINGLE or b.GetBondType() == Chem.BondType.TRIPLE
                        and 7 in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum())
                        for b in mol.GetBonds()))
    if key == "NaOH then HCl":
        return (simple(mol, {"C", "N", "O"}) and count("C=O") == 1
                and count("[#6]C(=O)[O,N]") == 1 and count("[N,O]") == 2
                and not count("C(=O)[OH]"))
    if key == "H+ (cat)":
        return (simple(mol, {"C", "O"}) and count("[CX4][OH]") == count("C(=O)[OH]") == 1
                and count("[#8]") == 3 and not count("C=,#C"))
    if key == "CHCl3/NaOtBu":
        return (simple(mol, {"C"}) and mol.GetRingInfo().NumRings() == 1
                and count("[CH;r6]=[CH;r6]") == 1
                and sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) == 1)
    if key == "alkoxide/OTs":
        if not simple(mol, {"C", "O", "S"}) or len(Chem.GetMolFrags(partner)) != 1:
            return False
        if any(a.GetIsotope() or a.GetNumRadicalElectrons() for m in (mol, partner) for a in m.GetAtoms()):
            return False
        # One saturated, unbranched alkyl chain beyond the complete tosyl group.
        head = mol.GetSubstructMatch(Chem.MolFromSmarts("[OX2]S(=O)(=O)c1ccc([CH3])cc1"))
        return (bool(head) and mol.GetRingInfo().NumRings() == 1
                and all(a.GetIdx() in head or (a.GetAtomicNum() == 6 and a.GetDegree() <= 2
                        and a.GetHybridization() == Chem.HybridizationType.SP3) for a in mol.GetAtoms())
                and sum(a.GetAtomicNum() == 8 for a in partner.GetAtoms()) == 1
                and all((a.GetAtomicNum() == 8 and a.GetFormalCharge() == -1)
                        or (a.GetAtomicNum() == 6 and not a.GetFormalCharge()
                            and (a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3))
                        for a in partner.GetAtoms()))
    if key == "Mg then water":
        return (simple(mol, {"C", "Br", "I"}) and count("c[Br,I]") == count("[Br,I]") == 1
                and len(mol.GetRingInfo().AtomRings()) == 1 and count("c1ccccc1") == 1
                and not count("C=,#C") and not any(a.GetIsotope() for a in mol.GetAtoms()))
    if key == "dimethylamine":
        return (simple(mol, {"C", "Br", "I"}) and count("[Br,I]") == 1
                and not mol.GetRingInfo().NumRings() and not count("C=,#C"))
    if key == "Diels-Alder":
        alkene = Chem.MolFromSmarts("[CX3]=[CX3]")
        dienes = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=[CX3]"))
        if len(dienes) != 1 or count("[CX3]=[CX3]") != 2:
            return False
        a, b, c, d = dienes[0]
        # A ring spanning the central bond with exactly one exocyclic
        # double bond locks the ends s-trans. Larger rings need a conformer model.
        for ring in mol.GetRingInfo().AtomRings():
            if b in ring and c in ring and (len(ring) > 7 or (a in ring) != (d in ring)):
                return False
        return (len(partner.GetSubstructMatches(alkene)) == 1
                and all(len(Chem.GetMolFrags(p)) == 1 and not any(
                    a.GetAtomMapNum() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                    for a in p.GetAtoms()) for p in (mol, partner)))
    if key == "Furan [4+2]":
        if (Chem.MolToSmiles(mol) != "c1ccoc1" or not simple(partner, {"C", "N"})
                or partner.GetRingInfo().NumRings()
                or any(a.GetIsotope() for a in partner.GetAtoms())):
            return False
        sites = partner.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
        if len(sites) != 1:
            return False
        pair = sites[0]
        ends = [n for i in pair for n in partner.GetAtomWithIdx(i).GetNeighbors()
                if n.GetIdx() not in pair]
        if len(ends) > 1 and partner.GetBondBetweenAtoms(*pair).GetStereo() not in (
                Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS):
            return False
        nitriles = {i for i, _ in partner.GetSubstructMatches(Chem.MolFromSmarts("[CX2]#N"))}
        if not nitriles or any(a.GetAtomicNum() != 6 or
                               (a.GetTotalNumHs() != 3 and a.GetIdx() not in nitriles) for a in ends):
            return False
        return all(sum(n.GetIdx() in nitriles for n in partner.GetAtomWithIdx(i).GetNeighbors()) <= 1
                   for i in pair)
    if key in {"H2/Pt-C", "ICH2ZnI/ether"}:
        elements = {"C", "H"} if key == "H2/Pt-C" else {"C"}
        return (simple(mol, elements) and count("C=C") == 1
                and all(a.GetAtomicNum() != 1 or a.GetIsotope() == 2 for a in mol.GetAtoms())
                and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE)
                        or (key == "ICH2ZnI/ether" and b.GetIsAromatic())
                        for b in mol.GetBonds()))
    if key in {"P2O5", "CH3I/K2CO3"}:
        acids = 2 if key == "P2O5" else 1
        if key == "P2O5" and (mol.GetRingInfo().NumRings() or count("C=C") or count("C#C")):
            return False
        return (simple(mol, {"C", "O"}) and count("[#6]C(=O)[OH]") == acids
                and count("[#8]") == 2*acids)
    if key == "H2SO4/benzene":
        return (Chem.MolToSmiles(partner) == "c1ccccc1" and simple(mol, {"C"}) and count("C=C") == 1
                and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE)
                        for b in mol.GetBonds())
                and all(len(r) >= 5 for r in mol.GetRingInfo().AtomRings()))
    if key == "alkylamine/SNAr":
        return (simple(partner, {"C", "N"}) and sum(a.GetAtomicNum() == 7 for a in partner.GetAtoms()) == 1
                and len(Chem.GetMolFrags(mol)) == 1 and not count("[CX3]=O"))
    if key == "LDA then alkyl halide then water":
        return (simple(mol, {"C", "O"}) and count("[#6]C(=O)[#6]") == count("[#8]") == 1
                and count("[CX4;!H0]C(=O)") and not count("C=,#C")
                and simple(partner, {"C", "Br", "I"})
                and sum(a.GetAtomicNum() != 6 for a in partner.GetAtoms()) == 1
                and partner.HasSubstructMatch(Chem.MolFromSmarts("[CH2,CH3][Br,I]"))
                and not partner.HasSubstructMatch(Chem.MolFromSmarts("[Br,I]CC([#6])([#6])[#6]"))
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in partner.GetBonds())
                and not any(a.GetIsotope() or a.GetAtomMapNum() for m in (mol, partner) for a in m.GetAtoms()))
    if key == "Hg(OAc)2/H2O":
        return simple(mol, {"C"}) and count("C#C") == 1 and not count("C=C")
    if key in _CYCLIC_HCL:
        rings = mol.GetRingInfo().AtomRings()
        return (simple(mol, {"C"}) and len(rings) == 1 and 5 <= len(rings[0]) <= 7
                and count("C=C") == 2 and not count("C#C") and count("[C;R]=[C;R]-[C;R]=[C;R]") == 1)
    if key == "H3O+ then TsOH":
        return (simple(mol, {"C", "N", "O"}) and count("[NH2]") == count("[#7]") == 1
                and count("[#8]") == 2 and count("[CH](OC)(OC)") == 1)
    if key == "PBr3 then Mg then carbonyl":
        return (simple(mol, {"C", "O"}) and count("[CH2][OH]") == count("O") == 1
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in mol.GetBonds())
                and simple(partner, {"C", "O"}) and partner.HasSubstructMatch(Chem.MolFromSmarts("[#6]C=O"))
                and sum(a.GetAtomicNum() == 8 for a in partner.GetAtoms()) == 1
                and not partner.HasSubstructMatch(Chem.MolFromSmarts("C=,#C")))
    return True


def _kinetic_capture(mol, rows):
    """Compare paths only if terminal protonation gives one clear tertiary allylic site."""
    match = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH;R]=[C;R;H0]-[CH;R]=[CH;R]"))
    if not match or sum(a.GetDegree() > 2 for a in mol.GetAtoms()) != 1:
        return False
    terminal, center = match[:2]
    direct = [r for r in rows if r["template"] == "HCl addition"
              and r["sites"][1] == (0, center) and r["sites"][2] == (0, terminal)]
    if len(direct) != 2 or len({r["products"] for r in direct}) != 2:
        return False
    for row in rows:
        if row["template"] != "HCl addition":
            row["selectivity"] = ("Capture at the remote end gives a 1,4 product. A more substituted "
                                  "remaining double bond does not establish faster capture.")
        elif row["sites"][1] == (0, center):
            row["priority"] = 1
            row["selectivity"] = ("Protonation gives a tertiary allylic cation contributor. Nearby chloride "
                                   "can trap this site quickly (1,2 addition) from either face.")
        else:
            row["selectivity"] = ("Protonation at the opposite end lacks the tertiary allylic contributor "
                                  "available to the competing route.")
        row["within"] = 0
    return True


def _hydrolysis_row(mol, *, acidified=False):
    products = _saponify(mol, acidified=acidified)
    if not products:
        return None
    sites = mol.GetSubstructMatches(_ESTER)
    changes = {"broken_bonds": [(c, o) for c, _, o, _ in sites],
               "formed_bonds": [(c, "hydroxide oxygen") for c, _, _, _ in sites]}
    if acidified:
        changes.update(net_inputs=".".join(["[OH-].[OH3+]"] * len(sites)),
                       coproducts=("O",) * len(sites))
    equivalents = "one hydroxide then one acid proton" if acidified else "one NaOH"
    return dict(products=products, mechanism="nucleophilic acyl substitution",
                template="acidified ester saponification" if acidified else "complete ester saponification",
                selectivity=f"Cleaved {len(sites)} ester bond(s); {equivalents} per ester. "
                            "Repeated fragments represent separate equivalents.",
                changes=changes,
                stereo="The alkyl C–O bond remains intact.", sites={}, geometry_options=(),
                hydride_face=None, priority=0, within=0)


def _sequence(templates, substrate, partner):
    """Replay in order. Never choose one of several intermediates silently."""
    from .planning import reaction_outcomes

    current = substrate
    steps = []
    for rx in templates:
        inputs = (partner, current) if rx == "Grignard addition" else (current,)
        report = reaction_outcomes(inputs[0], rx, second=inputs[1] if len(inputs) > 1 else None, explain=True)
        outcomes = report["ranked_outcomes"]
        if (report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]
                or len(outcomes) != 1 or len(outcomes[0]["products"]) != 1):
            return None, steps, f"Stopped at {rx}: requires a single complete, compatible outcome."
        row = outcomes[0]
        product, = row["products"]
        steps.append(dict(template=rx, inputs=tuple(Chem.MolToSmiles(m) for m in inputs),
                          product=product, changes=row["why"]["changes"]))
        current = Chem.MolFromSmiles(product)
    return report, steps, ""
