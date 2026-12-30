"""Net oxygen and carbon transfers with exact, independently supplied donors."""

_PEROXY = "terminal alkene epoxidation with a peroxyacid"
_FLUORIDE_CN = "activated aryl fluoride substitution with cyanide ion"
_BOC_TRANSFER = "explicit Boc2O amine protection"
_BOC_ALKYL = "Boc carbamate N-alkylation"
_STEPS = (_BOC_TRANSFER, _BOC_ALKYL, _PEROXY, _FLUORIDE_CN)


def _families():
    from ._advanced_families import _ALKOXY_SITE

    # Transfer one complete half of Boc2O. Keep both orientations if
    # isotopic labels distinguish its two carbonyl groups.
    # Query tBu recursively to avoid 3! permutations per arm.
    tert = "CX4;$(C([CH3])([CH3])[CH3])"
    arm = f"(=[O:5])[O:6][{tert}:7]"
    boc = "[C:4]" + arm
    retained = "[C:4](=[O:5])[O:6][C:7]"
    leaving = f"[O:11][C:12](=[O:13])[O:14][{tert}:15]"
    # Match N once, even on a cyclic secondary amine. Map 1 is the H-count
    # reset site in both directions, including bracketed 15N.
    free = "[NX3;+0;$([NH2][CX4]),$([NH]([CX4])[CX4]):1]"
    # Avoid promoting direct amine alkylation (overalkylation risk) over
    # Boc-first N-alkylation. Leave cuts at detachable methyl/primary
    # arms to the alkylation rule, except cyanoethyl arms which can be
    # installed by conjugate addition before protection.
    masked = ("[NX3;+0;$(N([CX4])[CX4]),$([NH][CX4]);"
              "!$([NH0;!$(NCCC#N)]-!@[CX4;H2,H3]):1]")
    yield (
        _BOC_TRANSFER,
        f"{free}.[C:4]({leaving}){arm}"
        f">>[N:1]{retained}.[O:11]=[C:12]=[O:13].[OH:14][C:15]",
        f"{masked}-!@{boc}>>[N:1].CC(C)(C)OC(=O)O{retained}",
        "Primary or secondary alkylamine, explicit Boc2O and mild base. Net acyl substitution with "
        "carbonate decomposition to carbon dioxide and tert-butanol. Check competing O-acylation. "
        "For amino acids assume buffered aqueous base and acid workup. Use limiting "
        "donor and avoid strong base with phenolic amino acids; compare O-Boc transfer.",
        ("CCN", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"), ("CCNC(=O)OC(C)(C)C", "O=C=O", "CC(C)(C)O"),
    )
    nh = "[CX4:2][NH;D2;+0:1]" + boc
    product = "[CX4:2][N;H0;+0:1](-!@[CX4;H2,H3:3])" + boc
    yield (
        _BOC_ALKYL,
        nh + ".[CX4;H2,H3;+0;!$(CC([#6])([#6])[#6]):3][Cl,Br,I]"
        ">>[C:2][NH0:1]([C:3])" + retained,
        product + ">>[C:2][NH:1]" + retained + ".[C:3]Br",
        "Deprotonate an N-H Boc carbamate with strong base, then add a methyl or primary "
        "alkyl halide. Net SN2 at carbon; base and salts omitted. Check competing O-alkylation "
        "and elimination. No N/O preference assigned.",
        # The inverse proposes bromide; the planner replays the actual stock halide.
        ("CCNC(=O)OC(C)(C)C", "CBr"), ("CCN(C)C(=O)OC(C)(C)C",),
    )
    # Keep the proximal oxygen on the carboxylic acid. Only the distal
    # oxygen can become the bridge. The primary alkene end has no E/Z.
    alkene = "[CX3;H1,H0;+0;$(C-[#6]);!$(C-[!#6]):1]=[CH2;D1:2]"
    epoxide = "[C:1]1-[CH2:2]-[O:3]-1"
    donor = "[OH;D1;+0:3]-[O;D2;+0:4]-[C;X3:5](=[O:6])-[#6:7]"
    yield (
        _PEROXY, alkene + "." + donor + ">>" + epoxide + ".[OH:4][C:5](=[O:6])[*:7]",
        None,
        "Buffered peroxyacid, one oxygen transfer. Terminal carbon-substituted alkenes only. "
        "Check competing alkene sites and acid-catalyzed opening. No face preference. "
        "The actual peroxyacid must be supplied.",
        ("C=CCC", "CC(=O)OO"), ("CCC1CO1", "CC(=O)O"),
    )
    yield (
        _FLUORIDE_CN,
        _ALKOXY_SITE + "-[F:4].[C-;D1;H0:2]#[N;D1;+0:3]>>[c:1]-[C;+0;H0:2]#[N:3].[F-:4]",
        _ALKOXY_SITE + "-[C;D2;+0:2]#[N;D1;+0:3]>>[c:1]F.[C-;H0:2]#[N:3]",
        "Carbon attack by cyanide on an activated fluoroarene under polar aprotic conditions. "
        "Check competing carbonyl addition and other activated sites. No site ranking. "
        "Na/K spectator omitted; neutral HCN requires separate activation.",
        ("N#Cc1ccc(F)cc1", "[C-]#N"), ("N#Cc1ccc(C#N)cc1", "[F-]"),
    )


def _restrictions():
    # One tertiary carboxamide can be a spectator. Exclude its N and O
    # from the carbamate counts, but keep all other functionality screened.
    nitrogen = "[#7;!$(N([CX4])([CX4])C(=O)[#6])]"
    oxygen = "[O;!$(O=C([#6])N([CX4])[CX4])]"
    # Only established spectators are exempt from the second-N veto.
    active = ("[#7;!$(N#C);!$([nH0]);!$(N(-[#6])(-[#6])-[#6]);"
              "!$(N-C(=O));!$(N-S(=O)=O)]")
    # Hydroxyphenylalanines and cyclic analogues can retain a phenol.
    # Require the alpha-amino acid side chain on that same benzene ring.
    phenol_exclusions = ";".join(
        "!$(Oc1" + "c" * n + "c([CH2][CH]([NH,NH2])C(=O)[OH])" + "c" * (4 - n) + "1)"
        for n in range(3))
    # Bound linear omega-amino acid matches; avoid short lactam tethers.
    remote_acids = ";".join("!$(OC(=O)" + "[CH2]" * n + "[NH2])" for n in range(6, 13))
    return {
        _BOC_TRANSFER: {
            "competing nitrogen": active + "." + active,
            "thiol": "[SH]", "charged site": "[!+0]", "isotopic N-H": "N-[#1]",
            # Also allow saturated cyclic secondary amino acids under
            # buffered conditions; the carboxyl group stays unesterified.
            "other OH": ("[OH;!$(O[CX4]);!$(OC(=O)[CX4]([#6])[NX3;H1,H2]);"
                         "!$(OC(=O)[CX4;R]@[CX4;R]@[CX4;R]@[NH;R]);"
                         f"{phenol_exclusions};{remote_acids}]"),
            "multiple hydroxyls": f"[OH;{phenol_exclusions}].[OH;{phenol_exclusions}]",
            "additional OH": "[OH].[OH].[OH]",
            "acyl halide": "C(=O)[F,Cl,Br,I]", "alkyl halide": "[CX4][Cl,Br,I]",
            "aldehyde": "[CH]=O", "epoxide": "[O;r3]", "isocyanate": "N=C=O",
            "anhydride": "[#6]C(=O)OC(=O)", "Michael acceptor": "C=C-C=O",
        },
        _BOC_ALKYL: {
            "functionalized halide": "[Cl,Br,I].[!#6;!Cl;!Br;!I]",
            "halide on carbamate": "N.[Cl,Br,I]",
            "additional nitrogen": ".".join([nitrogen]*2), "additional oxygen": ".".join([oxygen]*3),
            "multiple amides": "N-C=O.N-C=O.N-C=O",
            "sulfur": "[#16]", "multiple leaving groups": "[Cl,Br,I].[Cl,Br,I]",
            "protic group": "[O,S;H1]", "charged site": "[!+0]", "terminal alkyne": "[CH]#C",
        },
        _PEROXY: {
            "oxidizable sulfur": "[S,s;X1,X2,X3]", "amine or azaarene": "[nH0,NX3;!$(NC=O)]",
            "aldehyde or ketone": "[CX3;H1,$(C([#6])[#6])]=O", "alkyne": "C#C",
            "acyl halide": "C(=O)[Cl,Br]", "multiple peroxide groups": "OO.OO",
            "alkene on donor": "C=C.OO",
        },
        _FLUORIDE_CN: {
            "alkyl halide": "[CX4][Cl,Br,I]", "free acid": "[C,S](=O)[OH]",
            "acyl halide": "C(=O)[Cl,Br]", "epoxide": "[O;r3]", "aldehyde": "[CH]=O",
            "activated alkene": "C=C-C=O",
        },
    }
