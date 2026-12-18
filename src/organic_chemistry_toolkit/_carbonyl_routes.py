"""Carbonyl strategy: explicitly supply carbon donors and propose finite inverse cuts."""


def _families():
    from ._enolate_routes import _families as enolate_routes
    yield from enolate_routes()
    yield from _michael_pairs()
    yield (
        "arene succinylation",
        "[cH;r6:1].[O:2]=[C:3]1[CH2:4][CH2:5][C:6](=[O:7])[O:8]1"
        ">>[c:1][C:3](=[O:2])[C:4][C:5][C:6](=[O:7])[OH:8]",
        "[c:1]-!@[C:3](=[O:2])[CH2:4][CH2:5][C:6](=[O:7])[OH:8]"
        ">>[cH:1].[O:2]=[C:3]1[C:4][C:5][C:6](=[O:7])[O:8]1",
        "Succinic anhydride, Lewis acid then aqueous workup. Compare arene sites; ether cleavage can compete.",
        ("COc1ccccc1", "O=C1CCC(=O)O1"), ("COc1ccc(C(=O)CCC(=O)O)cc1",),
    )
    yield (
        "Reformatsky addition",
        "[CX3;$(C(=O)([#6])[#6]),$([CH](=O)[#6]):1]=[O:2]."
        "Br[CH2:3][C:4](=[O:5])[O:6][CH3,$([CH2][CH3]):7]"
        ">>[C:1]([OH:2])[CH2:3][C:4](=[O:5])[O:6][C:7]",
        "[CX4;H0,H1;!$(C([OH])[!#6;!#8]):1]([OH:2])-!@[CH2:3][C:4](=[O:5])[O:6][CH3,$([CH2][CH3]):7]"
        ">>[C:1]=[O:2].Br[CH2:3][C:4](=[O:5])[O:6][C:7]",
        "Zinc and bromoacetate, then protonation. The organozinc donor adds to an aldehyde or ketone. "
        "Show the beta-hydroxy ester before possible lactonization; no facial preference.",
        ("CC(C)=O", "BrCC(=O)OC"), ("CC(C)(O)CC(=O)OC",),
    )
    yield (
        "gamma hydroxy ester cyclization",
        "[OH:1][CX4:2][CH2:3][CH2:4][C:5](=[O:6])[O:7][CH3:8]"
        ">>[O:1]1[C:2][C:3][C:4][C:5]1=[O:6].[OH:7][CH3:8]",
        "[O:1]1[CX4:2][CH2:3][CH2:4][C:5]1=[O:6]"
        ">>[OH:1][C:2][C:3][C:4][C:5](=[O:6])OC",
        "Acid-catalyzed ring closure of a gamma-hydroxy methyl ester. Net loss of methanol. "
        "Hydrolysis and dehydration can compete; the reverse cut proposes a methyl ester.",
        ("CC(O)CCC(=O)OC",), ("CC1CCC(=O)O1", "CO"),
    )
    for size in (5, 6):
        # Keep both carbonyl oxygens. The donor's second alpha H drives
        # formation of the beta-keto ester enolate before acid workup.
        chain = "".join(f"[CX4:{i}]" for i in range(4, size+2))
        ketone = size + 2
        bridge = f"{chain}[C:{ketone}](=[O:9])"
        yield (
            f"Dieckmann {size}-membered closure",
            "[CH3:10][O:11][C:1](=[O:2])[CH2:3]" + bridge + "[O:12][CH3:13]"
            ">>[C:10][O:11][C:1](=[O:2])[CH:3]1" + bridge + "1.[OH:12][C:13]",
            "[CH3:10][O:11][C:1](=[O:2])[CH:3]1" + bridge + "1"
            ">>[C:10][O:11][C:1](=[O:2])[CH2:3]" + bridge + "OC",
            "Dimethyl diester, base then mild protonation. Intramolecular ester substitution; "
            "the second alpha H permits enolate trapping. Methanol shown in the net balance.",
            ("COC(=O)" + "C"*(size-1) + "C(=O)OC",),
            ("COC(=O)C1" + "C"*(size-2) + "C1=O", "CO"),
        )
    yield (
        "cyclic beta-keto ester hydrolysis and decarboxylation",
        "[CX4:1]@[C;r5,r6:2](=[O:3])@[CH:4]-!@[C:5](=[O:6])[O:7][CH3:8]"
        ">>[C:1][C:2](=[O:3])[CH2:4].[O:6]=[C:5]=O.[OH:7][C:8]",
        "[CX4:1]@[C;r5,r6:2](=[O:3])@[CH2:4]>>[C:1][C:2](=[O:3])[CH:4]C(=O)OC",
        "Hydrolyze the methyl ester, acidify and heat. The beta-keto acid loses CO2; "
        "tautomerization gives the ketone. Check acid-sensitive masks during workup.",
        ("COC(=O)C1CCCC1=O",), ("O=C1CCCC1", "O=C=O", "CO"),
    )
    yield (
        "HWE enone formation",
        "[C;R;$(C(=O)([#6])[#6]):1]=O.[CH3][CH2]OP(=O)(O[CH2][CH3])[CH2:2][C:3](=[O:4])[CH3:5]"
        ">>[C:1]=[CH:2][C:3](=[O:4])[C:5]",
        "[C;R:1]=!@[CH:2][C:3](=[O:4])[CH3:5]"
        ">>[C:1]=O.CCOP(=O)(OCC)[CH2:2][C:3](=[O:4])[C:5]",
        "Horner–Wadsworth–Emmons olefination. Base activates the beta-ketophosphonate. "
        "Use a cyclic ketone; neither E/Z selectivity nor a yield is assumed.",
        ("O=C1CCCCC1", "CCOP(=O)(OCC)CC(C)=O"), ("CC(=O)C=C1CCCCC1",),
    )
    yield (
        "Grignard copper-catalyzed vinyl addition",
        "[C;R;$(C([#6])[#6]):1]=!@[CH:2][C:3](=[O:4])[#6:5].[CH2:6]=[CH:7][Mg]Br"
        ">>[C:1]([CH:7]=[CH2:6])[CH2:2][C:3](=[O:4])[#6:5]",
        "[C;R;X4:1]([CH:7]=[CH2:6])!@[CH2:2][C:3](=[O:4])[#6:5]"
        ">>[C:1]=[CH:2][C:3](=[O:4])[#6:5].[CH2:6]=[CH:7][Mg]Br",
        "Vinylmagnesium bromide with copper(I) catalyst, then workup. Conjugate addition to an "
        "exocyclic enone; direct carbonyl addition can compete without suitable catalysis.",
        ("CC(=O)C=C1CCCCC1", "C=C[Mg]Br"), ("C=CC1(CC(C)=O)CCCCC1",),
    )
    yield (
        "terminal alkene to keto aldehyde",
        "[CH2:1]=[CH:2]-[CX4:3]-[CH2:4]-[C:5](=[O:6])[#6:7]"
        ">>[CH:2](=O)[C:3][C:4][C:5](=[O:6])[#6:7].[CH2:1]=O",
        "[CH:2](=O)-[CX4:3]-[CH2:4]-[C:5](=[O:6])[#6:7]"
        ">>C=[CH:2][C:3][C:4][C:5](=[O:6])[#6:7]",
        "Dihydroxylation and periodate cleavage. The terminal carbon gives formaldehyde. "
        "The reverse cut tests a terminal vinyl precursor; it is not unique.",
        ("C=CC1(CC(C)=O)CCCCC1",), ("O=CC1(CC(C)=O)CCCCC1", "C=O"),
    )


def _michael_pairs():
    # The donor loses H and the acceptor gains H at its alpha carbon.
    # Restrict the inverse to an interfragment cut, not a ring opening.
    nitro = "[N+:4](=[O:5])[O-:6]"
    carbonyl = "[CX3;$(C(=O)([#6])[#6]),$(C(=O)O[#6]),$([CH]=O):7]=[O:8]"
    yield (
        "nitroalkane Michael addition",
        "[CX4;!H0:1]" + nitro + ".[C;X3:2]=[C;X3:3]" + carbonyl
        + ">>[C:1]([N+:4](=[O:5])[O-:6])[C:2][C:3][C:7]=[O:8]",
        "[CX4:1](" + nitro + ")-!@[CX4:2][CX4;!H0:3]" + carbonyl
        + ">>[C:1][N+:4](=[O:5])[O-:6].[C:2]=[C:3][C:7]=[O:8]",
        "Base forms a nitronate. Carbon attack at the beta carbon of an unsaturated carbonyl "
        "gives an enolate, then protonation. Further addition and facial selectivity unresolved.",
        ("C[N+](=O)[O-]", "O=C1C=CCCC1"), ("O=C1CC(C[N+](=O)[O-])CCC1",),
    )
    malonate = "CX4;$(C(C(=O)O[#6])C(=O)O[#6])"
    for label, group, acceptor, end in (
        ("nitroalkene", nitro, "C=C[N+](=O)[O-]", "CC[N+](=O)[O-]"),
        ("unsaturated nitrile", "[C:4]#[N:5]", "C=CC#N", "CCC#N"),
    ):
        yield (
            "malonate Michael addition to " + label,
            f"[{malonate};!H0:1].[CX3:2]=[CX3:3]" + group + ">>[C:1][C:2][C:3]" + group,
            f"[{malonate}:1]-!@[CX4:2][CX4;!H0:3]" + group
            + ">>[C:1].[C:2]=[C:3]" + group,
            "Base removes H between the two esters. The malonate carbon attacks the beta carbon "
            "of the " + label + " before protonation. No facial preference or repeat addition assumed.",
            ("COC(=O)CC(=O)OC", acceptor), ("COC(=O)C(" + end + ")C(=O)OC",),
        )
    yield (
        "acetoacetic ester hydrolysis and decarboxylation",
        "[CH3:1][C:2](=[O:3])[CH;!R:4]([C:5](=[O:6])[O:7][CH2:8][CH3:9])[#6:10]"
        ">>[C:1][C:2](=[O:3])[CH2:4][#6:10].[O:6]=[C:5]=O.[OH:7][C:8][C:9]",
        "[CH3:1][C:2](=[O:3])[CH2;!R:4][#6:10]>>[C:1][C:2](=[O:3])[CH:4](C(=O)OCC)[#6:10]",
        "Hydrolyze a monoalkylated ethyl acetoacetate, acidify and heat. The beta-keto acid "
        "loses CO2. The reverse cut proposes the ethyl ester, not a unique carbon source.",
        ("CCOC(=O)C(CC)C(C)=O",), ("CC(=O)CCC", "CCO", "O=C=O"),
    )
