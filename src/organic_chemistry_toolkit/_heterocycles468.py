"""Mapped net closures from hydrazides, thiosemicarbazide and ortho-aminoanilides."""

_OXA = "2-amino-1,3,4-oxadiazole from an acid hydrazide and cyanogen bromide"
_THIA = "2-amino-1,3,4-thiadiazole from a carboxylic acid and thiosemicarbazide"
_BENZIM = "N-substituted benzimidazole cyclodehydration of an ortho-aminoanilide"
_TRAUBE = ("aminonitrosopyrimidinone formation with methyl cyanohydroxyiminoacetate",
           "aminonitrosopyrimidinone formation with ethyl cyanohydroxyiminoacetate")
_NITROSO = "aminonitrosopyrimidinone reduction to a vicinal diamine"
_STEPS = (_OXA, _THIA, _BENZIM, *_TRAUBE, _NITROSO)


def _families():
    # Amidine nitrogens are interchangeable by tautomerization. Map both
    # orientations; the nitrile nitrogen supplies the exocyclic amine.
    core = ("[NH2:1]-[c;R1:2]1:[nH0;D2:3]:[c;R1:4](-[#6:5]):"
            "[nH;D2:6]:[c:7](=[O:8]):[c:9]:1-")
    nitroso = core + "[N;D2;+0:10]=[O;D1:11]"
    for name, alkyl, arm in zip(_TRAUBE, ("C", "CC"), ("[CH3:13]", "[CH2:13]-[CH3:14]")):
        amidine = ("[N;D1;H1,H2;+0:3]~[C;D3;$(C(=[NH])[NH2]):4](-[#6:5])~[N;D1;H1,H2;+0:6]")
        oxime = "[N:1]#[C:2]-[C:9](=[N:10]-[OH:11])-[C:7](=[O:8])"
        yield (
            name, amidine + "." + oxime + "-[O:12]-" + arm + ">>" + nitroso + ".[OH:12]-" + arm,
            nitroso + ">>[NH:3]=[C:4](-[#6:5])-[NH2:6].[NH0:1]#[C:2]-[C:9](=[N:10]-[OH:11])-[C:7](=[O:8])O" + alkyl,
            "Free amidine and cyano oxime ester in alcoholic base, then neutralize. "
            "Addition at nitrile and ester cyclization release alcohol. Net proton transfers "
            "give the drawn nitroso lactam tautomer. Check hydrolysis and tautomerism. "
            "Reverse uses the neutral amidine convention, not an isotope assignment.",
            ("CC(=N)N", alkyl+"OC(=O)C(C#N)=NO"), ("Cc1nc(N)c(N=O)c(=O)[nH]1", alkyl+"O"),
        )
    yield (
        _NITROSO, nitroso + ">>" + core + "[NH2:10].[OH2:11]",
        core + "[NH2;D1:10]>>" + core + "[NH0:10]=O",
        "Aqueous dithionite reduction then neutralization. Four reducing hydrogen equivalents "
        "overall. Check incomplete reduction and reoxidation of the vicinal diamine.",
        ("Cc1nc(N)c(N=O)c(=O)[nH]1",), ("Cc1nc(N)c(N)c(=O)[nH]1", "O"),
    )
    # In both rings the acid-derived carbon is C5 and the donor supplies C2-NH2.
    acyl = "[#6:1]-[C;D3;+0;!R:2](=[O;D1;+0:3])-"
    hydrazide = acyl + "[NH;D2;+0:4]-[NH2;D1;+0:5]"
    cyano = "[C;D2;+0:6]#[NH0;D1;+0:7]"
    ring = "[#6:1]-[c;R1:2]1:[nH0;D2:4]:[nH0;D2:5]:[c;R1:6](-[NH2;D1;+0:7]):"
    oxa = ring + "[o;D2:3]:1"
    yield (
        _OXA, hydrazide + ".[Br;D1;+0:8]-" + cyano + ">>" + oxa + ".[BrH:8]",
        oxa + ">>" + hydrazide + ".Br-" + cyano,
        "Terminal hydrazide N cyanation, carbonyl O attack on the cyano carbon and "
        "proton transfer. HBr denotes the acid equivalent before neutralization. "
        "Check competing cyanation and incomplete closure.",
        ("CC(=O)NN", "BrC#N"), ("Cc1nnc(N)o1", "Br"),
    )
    donor = "[NH2;D1;+0:4]-[NH;D2;+0:5]-[C;D3;+0:6](=[S;D1;+0:8])-[NH2;D1;+0:7]"
    thia = ring + "[s;D2:8]:1"
    yield (
        _THIA, acyl + "[OH;D1;+0:9]." + donor + ">>" + thia + ".[OH2:3].[OH2:9]",
        thia + ">>[#6:1]-[C:2](=O)O." + donor,
        "Acid activation and terminal hydrazino N acylation, then sulfur closure "
        "under acidic dehydrating conditions and neutral workup. Two formal waters. "
        "Check alternative acylation sites and competing triazole formation under base.",
        ("O=C(O)c1ccccc1", "NNC(=S)N"), ("Nc1nnc(-c2ccccc2)s1", "O", "O"),
    )
    # The secondary ortho amine becomes N1; its substituent stays attached.
    opened = ("[NH;D2;+0;!R;$(N-[CX4,c]):1]-[c;R1;$(c1ccccc1):2]:[c;R1:3]-"
              "[NH;D2;+0;!R:4]-[C;X3;+0;!R;$([CH]),$(C-[#6]):5]")
    closed = ("[nH0;D3;R1;+0;$(n-!@[CX4,c]):1]1:[c;R2;$(c1ccccc1):2]:[c;R2:3]:"
              "[nH0;D2;+0:4]:[c;R1;$([cH]),$(c-!@[#6]):5]:1")
    yield (
        _BENZIM, opened + "=[O;D1;+0:6]>>" + closed + ".[OH2:6]",
        closed + ">>" + opened + "=O",
        "Activate the amide carbonyl for intramolecular ortho amine attack, then "
        "dehydrate and neutralize. Check amide hydrolysis and acid-sensitive groups.",
        ("CNc1ccccc1NC(C)=O",), ("Cn1c(C)nc2ccccc21", "O"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]", "isotopic H": "[#1;!0*]", "epoxide": "[O;r3]",
        "additional carbonyl": "C=O.C=O", "alkyl halide": "[CX4][Cl,Br,I]",
        "free alcohol, phenol or thiol": "[SH,$([OH]-[CX4,c])]",
        "sulfonyl halide": "S(=O)[F,Cl,Br,I]",
    }
    dehydration = {**common, "acid-sensitive ether": "[CX4](O)O", "silyl ether": "O[Si]"}
    extra_nh = "[NH,NH2,nH].[NH,NH2,nH].[NH,NH2,nH]"
    return {
        **{n: {**common, "additional NH": extra_nh, "additional nitrile": "C#N.C#N",
               "carbonyl amidine": "C=O.N=C(N)", "other oxime": "N[OH].N[OH]"} for n in _TRAUBE},
        _NITROSO: {**common, "other nitroso": "N=O.N=O", "azo": "N=N"},
        _OXA: {**common, "other NH": extra_nh, "tertiary amine": "[NX3;H0]",
               "thioether": "[SX2;D2]"},
        _THIA: {**dehydration, "NH on acid": "[NH,NH2,nH].C=O"},
        _BENZIM: {**dehydration, "other NH": extra_nh},
    }
