"""Stock-aware nitrogen transfers with explicit donor atom identities."""

_DIAZO = "aniline diazotization with nitrous acid"
_CYANO = "indole C3 cyanation with chlorosulfonyl isocyanate"
_WATER = "diazonium hydrolysis with explicit water"
_STEPS = (_DIAZO, _CYANO, _WATER)


def _families():
    # The aryl-bound nitrogen stays proximal. HX from the acidic medium
    # supplies the fourth H and balances the ion; counterion is not drawn.
    ring = "[c;+0;$(c1ccccc1):1]"
    yield (
        _DIAZO,
        ring + "-[NH2;D1;+0:2].[OH;D1;+0:3]-[N;D2;+0:4]=[O;D1;+0:5]"
        ">>[c:1]-[N+;H0:2]#[N:4].[OH2:3].[OH2:5]",
        ring + "-[N+;D2:2]#[N;D1;+0:4]>>[c:1]-[NH2;+0:2].O-[N:4]=O",
        "Nitrous acid in cold aqueous mineral acid (0–5 °C). Nitrosation, "
        "proton transfer and dehydration give the transient diazonium ion. "
        "One additional proton comes from acid; counterion omitted. Use the "
        "ion immediately; warming with water is a separate hydrolysis step.",
        ("Nc1ccccc1", "O=NO"), ("N#[N+]c1ccccc1", "O", "O"),
    )
    # Solvolysis consumes one water; the proton returns to the medium.
    yield (
        _WATER,
        ring + "-[N+;D2:2]#[N;D1;+0:3].[OH2;D0;+0:4]"
        ">>[c:1]-[OH:4].[N+0:2]#[N:3]",
        ring + "-[OH;D1;+0:4]>>[c:1]-[N+]#N.[OH2:4]",
        "Warm the freshly prepared aryl diazonium ion in water. Water supplies "
        "the phenolic oxygen. Both nitrogens leave together as N2 and one "
        "proton returns to the medium. Check competing capture and acid sensitivity.",
        ("N#[N+]c1ccccc1", "O"), ("Oc1ccccc1", "N#N"),
    )
    # Locate C3 by following the five-membered ring through C2 and NH
    # to the two fusion carbons of the benzene ring.
    c3 = ";R1;+0;$(c1:[c;R1;H1,$(c-c)]:[nH;R1]:[c;R2]2:c:c:c:c:[c;R2]:1:2):1]"
    yield (
        _CYANO,
        "[cH" + c3 + ".[O;D1;+0:2]=[C;D2;+0:3]=[N;D2;+0:4]-"
        "[S;D4;+0:5](=[O;D1;+0:6])(=[O;D1;+0:7])-[Cl;D1;+0:8]"
        ">>[cH0:1]-[C:3]#[N:4].[OH:2]-[S:5](=[O:6])(=[O:7])-O.[ClH:8]",
        "[cH0" + c3 + "-[C;D2;+0:3]#[N;D1;+0:4]"
        ">>[cH:1].O=[C:3]=[N:4]S(=O)(=O)Cl",
        "Cold dry chlorosulfonyl isocyanate (CSI), then DMF before aqueous "
        "workup. C3 capture gives an N-chlorosulfonyl carboxamide; DMF promotes "
        "conversion to nitrile. Check competing N reaction, azaarene binding and amide formation. "
        "One workup water is implicit; sulfate and chloride are formal acid "
        "equivalents. Oxygen origins are bookkeeping, not isotope predictions.",
        ("c1ccc2[nH]ccc2c1", "O=C=NS(=O)(=O)Cl"),
        ("N#Cc1c[nH]c2ccccc12", "OS(=O)(=O)O", "Cl"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]",
        "acid-sensitive mask": "[$([CX4](-O)-O),$(OC([CH3])([CH3])[CH3]),$(O[Si])]",
        "free thiol": "[SH]", "epoxide": "[O;r3]",
        "nonaromatic alkene or alkyne": "C=,#[#6]",
    }
    return {
        _WATER: {**common, "charged site": "[!+0;!$([N+]#N)]",
                 "multiple diazonium groups": "[N+]#N.[N+]#N",
                 "competing capture": "[NH,NH2,nH,SH]", "acid halide": "[C,S](=O)[Cl,Br]"},
        _DIAZO: {**common, "multiple primary amines": "[NH2].[NH2]",
                 "other nitrosatable site": "[NH,nH]", "phenol": "c[OH]",
                 "tertiary amine": "[N;X3;H0;!$(NC=O)]",
                 "acid halide": "[C,S](=O)[Cl,Br]"},
        _CYANO: {**common, "multiple aromatic NH": "[nH].[nH]",
                  "other nucleophile": "[OH,NH,NH2,$([nH0;!$([n;D2;r6])]),$([NX3]),$([SX2])]",
                 "oxygen isotope": "[O;!0*]", "carbonyl": "[CX3]=O",
                 "other sulfonyl halide": "[#6]S(=O)(=O)[Cl,Br]"},
    }
