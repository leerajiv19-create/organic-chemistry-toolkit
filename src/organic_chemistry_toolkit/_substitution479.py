"""Activated aromatic substitutions."""

_FORMYL = "ortho- or para-fluorobenzaldehyde substitution with a secondary amine"
_BENZOXAZOLE = "2-chlorobenzoxazole substitution with a secondary amine"
_FIVE = "five-membered ether closure by intramolecular chloroazine substitution"
_SIX = "six-membered ether closure by intramolecular chloroazine substitution"
_SEVEN = "seven-membered amino ether closure by intramolecular chloroazine substitution"
_STEPS = (_FORMYL, _BENZOXAZOLE, _FIVE, _SIX, _SEVEN)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    formyl = _activated_ipso("c1ccccc1-[CH]=O", "c1ccc(-[CH]=O)cc1")
    benzoxazole = "[c;r5;+0;$(c1[nH0;+0]c2ccccc2o1):1]"
    for name, site, halogen, conditions, feeds, product in (
        (_FORMYL, formyl, "F",
         "Free secondary dialkylamine and carbonate in polar aprotic solvent, warm as "
         "needed, then aqueous workup. Ortho or para formyl activates fluoride loss. "
         "Check reversible aldehyde addition and iminium formation, especially under "
         "acidic or dehydrating conditions. No reductant assumed. Compare alternative "
         "sites and further substitution; no preference assigned. HF before base capture.",
         ("O=Cc1ccc(F)cc1", "CCNC"), "O=Cc1ccc(N(C)CC)cc1"),
        (_BENZOXAZOLE, benzoxazole, "Cl",
         "Free secondary dialkylamine and base in dry polar aprotic solvent. Net attack "
         "at benzoxazole C2 with chloride loss. Check competing hydrolysis and other "
         "nucleophiles. HCl before base capture.",
         ("Clc1nc2ccccc2o1", "N1CCOCC1"), "O1CCN(c2nc3ccccc3o2)CC1"),
    ):
        yield (
            name, site + f"-[{halogen}:2].[NH;D2;+0;$(N([CX4])[CX4]):3]"
            f">>[c:1]-[NH0:3].[{halogen}H:2]",
            site + "-!@[NH0;D3;+0;$(N([CX4])[CX4]):3]"
            f">>[c:1]{halogen}.[NH:3]",
            conditions, feeds, (product, halogen),
        )

    # Trace the complete tether in both directions. Only the aryl C–O bond
    # changes; a stereogenic alcohol carbon keeps its original oxygen.
    # The ipso carbon belongs to both rings after closure. RDKit's r6
    # would reject a fused five-membered ring (smallest ring size five).
    site = "[c;" + ",".join(f"$({pattern})" for pattern in _AZINE_SITES) + ":1]"
    for name, linker, retained, feed, product in (
        (_FIVE, "", "", "OCCc1cccnc1Cl", "O1CCc2cccnc21"),
        (_SIX, "-[CX4,NX3,OX2;+0:7]", "-[*:7]", "OCCOc1cccnc1Cl", "O1CCOc2cccnc21"),
        (_SEVEN, "-[CH2;R0:7]-[NH0;D3;R0;$(N([CX4])([CX4])[CX4]):8]",
         "-[CH2:7]-[NH0:8]", "OCCN(C)Cc1cccnc1Cl", "O1CCN(C)Cc2cccnc21"),
    ):
        tether = ":[c:3]" + linker + "-[CX4:4]-[CX4;!H0:5]"
        chain = ":[c:3]" + retained + "-[C:4]-[C:5]"
        reverse = tether.replace(";R0", ";R1")
        yield (
            name, site + "(-[Cl:2])" + tether + "-[OH;D1;+0:6]"
            ">>[c:1]1" + chain + "-[OH0:6]-1.[ClH:2]",
            site + "1" + reverse + "-[O;D2;+0:6]-1>>[c:1](-Cl)" + chain + "-[OH:6]",
            "Generate the tethered alkoxide with base in dilute polar aprotic solution. "
            "Intramolecular attack ortho or para to azine nitrogen displaces chloride. "
            "Check competing intermolecular substitution and tether geometry. HCl before base capture.",
            (feed,), (product, "Cl"),
        )


def _restrictions():
    common = {"charged species": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
              "alkyl halide": "[CX4][Cl,Br,I]",
              "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]", "epoxide": "[O;r3]",
              "thiol": "[SH]", "free acid": "[C,S](=O)[OH]", "peroxide": "OO"}
    amination = {**common, "other nucleophile": "[NH2,nH,OH]",
                 "multiple amine sites": "[NH].[NH]"}
    closure = {**common, "multiple hydroxyls": "[OH].[OH]",
               "other nucleophile": "[NH2,nH,$([NH;!$(N-c)])]",
               "carbonyl trap": "[CH]=O", "competing ring halide": "cCl.c[F,Cl,Br,I]"}
    return {
        _FORMYL: {**amination, "multiple aldehydes": "[CH]=O.[CH]=O",
                  "amino aldehyde": "[NH].[CH]=O", "ketone": "[#6]C(=O)[#6]"},
        _BENZOXAZOLE: {**amination, "aldehyde": "[CH]=O", "tethered amine": "[NH].Clc(:n):o",
                       "second C2 chloride": "Clc(:n):o.Clc(:n):o"},
        _FIVE: closure, _SIX: closure, _SEVEN: closure,
    }
