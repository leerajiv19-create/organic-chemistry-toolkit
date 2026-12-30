"""Net primary deoxyfluorination and transacetalization with explicit donors."""

_DAST = "primary alcohol fluorination with DAST"
_OXAZ = "N-Boc amino alcohol protection with 2,2-dimethoxypropane"
_DIOLS = tuple(f"{d} protection with 2,2-dimethoxypropane" for d in ("vicinal diol", "1,3-diol"))
_REDUCE = "LiBH4 ester reduction alongside a carbamate or tertiary lactam"
_LOSS = "hydrolytic decarbomethoxylation of a dimethyl malonate"
_STEPS = (_DAST, _OXAZ, *_DIOLS, _REDUCE, _LOSS)
_DMP = "COC(C)(C)OC"
_SULFUR = "CCN(CC)S(F)(F)F"


def _families():
    # Do not assume LiAlH4 leaves an amide intact. Limit the milder
    # proposal to simple alkyl esters alongside a retained N-acyl group.
    spectator = ".[N;$(NC(=O)O[CX4]),$([NH0]-@C(=O)-@[CX4]):7])"
    yield (
        _REDUCE,
        "([#6:1]-[C:2](=[O:3])-!@[O:4]-[CH3,$([CH2][CH3]):5]" + spectator
        + ">>([*:1][CH2:2][OH:3].[*:7]).[OH:4][C:5]",
        None,
        "LiBH4 then aqueous workup; net four H added. Check hydride consumption "
        "by protic sites, epimerization and competing reduction of the carbamate "
        "or lactam. Retention requires controlled exposure.",
        ("COC(=O)CNC(=O)OC(C)(C)C",), ("OCCNC(=O)OC(C)(C)C", "CO"),
    )
    # Hydrolytic inventory: one water supplies the second CO2 oxygen
    # and the two new hydrogens. No halide-mediated methyl cleavage implied.
    yield (
        _LOSS,
        "[CH3:1][O:2][C:3](=[O:4])[CX4;+0;!$(C-[!#6]):5]"
        "([C:6](=[O:7])[O:8][CH3:9])"
        ">>[C:1][O:2][C:3](=[O:4])[C:5].[C:6](=[O:7])=O.[OH:8][C:9]",
        "[CH3:1][O:2][C:3](=[O:4])[CX4;+0;!H0;!$(C-[!#6]):5]"
        ">>[C:1][O:2][C:3](=[O:4])[C:5]C(=O)OC",
        "Heat in wet polar aprotic medium. Hydrolytic Krapcho-type net model "
        "with one water: lose one ester as methanol and CO2. Check further "
        "hydrolysis and thermal stability. No face assigned at protonation.",
        ("COC(=O)C(C)(CC)C(=O)OC",), ("COC(=O)C(C)CC", "CO", "O=C=O"),
    )
    # Saturated beta carbon with at least one hydrogen. Exclude neighbouring
    # heteroatoms, neopentyl groups, allylic and benzylic displacement.
    site = "[CH2;D2;+0;$(C-[CX4;!H0;!$(C-[!#6])]):1]"
    yield (
        _DAST,
        site + "-[OH;D1;+0:2].[S;D4;+0:3]([F:4])([F:5])([F:6])"
        "-[N;D3;+0;$(N([CH2][CH3])[CH2][CH3]):7]"
        ">>[C:1]-[F:4].[N:7]-[S:3](=[OH0:2])-[F:5].[FH:6]",
        site + "-[F;D1;+0:4]>>[C:1]O.CCN(CC)S(F)(F)[F:4]",
        "DAST (diethylaminosulfur trifluoride), anhydrous. Net substitution "
        "at primary CH2OH. HF and Et2NS(O)F are formal coproducts before "
        "workup. Check elimination, rearrangement and compatibility of "
        "protected nitrogen; no preference assigned.",
        ("CCCO", _SULFUR), ("CCCF", "CCN(CC)S(=O)F", "F"),
    )
    # Both methyl groups stay on the ketal carbon. Both methoxy groups
    # leave as methanol; neither provides a ring oxygen.
    donor = "[C;R0:5]([CH3:6])([CH3:7])([O:8][CH3:9])[O:10][CH3:11]"
    center = "[C:5]1([C:6])([C:7])"
    recover = "CO[C:5]([C:6])([C:7])OC"
    boc = "$(NC(=O)OC([CH3])([CH3])[CH3])"
    for name, feed, product, length in (
        (_OXAZ, "CC(C)(C)OC(=O)NC(C)CO", "CC(C)(C)OC(=O)N1C(C)COC1(C)C", 2),
        (_DIOLS[0], "OCCO", "CC1(C)OCCO1", 2),
        (_DIOLS[1], "OCCCO", "CC1(C)OCCCO1", 3),
    ):
        amino = name == _OXAZ
        start = f"[NH;D2;+0;{boc}:1]" if amino else "[OH;D1;+0:1]"
        bound = f"[NH0;D3;+0;{boc}:1]" if amino else "[O;D2;+0:1]"
        backbone = "".join(f"-[CX4;+0;R{{ring}};!H0;!$(C(-[!#6])-[!#6]):{i}]"
                           for i in range(2, 2 + length))
        chain = "".join(f"-[C:{i}]" for i in range(2, 2 + length))
        atom = "N" if amino else "O"
        yield (
            name,
            start + backbone.format(ring=0) + "-[OH;D1;+0:12]." + donor
            + ">>" + center + f"-[{atom}H0:1]" + chain + "-[OH0:12]-1"
            ".[OH:8][C:9].[OH:10][C:11]",
            "[C;R1:5]1([CH3:6])([CH3:7])-" + bound + backbone.format(ring=1)
            + f"-[O;D2;+0:12]-1>>[{atom}H:1]" + chain + "-[OH:12]." + recover,
            "2,2-Dimethoxypropane, mild catalytic acid under dry conditions. "
            "Reversible exchange releases two methanols. Check hydrolysis "
            "and competing acid-sensitive groups. "
            + ("Boc retention is conditional; check cleavage and competing phenol capture."
               if amino else "Check diol rearrangement and incomplete cyclization."),
            (feed, _DMP), (product, "CO", "CO"),
        )


def _restrictions():
    common = {
        "charge": "[!+0]", "isotopic H": "[#1;!0*]", "silyl group": "[Si]",
        "epoxide or peroxide": "[$([O;r3]),$(OO)]", "thiol or sulfide": "[SH,SX2]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "acid or acid halide": "[C,S](=O)[OH,F,Cl,Br,I]",
        "alkyl halide": "[CX4][Cl,Br,I]", "basic aromatic nitrogen": "[n]",
        "acetal on substrate": "[OH].[O,N][CX4]O",
    }
    return {
        _REDUCE: {**common, "second ester": "[#6]C(=O)O[#6].[#6]C(=O)O[#6]",
                  "activated acyl": "C(=O)OC=O", "imide": "O=CNC=O",
                  "nitrile": "C#N", "other amine": "[N;!$(NC=O)]",
                  "strained lactam": "[N;r4]C=O", "alkene": "C=C"},
        _LOSS: {**common, "additional ester": "[#6]C(=O)O[#6].[#6]C(=O)O[#6].[#6]C(=O)O[#6]",
                "protic group": "[OH,NH,NH2,nH]", "carbamate": "NC(=O)O",
                "activated acyl": "C(=O)OC=O", "nitrile": "C#N"},
        _DAST: {**common, "multiple OH": "[OH].[OH]",
                "unprotected or primary amide N": "[N;!$(NS(F)(F)F);!$(NC(=O)O[#6]);!$([NH0]C(=O)[#6])]",
                "acid-labile ester": "C(=O)OC(C)(C)C", "alkene": "C=C"},
        _OXAZ: {**common, "multiple alcohols": "[OH]C.[OH]C",
                "additional nitrogen": "N.N", "additional carbonyl": "C=O.C=O",
                "multiple phenols": "[OH]c.[OH]c"},
        **{name: {**common, "extra OH": "[OH].[OH].[OH]", "amine": "N",
                  "acid-labile ester": "C(=O)OC(C)(C)C"} for name in _DIOLS},
    }
