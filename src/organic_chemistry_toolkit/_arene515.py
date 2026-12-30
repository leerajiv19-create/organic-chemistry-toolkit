"""Activated azine capture and chlorosulfonation of linked arenes."""

_CAPTURE = tuple(f"aminophenol capture of an activated {x}azine" for x in ("chloro", "fluoro"))
_SULFONYL = "chlorosulfonation of a biphenyl or aryl azinyl ether"
_STEPS = (*_CAPTURE, _SULFONYL)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES
    from ._transfer480 import _SO2CL

    ipso = _activated_ipso(*_AZINE_SITES)
    free = "[NH2,OH;D1;+0;$(*-c1ccccc1)"
    donor = f"({free}:1].{free}:9])"
    bound = "[NH,OH0;D2;+0;$(*-c1ccccc1):1]"
    for name, x in zip(_CAPTURE, ("Cl", "F")):
        # Map 1 is the donor; map 9 remains on the same molecule. The
        # existing azine site query uses map 1, so remap the ipso atom.
        site = ipso.replace(":1]", ":3]")
        yield (
            name, site + f"-[{x}:2]." + donor + f">>([c:3]-[*:1].[*:9]).[{x}H:2]",
            "(" + site + "-!@" + bound + f".{free}:9])>>[c:3]{x}.([*:1].[*:9])",
            "Limiting haloazine with excess aminophenol in a polar medium. Compare "
            "neutral amine attack under mild acid scavenging conditions with phenoxide "
            "attack under stronger base. Model one substitution ortho or para to "
            "azine N. Check further substitution; HX is formal. No site ranking.",
            (x + "c1ccncc1", "Nc1ccc(O)cc1"), ("Oc1ccc(Nc2ccncc2)cc1", x),
        )
    # Enumerate every free position on each nonfused benzene ring.
    # The azine ring itself is outside this electrophilic model.
    links = ("-c2ccccc2", "-O-c2[nH0][c,n][c,n][c,n][c,n]2",
             "-O-c2[c,n][c,n][nH0][c,n][c,n]2")
    patterns = [f"$(c1{'c' * i}c({link}){'c' * (4-i)}1)"
                for link in links for i in range(5)]
    ring = ";R1;" + ",".join(patterns) + ":1]"
    yield (
        _SULFONYL, "[cH" + ring + ".[OH:6]-" + _SO2CL +
        ">>[cH0:1]-[S:2](=[O:3])(=[O:4])-[Cl:5].[OH2:6]",
        "[cH0" + ring + "-" + _SO2CL + ">>[cH:1].O-" + _SO2CL,
        "Excess chlorosulfonic acid. Compare benzene sites without ranking. "
        "Allow for protonation of basic nitrogens, ether cleavage, sulfonic acid "
        "formation and multiple substitution. Water is a formal balance only.",
        ("c1ccc(-c2ccccc2)cc1", "O=S(=O)(O)Cl"), ("O=S(=O)(Cl)c1ccc(-c2ccccc2)cc1", "O"),
    )


def _restrictions():
    common = {"charge": "[!+0]", "explicit hydrogen": "[#1]", "alkyl halide": "[CX4][Cl,Br,I]",
              "epoxide": "[O;r3]", "carbonyl": "C=O", "thiol": "[SH]", "alkene": "C=C",
              "alkyne": "C#C", "other NH": "[NH,nH]"}
    return {
        **{name: {**common, "multiple amines": "[NH2].[NH2]", "multiple OH": "[OH].[OH]",
                  "amino or hydroxy azine": "[NH2,OH].n", "sulfonyl halide": "S(=O)[F,Cl,Br]",
                  "other electrophile on donor": "[NH2].c[Cl,F]"}
           for name in _CAPTURE},
        _SULFONYL: {**common, "fused ring": "[R2,R3]", "primary amine": "[NH2]",
                    "other sulfur": "c.[#16]", "other oxygen": "c.[O;!$(O(-c)-c)]",
                    "acid-sensitive nitrogen": "[N;!$(N(-c)(-[CX4])-[CX4])]",
                    "other element": "[!#6;!#7;!#8;!#9;!#16;!#17;!#35;!#53]"},
    }
