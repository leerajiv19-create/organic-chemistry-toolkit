"""Explicit pyridine oxidation, Boekelheide rearrangement and imidate capture."""

_OXIDATION = "pyridine N-oxidation with mCPBA"
_BOEKELHEIDE = "Boekelheide rearrangement of a 2-alkylpyridine N-oxide with acetic anhydride"
_IMIDATES = tuple(f"benzimidazole formation from an ortho-phenylenediamine and {arm} imidate"
                  for arm in ("methyl", "ethyl"))
_STEPS = (_OXIDATION, _BOEKELHEIDE, *_IMIDATES)


def _families():
    acyl = "-[C:4](=[O:5])-[c:6]1:[cH:7]:[c:8](-[Cl:9]):[cH:10]:[cH:11]:[cH:12]:1"
    yield (
        _OXIDATION,
        "[n;D2;H0;+0;$(n1ccccc1):1].[OH:2]-[O:3]" + acyl +
        ">>[n+:1]-[O-;H0:2].[OH:3]" + acyl,
        "[n+;D3;$(n1ccccc1):1]-[O-;D1:2]>>[n+0:1].[OH+0:2]OC(=O)c1cc(Cl)ccc1",
        "Use one equivalent of mCPBA, then separate m-chlorobenzoic acid. The terminal "
        "peroxy oxygen transfers to pyridine nitrogen. Check protonation and competing oxidation.",
        ("Cc1ccccn1", "OOC(=O)c1cc(Cl)ccc1"), ("Cc1cccc[n+]1[O-]", "OC(=O)c1cc(Cl)ccc1"),
    )
    # Show the entire pyridine cycle so the side chain must be on that ring.
    ring = "1:[c:11]:[c:12]:[c:13]:[c:14]:[c:3]:1-"
    acetyl = "[C:5](=[0O:6])-[CH3:7]"
    yield (
        _BOEKELHEIDE,
        "[0O-;D1:2]-[n+;D3:1]" + ring + "[CX4;+0;H2,H3;!$(C-[!#6]):4]."
        "[CH3:10]-[C:9](=[0O:15])-[0O:8]-" + acetyl +
        ">>[n+0:1]" + ring + "[C:4]-[O+0:2]-" + acetyl + ".[OH:8]-[C:9](=[O:15])-[CH3:10]",
        "[n;D2;H0;+0:1]" + ring + "[CX4;+0;H1,H2;!$(C(-O)-[!#6]):4]-[0O:2]-" + acetyl +
        ">>[O-:2]-[n+:1]" + ring + "[C:4].CC(=O)O-" + acetyl,
        "Heat the N-oxide with acetic anhydride. O-acylation and benzylic deprotonation "
        "lead to acetoxylation. Isolate before hydrolysis. Compare ortho CH3 and CH2 sites; "
        "no site or face preference. Mapping the N-oxide oxygen to the ester linkage "
        "is formal bookkeeping only; oxygen isotope routing is unresolved.",
        ("Cc1cccc[n+]1[O-]", "CC(=O)OC(C)=O"), ("CC(=O)OCc1ccccn1", "CC(=O)O"),
    )
    for name, tail, arm in zip(_IMIDATES, ("C", "CC"), ("[CH3:8]", "[CH2:8]-[CH3:9]")):
        yield (
            name,
            "[NH2;D1;+0:1]-[c;$(c1ccccc1):2]:[c:3]-[NH2;D1;+0:4]."
            "[CX3;R0;+0;H1,$(C-[#6]):5](=[NH;D1;+0:6])-[O;D2;+0:7]-" + arm +
            ">>[nH:1]1:[c:2]:[c:3]:[nH0:4]:[c:5]:1.[NH3:6].[OH:7]-" + arm,
            "[nH;R1;+0:1]1:[c;$(c1ccccc1):2]:[c:3]:[n;D2;R1;+0:4]:[c;R1;H1,$(c-[#6]):5]:1"
            ">>[NH2:1]-[c:2]:[c:3]-[NH2:4].[C:5](=N)O" + tail,
            "Warm the free ortho-diamine with the neutral imidate, then neutralize. "
            "Both ring nitrogens come from the diamine; imidate carbon becomes C2. "
            "Alcohol and ammonia are formal coproducts. Check hydrolysis and incomplete "
            "cyclization. N-H tautomer drawings do not establish a preference.",
            ("Nc1ccccc1N", "CC(=N)O" + tail), ("Cc1nc2ccccc2[nH]1", "N", tail + "O"),
        )


def _restrictions():
    common = {"acyl halide": "C(=O)[F,Cl,Br,I]", "thiol": "[SH]", "epoxide": "[O;r3]"}
    condensation = {**common, "charge": "[!+0]", "carbonyl": "C=O", "additional amine": "[NH2].[NH2].[NH2]",
                    "secondary amine": "[NH;X3]", "amino imidate": "[NH2].C=N", "multiple imidates": "C=N.C=N",
                    "alkyl halide": "[CX4][Cl,Br,I]"}
    return {
        _OXIDATION: {**common, "charge": "[!+0]", "other basic N": "[N;!$(N#C)]",
                     "multiple ring nitrogens": "n.n", "oxidizable sulfur": "[SX2,SX3,s]",
                     "alkene or alkyne": "C=,#C", "ketone": "[#6]C(=O)[#6]", "aldehyde": "[CH]=O"},
        _BOEKELHEIDE: {**common, "other charge": "[!+0;!$([n+]-[O-]);!$([O-]-[n+])]",
                       "additional N-oxide": "[n+][O-].[n+][O-]", "competing acylation": "[OH,NH,NH2,nH]",
                       "peroxide": "OO"},
        **{name: condensation for name in _IMIDATES},
    }
