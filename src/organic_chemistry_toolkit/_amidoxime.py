"""Net amidoxime formation and 3,5-disubstituted 1,2,4-oxadiazole closure."""

_AMIDOXIME = "amidoxime formation from nitrile and hydroxylamine"
_CLOSURE = "1,2,4-oxadiazole formation with an acyl chloride"
_STEPS = (_AMIDOXIME, _CLOSURE)

# Map numbers 1 through 5 follow ring numbering. Only carbon substituents
# at C3 and C5: exclude cyanamides, chloroformates and carbamoyl chlorides.
_SITE = "[OH;D1;+0:1]-[N;D2;H0;+0:2]=[C;D3;+0;$(C-[#6]):3]-[NH2;D1;+0:4]"
_OPEN = "[OH:1]-[NH0:2]=[C:3]-[NH2:4]"
_ESTERS = tuple(f"1,2,4-oxadiazole from {form} and {alkyl} ester"
                for alkyl in ("methyl", "ethyl")
                for form in ("amidoxime", "N-hydroxyamidine tautomer"))


def _cut(c5=None):
    carbon = "c;R1;D3;+0;$(c-!@[#6])"
    return f"[o;D2;+0:1]1:[n;D2;+0:2]:[{carbon}:3]:[n;D2;+0:4]:[{c5 or carbon}:5]:1"


def _families():
    yield (
        _AMIDOXIME,
        "[C;D2;+0;$(C-[#6]):3]#[N;D1;+0:4].[NH2;D1;+0:2]-[OH;D1;+0:1]>>" + _OPEN,
        _SITE + ">>[C:3]#[NH0:4].[NH2:2]-[OH:1]",
        "Free hydroxylamine in aqueous ethanol, warm, then isolate. N attacks "
        "the nitrile carbon; a pi pair shifts to nitrile N. Solvent proton relays "
        "and tautomerization give R-C(=N-OH)-NH2 (both net N-H transfers to "
        "nitrile N). E/Z unresolved; compare hydrolysis and O attack.",
        ("CCC#N", "NO"), ("CCC(N)=NO",),
    )
    yield (
        _CLOSURE,
        _SITE + ".[C;D3;+0;$(C-[#6]):5](=[O;D1;+0:6])-[Cl;D1;+0:7]"
        ">>[oH0:1]1:[nH0:2]:[c:3]:[nH0:4]:[c:5]:1.[OH2:6].[ClH:7]",
        _cut() + ">>" + _OPEN + ".[C:5](=O)Cl",
        "Dry tertiary base and acyl chloride, then heat for cyclodehydration. "
        "Net model: amidoxime O acylation displaces chloride; amino N attacks "
        "C5 and proton transfers release the carbonyl oxygen as water. HCl "
        "counts the OH proton and chloride before base capture. Compare N "
        "acylation, hydrolysis and stalled O-acyl intermediates; closure "
        "assumes accessible geometry.",
        ("CCC(N)=NO", "CC(=O)Cl"), ("CCc1noc(C)n1", "O", "Cl"),
    )


def _ester_families():
    # Distinguish the two actual stock graphs. Neither is silently
    # substituted for the other when a reverse cut is replayed.
    names = iter(_ESTERS)
    for tail, query in (("C", "[CH3:8]"), ("CC", "[CH2:8]-[CH3:9]")):
        for site, restored, example in (
            (_SITE, _OPEN, "CC(N)=NO"),
            ("[OH;D1;+0:1]-[NH;D2;+0:2]-[C;D3;+0;$(C-[#6]):3]=[NH;D1;+0:4]",
             "[OH:1]-[NH:2]-[C:3]=[NH:4]", "CC(=N)NO"),
        ):
            yield (
                next(names),
                site + ".[C;D3;+0;$(C-[#6]):5](=[O;D1;+0:6])-[O;D2;+0:7]-" + query +
                ">>[oH0:1]1:[nH0:2]:[c:3]:[nH0:4]:[c:5]:1.[OH2:6].[OH:7]-" + query,
                _cut() + ">>" + restored + ".[C:5](=O)O" + tail,
                "Assume accessible amidoxime tautomer and geometry. Base-promoted O-acylation "
                "with the ester, then heat for cyclodehydration and neutralize. The alkoxy "
                "group leaves as alcohol after workup; carbonyl oxygen leaves in water. "
                "Compare N-acylation, hydrolysis and incomplete closure.",
                (example, "CCC(=O)O" + tail), ("Cc1noc(CC)n1", "O", "O" + tail),
            )


def _restrictions():
    common = {
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "epoxide": "C1CO1",
        "isocyanate or isothiocyanate": "N=C=[O,S]",
        "alkyl substitution site": "[CX4;H1,H2,H3][Cl,Br,I]",
        "free thiol": "[SH,S-]",
    }
    return {
        **{name: {
            **common, "extra carbonyl": "C=O.C=O",
            "carbonyl on amidoxime": "[OH]N.C=O",
            "additional N-OH": "[OH]N.[OH]N",
            "other hydroxy group": "[OH,O-;!$(O-N)]",
            "other free amine": "[NX3;H1,H2;!$([NH2]C(=N[OH])-[#6]);!$([NH]([OH])C=[NH])]",
            "pyrrolic NH": "[nH]", "activated alkene": "C=C-C=O",
        } for name in _ESTERS},
        _AMIDOXIME: {
            **common, "multiple nitriles": "C#N.C#N",
            "aldehyde or ketone": "[CX3;!$(C(=O)[!#6])]=O",
            "acyl substitution site": "C(=O)[O,F,Cl,Br,S]",
            "activated alkene": "C=C-C#N",
        },
        _CLOSURE: {
            **common, "multiple amidoximes": "NC=NO.NC=NO",
            "multiple acyl halides": "C(=O)[F,Cl,Br].C(=O)[F,Cl,Br]",
            "acyl halide on amidoxime": "NC=NO.C(=O)[F,Cl,Br]",
            "other hydroxy group": "[OH,O-;!$(O-N=C(-[NH2])-[#6])]",
            "other free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S]);!$([NH2]C(=N[OH])-[#6])]",
            "pyrrolic NH": "[nH]",
            "aldehyde or ketone": "[CX3;!$(C(=O)[!#6])]=O",
        },
    }
