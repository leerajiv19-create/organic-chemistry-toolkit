"""Remote carboxyl groups during nitrile capture and net oxadiazole closure."""

from ._amidoxime import _OPEN, _SITE, _cut

_ADDITION = "hydroxylamine addition to a cyanobenzoic acid or ester"
_SUBSTITUTION = "hydroxamate formation from a cyanobenzoate"
_OTHER_SITE = {_ADDITION: _SUBSTITUTION, _SUBSTITUTION: _ADDITION}
_CLOSURES = tuple(f"1,2,4-oxadiazole from {form} and {acid} anhydride"
                  for acid in ("acetic", "propionic")
                  for form in ("amidoxime", "N-hydroxyamidine tautomer"))
_STEPS = (*_OTHER_SITE, *_CLOSURES)


def _remote(group):
    # The two substituents must be meta or para on the same benzene.
    return f"[$(c1cc({group})ccc1),$(c1ccc({group})cc1):11]"


def _families():
    arm = "$([CH3]),$([CH2][CH3])"
    aryl = _remote(f"C(=O)[$([OH]),$(O-[{arm}])]")
    hydroxylamine = "[NH2;D1;+0:2]-[OH;D1;+0:1]"
    tautomer = "[OH:1]-[NH:2]-[C:3]=[NH:4]"
    site = "[OH;D1;+0:1]-[NH;D2;+0:2]-[C;D3;+0;$(C-[#6]):3]=[NH;D1;+0:4]"
    yield (
        _ADDITION,
        aryl + "-[C;D2;+0:3]#[N;D1;+0:4]." + hydroxylamine +
        ">>[*:11]-[C:3](=[NH:4])-[NH:2]-[OH:1]",
        aryl + "-[C:3](=[NH;D1:4])-[NH;D2:2]-[OH;D1:1]"
        ">>[*:11]-[C:3]#[NH0:4].[NH2:2]-[OH:1]",
        "Allow enough base for the acid and free hydroxylamine in aqueous alcohol. "
        "Warm, then acidify and isolate. N attacks the nitrile carbon; proton transfer "
        "gives the N-hydroxyamidine drawing. E/Z and tautomer populations unresolved. "
        "Compare hydroxamate formation and hydrolysis if an ester is present.",
        ("N#Cc1ccc(C(=O)O)cc1", "NO"), ("N=C(NO)c1ccc(C(=O)O)cc1",),
    )
    yield (
        _SUBSTITUTION,
        _remote("C#N") + f"-[C:5](=[O:6])-[O;D2;+0:7]-[{arm}:8]." +
        hydroxylamine + ">>[*:11]-[C:5](=[O:6])-[NH:2]-[OH:1].[OH:7]-[*:8]",
        None,
        "Competing N attack at the ester carbonyl and alcohol loss after proton "
        "transfer. Show the hydroxamic acid before further nitrile reaction.",
        ("COC(=O)c1ccc(C#N)cc1", "NO"), ("N#Cc1ccc(C(=O)NO)cc1", "CO"),
    )
    names = iter(_CLOSURES)
    for tail, query in (("C", "[CH3;D1]"), ("CC", "[CH2;D2][CH3;D1]")):
        carbon = f"[C;D3;+0;$(C-{query}):5]"
        other = f"[C;D3;+0;$(C-{query}):8]"
        for pattern, opening, example in ((_SITE, _OPEN, "CCC(N)=NO"), (site, tautomer, "CCC(=N)NO")):
            yield (
                next(names),
                pattern + "." + carbon + "(=[O;D1:6])-[O;D2;+0:7]-" + other + "(=[O;D1:9])"
                ">>[oH0:1]1:[nH0:2]:[c:3]:[nH0:4]:[c:5]:1.[OH2:6].[OH:7]-[C:8](=[O:9])",
                _cut(f"c;R1;D3;+0;$(c-{query})")
                + ">>" + opening + ".[C:5](=O)OC(=O)" + tail,
                "Heat with symmetric anhydride in the matching acid, then aqueous workup. "
                "Assume accessible amidoxime geometry and tautomerization. Net O-acylation "
                "then amino N attack gives the ring after dehydration. Compare N-acylation, "
                "incomplete closure and transient mixed anhydride formation at a free acid. "
                "Check survival of any tertiary amide; its oxygen may also be acylated.",
                (example, tail + "C(=O)OC(=O)" + tail),
                ("CCc1noc(" + tail + ")n1", "O", tail + "C(=O)O"),
            )


def _restrictions():
    common = {
        "charged site": "[!+0]", "free thiol or alcohol": "[SH,OH;!$(ON);!$(OC=O)]",
        "acyl halide": "C(=O)[F,Cl,Br]", "substitution site": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "activated alkene": "C=C-C=O", "isocyanate": "N=C=[O,S]", "sulfonyl halide": "S(=O)(=O)[Cl,Br,F]",
    }
    return {
        **{name: {**common, "multiple carbonyls": "C=O.C=O", "multiple nitriles": "C#N.C#N",
                  "other NH": "C#N.[NH,NH2,nH]"} for name in _OTHER_SITE},
        **{name: {**common, "additional N-OH": "[OH]N.[OH]N", "nitrile": "C#N",
                  "other NH": "[nH,NH,NH2;!$([NH2]C(=N[OH])-[#6]);!$([NH]([OH])C=[NH]);!$([NH]=C(N[OH])-[#6])]",
                  "other carbonyl": "N[OH].[C;!$(C(=O)[OH]);!$(C(=O)O[CH3]);!$(C(=O)O[CH2][CH3]);"
                                    "!$(C(-[#6])(=O)-!@N([CX4])[CX4])]=O",
                  "multiple substrate carbonyls": "N[OH].C=O.C=O",
                  "ortho cyclization": "N~C-c1c(C(=O)O)cccc1"} for name in _CLOSURES},
    }
