"""Separate dehydration and carbon addition to an N-sulfinyl aldimine."""

_FORM = "N-sulfinyl aldimine formation from sulfinamide and aldehyde"
_ADD = "Grignard addition to N-sulfinyl aldimine"
_STEPS = (_FORM, _ADD)


def _families():
    # Query through N: sulfur and its entire neighbor list survive both edits.
    sulfinyl = "$(N-[S;D3;H0;+0](=[O;D1;+0])-[#6])"
    carbon = "[CH;D2;+0;$(C-[#6]):2]"
    imine = f"[N;D2;H0;+0;{sulfinyl}:1]=!@{carbon}"
    auxiliary = "CC(C)(C)[S@](N)=O"
    intermediate = "CC(C)(C)[S@](N=CC)=O"
    yield (
        _FORM,
        f"[NH2;D1;+0;{sulfinyl}:1].{carbon}=[O;D1;+0:3]"
        ">>[NH0:1]=[CH:2].[OH2:3]",
        imine + ">>[NH2:1].[CH:2]=O",
        "Condense free sulfinamide with one aldehyde under dry conditions "
        "using titanium(IV) ethoxide. Water is the formal dehydration product. "
        "Isolate and dry the aldimine before adding organometallic reagent; "
        "residual aldehyde competes. No C=N geometry assigned.",
        (auxiliary, "CC=O"), (intermediate, "O"),
    )

    # Avoid stereogenic organomagnesium centers. Either carbon arm can be
    # disconnected if it fits the donor scope; replay checks the actual stock.
    donor = "[CH3,$([CH2]-[#6]),c;+0:4]"
    yield (
        _ADD,
        imine + f".{donor}-[Mg;D2;+0]-[Cl,Br,I;D1;+0]"
        ">>[NH:1]-[CH:2]-[*:4]",
        f"[NH;D2;+0;{sulfinyl}:1]-!@[CH;D3;+0;$(C(-[#6])-[#6]):2]-!@{donor}"
        ">>[NH0:1]=[CH:2].[*:4]-[Mg]Br",
        "Add the explicit Grignard reagent in dry ether or THF at low "
        "temperature, then quench with aqueous ammonium chloride to protonate "
        "nitrogen. Magnesium salts omitted. Avoid strong acid that cleaves "
        "the auxiliary. Sulfur configuration alone does not establish the "
        "attacked face; the new carbon configuration is unspecified.",
        (intermediate, "CC[Mg]Br"), ("CC(C)(C)[S@](NC(C)CC)=O",),
    )


def _restrictions():
    common = {
        "charged partner": "[!+0]",
        "protic group": "[OH,SH,nH,CH1X2,PH,PH2,SiH,SiH2,SiH3]",
        "epoxide": "[O;r3]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "conjugated electrophile": "C=CC=[O,N]",
        "peroxide": "OO",
        "nitrile or thiocarbonyl": "[$(C#N),$(C=S)]",
    }
    return {
        _FORM: {**common, "other NH": "[N;!H0;!$([NH2]S(=O)[#6])]",
                "multiple amino sites": "[NH2].[NH2]",
                "amino aldehyde": "[NH2].C=O",
                "multiple carbonyls": "C=O.C=O",
                "imine or organometallic": "[$(C=N),Mg,Li]"},
        _ADD: {**common, "protic nitrogen": "[N;!H0]",
               "carbonyl": "C=O", "multiple imines": "C=N.C=N",
               "imine on donor": "C=N.[Mg]", "multiple donors": "[Mg].[Mg]",
               "halogen exchange": "[#6][Br,I]"},
    }
