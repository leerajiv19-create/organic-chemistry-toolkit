"""Intermolecular Mukaiyama–Mannich addition to preformed aldimines."""

_MANNICH = "aldimine addition with a trimethylsilyl enol ether"
_STEPS = (_MANNICH,)


def _families():
    # The enol oxygen remains on the ketone. Only terminal acyclic donors
    # and endocyclic five/six-membered donors have a finite stereo-free cut.
    imine = "[CH;D2;+0;$(C-[#6]):1]=!@[N;X2;D2;+0;$(N-[CX4,c]):2]"
    tms = "[Si;D4;+0]([CH3])([CH3])[CH3]"
    ether = ("[O;D2;+0:3](-" + tms + ")-[C;X3;+0;$(C-[#6]):4]"
             "=[C;+0;$([CH2]=!@C),$([CH;r5,r6;R1]=@[C;r5,r6;R1]):5]")
    product = ("[NH;D2;+0;$(N-[CX4,c]):2]-!@[CH;D3;+0;$(C(-[#6])-[#6]):1]"
               "-!@[C;+0;$([CH2;R0]-C=O),$([CH;r5,r6;R1]@[C;r5,r6;R1]=O):5]"
               "-[C;X3;+0;$(C(-[#6])-[#6]):4]=[O;D1;+0:3]")
    yield (
        _MANNICH,
        imine + "." + ether + ">>[NH:2]-[CH:1]-[C:5]-[C:4]=[O:3]",
        product + ">>[CH:1]=[NH0:2].[O:3](-[Si](C)(C)C)-[C:4]=[C:5]",
        "Form and dry the aldimine first. Activate the imine with a suitable "
        "Lewis acid, add the trimethylsilyl enol ether, then aqueous workup. "
        "The enol carbon attacks the imine carbon. Silicon residues omitted. "
        "Hydrolysis competes. No imine geometry or new face preference implied.",
        ("CN=Cc1ccccc1", "C=C(C)O[Si](C)(C)C"), ("CC(=O)CC(NC)c1ccccc1",),
    )


def _restrictions():
    return {_MANNICH: {
        "charged partner": "[!+0]",
        "protic site": "[NH,NH2,nH,OH,SH]",
        "additional imine": "C=N.C=N",
        "competing carbonyl": "C=O",
        "epoxide": "[O;r3]",
        "additional silyl ether": "O[Si].O[Si]",
        "tethered enol ether and imine": "C=N.C=CO[Si]",
        "tertiary amine": "[NX3;H0;!$(N=*)]",
    }}
