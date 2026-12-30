"""Alternative proton placements after condensation of amidine and beta-keto ester."""

_STEPS = ("amidine condensation to a pyrimidin-4-one (N3-H)",
          "amidine condensation to a pyrimidin-4-one (N1-H)",
          "amidine condensation to a 5-substituted hydroxypyrimidine")


def _families():
    # Both terminal nitrogens may occupy either position after proton transfer.
    amidine = "[N;D1;H1,H2;+0:1]~[C;$(C(=[NH])[NH2]);$(C-[#6]),$([CH]):2]~[N;D1;H1,H2;+0:3]"
    for i, name in enumerate(_STEPS):
        alpha = "[CH;$(C(-[#6])(-[#6])-[#6]):7]" if i == 2 else "[CX4;H1,H2;!$(C-[!#6]):7]"
        ester = "[#6:4]-[C:5](=[O:6])-" + alpha + "-[C:8](=[O:9])-!@[O;D2;+0:10]-[CX4:11]"
        oxygen = "-[OH:9]" if i == 2 else "=[O:9]"
        ring = (f"[nH{int(i == 1)}:1]1:[c:2]:[nH{int(i == 0)}:3]:[c:8]({oxygen})"
                ":[c:7]:[c:5]:1-[*:4]")
        yield (
            name, amidine + "." + ester + ">>" + ring + ".[OH2:6].[OH:10]-[C:11]",
            None,
            "Free amidine and beta-keto ester under basic conditions, then neutralize. "
            "The ketone oxygen leaves in water and the ester alkoxy group leaves as "
            "alcohol. Compare ester hydrolysis and enolization. The original alpha "
            "configuration is lost; no tautomer preference or oxygen exchange modeled.",
            ("CC(=N)N", "CCOC(=O)C1CCCCC1=O"),
            (("Cc1nc2c(CCCC2)c(=O)[nH]1", "Cc1[nH]c2c(CCCC2)c(=O)n1",
              "Cc1nc2c(CCCC2)c(O)n1")[i], "CCO", "O"),
        )


def _restrictions():
    shared = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "additional electrophile": "[$([CX4][Cl,Br,I]),$(C(=O)[Cl,Br]),$([O;r3])]",
        "free acid or thiol": "[OH,SH]", "aldehyde": "[CH]=O",
        "carbonyl on amidine": "N=C.C=O", "multiple esters": "C(=O)O.C(=O)O",
        "additional ketone": "[#6]C(=O)[#6].[#6]C(=O)[#6]",
        "competing NH": "[NH,NH2,nH].[NH,NH2,nH].[NH,NH2,nH]",
        "NH on ester": "[NH,NH2,nH].C(=O)O",
    }
    return {name: shared.copy() for name in _STEPS}
