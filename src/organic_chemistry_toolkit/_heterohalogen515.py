"""Electrophilic monohalogenation of furans and donor-activated azines."""
from ._halogen502 import _HALOGENS

_STEPS = tuple(f"furan or donor-activated azine {kind} with {reagent}"
               for _, kind, reagent in _HALOGENS)


def _families():
    # A pyridine-like N must be meta to the site. An exocyclic donor
    # must be ortho or para. Two meta N atoms allow pyrimidine C5.
    donor = "[$([NH2]),$([NH](-[#6])-[#6]),$([NX3](-[#6])(-[#6])-[#6]),$(O-[CX4,c])]"
    patterns = ["c1ccco1", "c1ccoc1"]
    for left, right in (("n", "c"), ("c", "n"), ("n", "n")):
        for position in (1, 3, 5):
            atoms = ["c1", "c", left, "c", right, "c"]
            if position == 5:
                atoms[5] += "1"
            atoms[position] += f"(-{donor})"
            patterns.append("".join(atoms) + ("" if position == 5 else "1"))
    # C3 and C5 of a 2-pyridone are activated by the lactam system.
    patterns.extend(("c1c(=O)nccc1", "c1cnc(=O)cc1"))
    site = ";R1;+0;" + ",".join(f"$({p})" for p in patterns) + ":1]"
    for name, (x, _, reagent) in zip(_STEPS, _HALOGENS):
        yield (
            name,
            "[cH" + site + ".[N;D3;+0;$(N1C(=O)[CH2][CH2]C1=O):2]-[" + x + ";D1;+0:3]"
            ">>[cH0:1]-[" + x + ":3].[NH:2]",
            "[cH0" + site + "-[" + x + ";D1;+0:3]>>[cH:1].[" + x + ":3]N1C(=O)CCC1=O",
            f"Use limiting {reagent} under mild polar conditions without radical initiation. "
            "Compare furan positions, donor-activated azine sites and pyridone C3/C5. "
            "Check protonation, N-halogenation, competing arenes, oxidation or opening "
            "of furans and further substitution. No regioselectivity assumed.",
            ("Nc1ccccn1", "O=C1CCC(=O)N1" + x),
            ("Nc1ccc(" + x + ")cn1", "O=C1CCC(=O)N1"),
        )


def _restrictions():
    return {name: {
        "charge": "[!+0]", "explicit hydrogen": "[#1]",
        "oxidation or addition": "[$(C=C),$(C#C),$([CH]=O),$(OO),SX2,SH]",
        "free aliphatic amine": "[NX3;!$(Nc);!$(NC=O)]",
        "competing ring": "[s,nH,$(n1cccc1)]",
        "activated acyl site": "[C,S](=O)[Cl,Br,I,F]",
        "enolizable ketone": "[CX4;!H0]C(=O)[#6]",
        "phenol": "c[OH]",
    } for name in _STEPS}
