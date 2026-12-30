"""Net methyl ether cleavage followed by a specific lactam tautomer draw."""

_STEPS = tuple(f"{pos}-methoxypyridine demethylation to {pos}-pyridone" for pos in (2, 4))


def _families():
    for name, ring, middle, example, result in (
        (_STEPS[0], "c1ncccc1", "", "COc1ccccn1", "O=c1cccc[nH]1"),
        (_STEPS[1], "c1ccncc1", "[c:5]:[c:6]:", "COc1ccncc1", "O=c1cc[nH]cc1"),
    ):
        # R1 and aromatic bonds keep the path to N on the same ring.
        center = f"[c;R1;+0;$({ring}):3]:"
        path = center + middle.replace("[c:", "[c;R1;+0:")
        ether = "[CH3;D1;+0:1]-[O;D2;+0:2]-" + path + "[nH0;D2;R1;+0:4]"
        lactam = "[O;D1;+0:2]=" + path + "[nH;D2;R1;+0:4]"
        yield (
            name, ether + ">>[O:2]=[c:3]:" + middle + "[nH:4].[CH3:1]Br",
            lactam + ">>C[O:2]-[c:3]:" + middle + "[nH0:4]",
            "BBr3 in dry dichloromethane, then careful aqueous workup and neutralization. "
            "Allow for binding by basic nitrogens. Formal methyl bromide accounts for "
            "the departing methyl. Draw the hydroxy tautomer as the lactam after "
            "proton transfer; the equilibrium depends on the medium.",
            (example,), (result, "CBr"),
        )


def _restrictions():
    return {name: {
        "other ether": "[CX4]O[c,CX4].[CX4]O[c,CX4]",
        "ester or carbamate": "C(=O)O[CX4]", "silyl ether": "O[Si]",
        "epoxide": "[O;r3]", "free alcohol": "[CX4][OH]",
        "acid-sensitive enamine": "[NX3;!$(NC=O)]-C=C",
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
    } for name in _STEPS}
