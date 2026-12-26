"""Formal double alkylation of benzene or alkylbenzenes by a ditertiary dichloride."""

_STEPS = tuple(f"double Friedel-Crafts annulation with a 1,{n}-dichloride" for n in (3, 4))

# The other four aromatic atoms retain their substituents. Both orientations
# of each free edge are needed when the ends of the tether differ.
# A single halo substituent is conditional on an activating alkyl group
# elsewhere on this benzene. Avoid extending the rule to halobenzene alone.
_HALO = ",".join(f"$(c(-[F,Cl,Br]){path}-[CX4;!R])" for path in (":c", ":c:c", ":c:c:c"))
_RIM = ":".join(f"[c;R1;+0;H1,$(c-[CX4;!R]),{_HALO}]" for _ in range(4))
_ARENE = f"[cH;R1;+0;$([cH]1:[cH]:{_RIM}:1):1]:[cH;R1;+0:2]"
_FUSED = f"[c;R2;+0;$([c]1:[c;R2]:{_RIM}:1):1]1:[c;R2;+0:2]"


def _families():
    # Reactant-only @ tells RDKit to erase local configuration on ionization
    # (non-chiral matching). Leave the two alkyl branches on each end in place.
    end = "C@;X4;H0;+0;$(C(-!@[CX4;!R])(-!@[CX4;!R])-[CX4])"
    for i, name in enumerate(_STEPS):
        bridge = "[CH2:5]" + ("[CH2:6]" if i else "")
        donor = (f"[Cl;D1;+0:7]-[{end};!R:3]-{bridge}-"
                 f"[{end};!R:4]-[Cl;D1;+0:8]")
        ring = f"[cH0:1]1:[cH0:2]-[C:3]{bridge}[C:4]-1"
        cut = f"{_FUSED}-[{end};R1:3]{bridge}[{end};R1:4]-1"
        spacer = "C" * (i + 1)
        yield (
            name,
            f"{_ARENE}.{donor}>>{ring}.[ClH:7].[ClH:8]",
            f"{cut}>>[cH:1]:[cH:2].Cl[C:3]{bridge}[C:4]Cl",
            "Anhydrous AlCl3; net arene alkylation then adjacent intramolecular "
            f"capture to form a {5 + i}-membered ring, releasing two HCl. Benzene "
            "or alkylbenzenes; a single aryl halide can deactivate the ring. "
            "Sites and orientations unranked; no stereo "
            "assignment at ionizing centers. Elimination, rearrangement, single "
            "substitution and intermolecular alkylation compete.",
            ("c1ccccc1", f"CC(C)(Cl){spacer}C(C)(C)Cl"),
            (f"CC1(C){spacer}C(C)(C)c2ccccc21", "Cl", "Cl"),
        )


def _restrictions():
    return {name: {
        "atom outside hydrocarbon/halide scope": "[!#6;!#1;!#9;!#17;!#35]",
        "charged group": "[!+0]",
        "unsaturated side chain": "C=,#C",
        "additional aliphatic ring": "[C;R]",
        "extra chlorine": "Cl.Cl.Cl",
        "additional aryl halide": "c-[F,Cl,Br].c-[F,Cl,Br]",
        "aliphatic fluoride or bromide": "C-[F,Br]",
        "aromatic dichloride partner": "c.C-Cl",
        "additional aromatic system": "c1ccccc1.c",
    } for name in _STEPS}
