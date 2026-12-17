"""Intramolecular alcohol addition to an aldehyde."""


def _register(add):
    # Map 1 is the only new stereocenter. The carbonyl oxygen becomes OH;
    # the alcohol oxygen (3) closes the ring without breaking its C–O bond.
    for size in (5, 6):
        tether = "-".join(f"[CX4;+0:{i}]" for i in range(4, size + 2))
        chain = "-".join(f"[*:{i}]" for i in range(4, size + 2))
        add(
            f"{size}-membered cyclic hemiacetal formation",
            f"[CH;X3;+0:1](=[O;+0:2])-{tether}-[OH;D1;+0:3]>>"
            f"[CH:1]1([OH:2])-{chain}-[OH0:3]1",
            "TsOH (cat)",
        )
