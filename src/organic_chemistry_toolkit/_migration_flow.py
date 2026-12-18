"""Mapped migrations; each step uses the common electron and isotope ledger."""

from rdkit import Chem


def _migration(m, key, sites, step, hydrogen):
    d = m.GetNumAtoms()
    carbon = sites[2]
    group = sites[4 if key == "Baeyer-Villiger" else 1]

    def migrate(title, acceptor, *moves):
        # The new ligand occupies the old C–C direction, but RDKit appends
        # its bond last. Correct permutation parity, independent of CIP.
        old = [a.GetIdx() for a in m.GetAtomWithIdx(group).GetNeighbors()]
        state = step(title, ((group, carbon), (group, acceptor), 0.4), *moves)
        if (len(old) - 1 - old.index(carbon)) % 2:
            state.GetAtomWithIdx(group).InvertChirality()
        return state

    if key == "Curtius":
        n = sites[4]
        mid = next(a for a in m.GetAtomWithIdx(n).GetNeighbors() if a.GetAtomicNum() == 7)
        end = next(a.GetIdx() for a in mid.GetNeighbors() if a.GetIdx() != n)
        mid = mid.GetIdx()
        # Use the supplied RCON=N+=N- resonance form. The terminal lone
        # pair completes N2 and the central N recovers a lone pair.
        migrate("Migrate to nitrogen with retention as N2 leaves; form the isocyanate", n,
                ((n, mid), (n, carbon), -0.38), ((n, mid), mid, 0.38),
                (end, (end, mid), -0.38))
    elif key == "Baeyer-Villiger":
        o = sites[3]
        h = hydrogen(d)
        step("Add terminal peracid oxygen and transfer its proton to form the Criegee intermediate",
             (d, (d, carbon), 0.38), ((carbon, o), (o, h), -0.38),
             ((d, h), d, -0.38))
        migrate("Anti migration with retention expels chlorobenzoate as the carbonyl reforms", d,
                ((d, d + 1), d + 1, -0.38), (o, (o, carbon), 0.38))
        step("Chlorobenzoate deprotonates the ester or lactone",
             (d + 1, (d + 1, h), 0.38), ((o, h), o, -0.38))
    else:
        n, water = sites[3], d + 1
        o = next(a.GetIdx() for a in m.GetAtomWithIdx(n).GetNeighbors() if a.GetAtomicNum() == 8)
        h = hydrogen(d)
        step("Protonate the oxime oxygen to make water a leaving group",
             (o, (o, h), 0.38), ((d, h), d, -0.38))
        state = migrate("Anti migration with retention and loss of water give the nitrilium ion", n,
                        ((n, o), o, -0.38), (n, (n, carbon), 0.38))
        state.GetBondBetweenAtoms(n, carbon).SetStereo(Chem.BondStereo.STEREONONE)
        step("Water attacks nitrilium carbon", (water, (water, carbon), 0.38),
             ((carbon, n), n, -0.38))
        h = hydrogen(water)
        step("Deprotonate to the imidic acid", (d, (d, h), 0.38), ((water, h), water, -0.38))
        step("Protonate nitrogen and form the carbonyl of the O-protonated amide",
             (n, (n, h), 0.38), ((d, h), d, -0.38),
             ((carbon, n), n, 0.38), (water, (water, carbon), -0.38))
        h = hydrogen(water)
        step("Release the amide or lactam and regenerate hydronium",
             (d, (d, h), 0.38), ((water, h), water, -0.38))
