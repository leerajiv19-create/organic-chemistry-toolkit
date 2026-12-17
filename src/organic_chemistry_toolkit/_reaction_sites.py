"""Explain electron sources and sinks using the input drawings' local atom indices."""


def _site_guide(row):
    sites = {n: index for n, (_, index) in row.sites.items()}
    kind = row.mechanism
    if kind == "deuteroboration–oxidation":
        a, b, _, _ = row.changes["bond_order_changes"][0]
        return (f"B adds to C[{a}] and D to C[{b}] from the same face. Migration replaces B "
                f"with O at C[{a}] with retention. The original C[{b}]–D bond remains intact.")
    if row.template in {"terminal alkyne hydration", "internal alkyne hydration"}:
        return (f"Water attacks C[{sites[2]}] of the activated triple bond. The enol oxygen "
                "stays on this carbon as the double bond shifts to C=O during tautomerization.")
    if kind == "hydroboration" and {1, 2} <= sites.keys():
        return (f"B attaches to C[{sites[1]}] and H to C[{sites[2]}] from the same face. "
                f"Follow C[{sites[1]}] through migration: oxygen replaces boron with retention. "
                "Workup breaks the O–B bond, not the C–O bond.")
    if kind == "SN2" and 1 in sites:
        return (f"The nucleophile attacks electrophilic C[{sites[1]}] opposite the leaving group. "
                "Simultaneous departure inverts the local geometry, observable at a stereocenter. "
                "There is no carbocation to rearrange.")
    if kind == "E2" and {1, 2} <= sites.keys():
        return (f"The base takes a beta H from C[{sites[1]}]. Its C–H pair forms the pi bond to "
                f"C[{sites[2]}] while the leaving group departs. Check anti alignment before "
                "comparing alkene substitution; no free carbocation forms.")
    if kind in {"halogenation", "haloether", "halohydrin"} and {1, 2} <= sites.keys():
        attack = {"halogenation": "Halide", "haloether": "Methanol", "halohydrin": "Water"}[kind]
        return (f"The C[{sites[1]}]=C[{sites[2]}] pi bond polarizes the halogen molecule. "
                f"{attack} opens the three-membered bridge from behind. The bridge constrains "
                "the approach and avoids a freely rotating carbocation.")
    if row.template in {"Grignard addition", "lactone Grignard acyl substitution"}:
        lactone = row.template.startswith("lactone")
        carbon, donor = (2, 4) if lactone else (1, 3)
        if {carbon, donor} <= sites.keys():
            return (f"Partner C[{sites[donor]}] is nucleophilic because Mg is electropositive. "
                    f"Substrate C[{sites[carbon]}] is electrophilic because O draws electron "
                    "density from C=O. " +
                    ("The first addition can expel a tethered alkoxide; a second equivalent "
                     "attacks the resulting ketone before workup." if lactone else
                     "There is no alkoxide leaving group on the starting carbonyl, so addition "
                     "followed by protonation gives an alcohol."))
    if row.template == "nitroaryl fluoride alkylamination":
        return (f"Partner N[{sites[2]}] attacks substrate C[{sites[1]}] bearing F. The aryl "
                "carbon is sp², so this is addition–elimination rather than backside SN2.")
    if row.template == "benzene alkylation by alkene":
        return (f"Proton delivery to C[{sites[1]}] places positive charge on C[{sites[2]}]. "
                "The benzene pi system is the nucleophile in the C–C bond-forming step.")
    if row.template == "carboxylate O-methylation":
        return (f"After deprotonation, O[{sites[4]}] represents one of the resonance-equivalent "
                "carboxylate oxygens. It attacks the electrophilic methyl carbon of CH3I.")
    if kind in {"hydrogenation", "dihydroxylation"} and row.template in {
            "alkene hydrogenation", "dihydroxylation"}:
        return (f"Mark C[{sites[1]}] and C[{sites[2]}]. Draw both new bonds on the same face "
                "of the original double bond. Compare the two approaches for symmetry before "
                "counting distinct products.")
    return ""
