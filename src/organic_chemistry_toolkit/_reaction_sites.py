"""Explain electron sources and sinks using the input drawings' local atom indices."""


def _site_guide(row):
    sites = {n: index for n, (_, index) in row.sites.items()}
    kind = row.mechanism
    if "ether_capture" in row.changes or "cation_shift" in row.changes:
        return row.selectivity
    if "enol_tautomer" in row.changes:
        return (f"Protonate C[{sites[3]}] while O[{sites[1]}] forms a double bond to C[{sites[2]}]. "
                "Water then removes the oxygen proton.")
    if "self_aldol" in row.changes:
        return (f"Remove an alpha H from C[{sites[1]}] of copy one. Its enolate attacks "
                f"C[{sites[4]}] of copy two. The pi pair moves to O[{sites[5]}]. "
                f"After protonation: {row.changes['aldol']}. Indices here restart for each copy.")
    if row.template in {"complete ester saponification", "acidified ester saponification"}:
        pairs = ", ".join(f"C[{c}]–O[{o}]" for c, o in row.changes["broken_bonds"])
        workup = (" Acidification then protonates each carboxylate."
                  if row.template == "acidified ester saponification" else "")
        return (f"Hydroxide attacks each acyl carbon. Collapse breaks {pairs}. "
                f"Proton transfer gives an alcohol and leaves the carboxylate.{workup}")
    if "acyl_exchange" in row.changes and row.template in {
            "methyl ester formation", "ethyl ester formation", "primary alkyl ester formation", "ester hydrolysis"}:
        incoming, leaving = ("water", "alcohol") if row.template == "ester hydrolysis" else ("alcohol", "water")
        c, o, x = row.changes["acyl_exchange"]
        return (f"Protonate O[{o}] so {incoming} can attack C[{c}]. After proton transfer, "
                f"O[{x}] leaves as part of {leaving}. The acid catalyst is regenerated.")
    if "internal_capture" in row.changes:
        return (f"Atom [{sites[1]}] attacks C[{sites[2]}] from behind. The bond to "
                f"atom [{sites[3]}] breaks as the ring closes.")
    if {"proton_site", "cyanide_stages", "aryne", "ionic_carbon", "heck", "exhaustive_hydride", "condensation_partner",
            "dual_hydrolysis", "iminium_closure", "diol_trap", "dipolar_capture",
            "aryl_sequence", "organometal_stages", "carbon_transfer", "metal_sequence", "ylide_transfer",
            "ketal_cleavage", "aluminate_event", "ionic_event", "amide_tautomer", "carbonyl_donor",
            "diester_closure", "cuprate_preparation"}.intersection(row.changes):
        return row.selectivity
    if "base_equilibria" in row.changes:
        if row.changes["outcome"] == "cleave":
            return (f"O[{sites[5]}] forms a carbonyl at C[{sites[4]}]. Break the bond to "
                    f"C[{sites[3]}] and protonate the resulting enolate.")
        return (f"Compare carbonyls at C[{sites[1]}] and C[{sites[3]}]. "
                "Protonation of a planar intermediate can change configuration.")
    if "nitrogen_stages" in row.changes:
        if "Hofmann" in row.template:
            return (f"Methylate N[{sites[1]}]. After counterion exchange, remove an anti H "
                    f"from C[{sites[3]}] as C[{sites[2]}] loses the amine.")
        return row.selectivity
    if "carbon_substitution" in row.changes:
        if kind == "SN2":
            return (f"Amide removes H from terminal C[{sites[1]}]. The acetylide attacks partner "
                    f"C[{sites[3]}] as halide [{sites[4]}] leaves.")
        position = "ring" if row.changes.get("cyclic_epoxide") else "terminal"
        return (f"Partner C[{sites[3]}] attacks {position} C[{sites[1]}] from behind. "
                f"The bond to O[{sites[2]}] breaks; workup protonates that oxygen.")
    if "diazonium" in row.changes:
        return f"Nitrogen gas leaves from aromatic C[{sites[1]}]. Water supplies the phenolic oxygen."
    if "allylic_path" in row.changes:
        x, a, b, c = (sites[i] for i in range(1, 5))
        if kind == "SN2":
            return f"Attack C[{a}] opposite atom [{x}]. The C[{b}]=C[{c}] bond stays in place."
        if kind == "SN2′":
            return f"Attack C[{c}]. Shift the pi pair to C[{b}]–C[{a}] as atom [{x}] leaves."
        if kind == "1,4 elimination":
            return f"Remove H from C[{sites[5]}]. Form double bonds to C[{c}] and between C[{b}] and C[{a}]."
        if row.template.startswith("allylic dehydration"):
            return f"Water leaves C[{a}]. The charge is shared by C[{a}] and C[{c}]."
        return f"Atom [{x}] leaves C[{a}]. Remove H from C[{sites[5]}] to form a double bond to C[{a}]."
    if row.template == "oxidative lactonization":
        return (f"O[{sites[4]}] donates a lone pair to aldehyde C[{sites[1]}]. "
                f"The pi pair moves to O[{sites[2]}]. Proton transfer gives the lactol. "
                f"Oxidation restores C[{sites[1]}]=O[{sites[2]}] while retaining the ring bond.")
    if row.template == "conjugated diene DCl addition":
        return (f"C[{sites[1]}] receives D. The positive charge is shared between "
                f"C[{sites[2]}] and C[{sites[4]}], so compare both chloride traps.")
    if row.template in {"acetic acid capture", "acetic acid elimination"}:
        return (f"The bond from C[{sites[1]}] to atom [{sites[2]}] breaks first. "
                "The solvent can attack the cation or remove a neighboring proton.")
    if kind.startswith("intramolecular aldol"):
        return (f"Remove H from C[{sites[1]}] next to C[{sites[2]}]=O[{sites[3]}]. "
                f"Attack C[{sites[4]}] and move its pi pair to O[{sites[5]}]. "
                f"After protonation: {row.changes['aldol']}.")
    if kind == "SN2′":
        return (f"Fluoride attacks C[{sites[1]}]. Shift the pi pair toward C[{sites[3]}] "
                f"and move the leaving bond pair to O[{sites[4]}].")
    if kind == "activated methylene deprotonation":
        return (f"Hydride takes a proton from C[{sites[1]}]. Its C–H pair stays on carbon; "
                f"groups at [{sites[2]}] and [{sites[3]}] stabilize the negative charge.")
    if row.template in {"hydroxide alkoxide closure", "epoxide opening then ether closure"}:
        start = (f"Partner C[{sites[4]}] attacks epoxide C[{sites[2]}], breaking its bond to oxygen."
                 if 4 in sites else f"Hydroxide removes the proton on O[{sites[1]}].")
        return (f"{start} Alkoxide O[{sites[1]}] attacks C[{sites[5]}] as atom [{sites[6]}] leaves. "
                f"The new ring contains {row.changes['ring_size']} atoms.")
    if row.template == "benzylic alcohol bromination":
        return f"Protonate O[{sites[2]}]. Bromide replaces water at benzylic C[{sites[1]}]."
    if row.template == "polycarbonyl reduction":
        return " ".join(f"Hydride adds at C[{c}]; O[{o}] is protonated at workup."
                        for c, o, _, _ in row.changes["bond_order_changes"])
    if kind == "self-Claisen condensation":
        return (f"Enolate C[{sites[1]}] of the first ester bonds to carbonyl C[{sites[2]}] "
                "of the second copy. The second ester loses alkoxide.")
    if kind == "exhaustive N-alkylation":
        return (f"N[{sites[1]}] uses its lone pair to displace halide. After the final attack "
                "it has four carbon bonds, a positive charge and no lone pair.")
    if kind == "enolate bromination":
        return (f"Next to carbonyl C[{sites[2]}], C[{sites[1]}] has two hydrogens. "
                "Each round of deprotonation and bromine capture replaces one with Br.")
    if row.template == "hot permanganate cleavage":
        return "After cleavage: " + "; ".join(
            f"C[{i}] becomes part of a {label} group" if label != "carbon dioxide"
            else f"C[{i}] becomes CO2"
            for i, label in row.changes["oxidation_products"].items())
    if row.template == "LiAlH4 lactone reduction":
        return (f"Hydride attacks C[{sites[1]}]. Acyl–oxygen cleavage opens the ring. "
                f"Another hydride reduces the aldehyde; O[{sites[2]}] and O[{sites[3]}] "
                "both become alcohol oxygens after workup.")
    if row.template in {"gamma lactonization", "delta lactonization"}:
        carbon = sites[5 if row.template.startswith("gamma") else 6]
        return (f"Alcohol O[{sites[1]}] closes onto acid C[{carbon}]. The bond from that "
                "oxygen to the original alcohol carbon stays intact.")
    if kind == "enolate C-alkylation":
        return (f"The alpha carbon C[{sites[1]}] next to carbonyl C[{sites[2]}] loses H. "
                f"It forms a C–C bond to partner C[{sites[4]}] as the halide leaves.")
    if kind == "double hydrohalogenation":
        return (f"Both halogens attach to C[{sites[1]}]; both hydrogens attach to C[{sites[2]}]. "
                "This is a geminal dihalide, not one halogen on each carbon.")
    if row.template == "carboxylic acid Grignard quench":
        return f"Acid O[{sites[1]}] loses H to the carbon attached to Mg, partner C[{sites[2]}]."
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
    if row.template.startswith("nitroaryl ") and row.template.endswith(" alkylamination"):
        return (f"Partner N[{sites[2]}] attacks substrate C[{sites[1]}] bearing halogen. The aryl "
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
