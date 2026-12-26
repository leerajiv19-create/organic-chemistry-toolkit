"""Chemical evidence for a single pathway, before formula or display filtering."""

from rdkit import Chem

from . import _acid_endpoints, _carbon_substitution, _condition_products
from ._reactivity import _isolated_terminal_alkene


def _mirror_pair(rows):
    if len(rows) != 2 or rows[0]["products"][1:] != rows[1]["products"][1:]:
        return False
    a, b = (row["products"][0] for row in rows)
    mirror = Chem.MolFromSmiles(a)
    if a == b or any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mirror)):
        return False
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    return Chem.MolToSmiles(mirror) == b


def _accessible_alcohol(m, site):
    """Conservative backside access screen for bromide after O activation."""
    if (sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or any(a.GetFormalCharge() or a.GetAtomicNum() not in {6, 8} for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return False
    carbon = m.GetAtomWithIdx(site)
    rings = m.GetRingInfo().AtomRings()
    if rings and (len(rings) != 1 or len(rings[0]) not in (5, 6, 7)
                  or any(a.GetDegree() == 4 for a in m.GetAtoms())):
        return False
    return (carbon.GetTotalNumHs() >= 1
            and all(a.GetDegree() <= 2 for a in carbon.GetNeighbors() if a.GetAtomicNum() == 6))


def _preference(m, partner, key, rows, medium, temperature):
    """Do not infer dominance from candidate count, or choose between mirror faces."""
    from . import _carbonyl_donors, _carbonyl_roles, _diester_closure, _imine_ring, _tertiary_capture
    if key in _carbonyl_donors._KEYS:
        return _carbonyl_donors._preference(m, partner, key, rows, medium, temperature)
    if key == "ordered magnesium transfer" and rows:
        from . import _metal_sequence as sequence
        steps = rows[0]["changes"]["steps"]
        if (steps[-1]["template"] == sequence._ACETAL_LOSS and
                (len(rows) == 1 or _mirror_pair(rows))):
            donor = m.GetSubstructMatch(sequence._PREPARED)[0]
            mask = m.GetSubstructMatch(sequence._ACETAL)[0]
            # The newly formed alcohol can trap the released aldehyde.
            if (len(Chem.GetShortestPath(m, donor, mask)) + 2 > 6
                    and not Chem.MolFromSmiles(steps[0]["feed"]).HasSubstructMatch(
                        Chem.MolFromSmarts("[CH](=O)-c"))):
                return ("The acetal masks the internal aldehyde during dry carbon transfer. "
                        "Complete aqueous acid hydrolysis after quenching releases the aldehyde "
                        "and ethylene glycol. No preference between enantiotopic faces.")
        return
    if (key == "amine, heat (lactone)" and len(rows) == 1
            and partner.HasSubstructMatch(Chem.MolFromSmarts("[NH2]-[CX4;!H0]"))):
        return ("With sufficient free primary amine and heating, the lactone is more electrophilic "
                "than an amide. Acyl–O cleavage gives a resonance-stabilized hydroxy amide. "
                "Assume no competing hydrolysis or replacement of an existing amide.")
    if key in {_diester_closure._KEY, "2 RLi, CuI", _acid_endpoints._MALONIC} and len(rows) == 1:
        return rows[0]["selectivity"]
    if key in {"MeOH", "EtOH"} and len(rows) == 1 and "solvent_substitution" in rows[0]["changes"]:
        return rows[0]["selectivity"]
    if key == _tertiary_capture._HOT and len(rows) == 1 and "tertiary_capture" in rows[0]["changes"]:
        return _tertiary_capture._HOT_REASON
    if key == _imine_ring._KEY and len(rows) == 1:
        return _imine_ring._EVIDENCE
    if (key == "H2CrO4 (excess)" and len(rows) == 1
            and rows[0]["template"] == "complete benzylic oxidation"
            and len(rows[0]["changes"]["chromic_oxidation"]) == 1):
        return ("Assuming hot aqueous acid and sufficient oxidant, the only side chain with "
                "a benzylic H is susceptible to benzylic oxidation. Favor the acid over "
                "partially oxidized intermediates under these forcing conditions.")
    if key == "HgSO4/H2SO4/H2O" and len(rows) == 1:
        if rows[0]["template"] == "terminal alkyne hydration":
            return rows[0]["selectivity"]
        ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
        a, b = rows[0]["sites"][2][1], rows[0]["sites"][3][1]
        if ranks[a] == ranks[b]:
            return rows[0]["selectivity"]
    if key == "NH2NH2/KOH/heat" and len(rows) == 2 and all("hot_elimination" in r["changes"] for r in rows):
        return ("Assuming both conversions, the small base favors the more substituted ring alkene "
                "over the exocyclic methylene. Elimination before reduction can also give a conjugated enone.")
    if key in _carbonyl_roles._KEYS:
        return _carbonyl_roles._preference(m, partner, key, rows, medium, temperature)
    if not rows or len({r["template"] for r in rows}) != 1 or not all(r["top"] for r in rows):
        return
    if key == "aqueous HCl, heat (amide)" and len(rows) == 1 and (temperature is None or temperature >= 70):
        return "Prolonged aqueous heating allows hydrolysis; trapping ammonia as ammonium disfavors reversal."
    if key == "LDA (1 equiv)" and len(rows) == 1:
        return ("The ester alpha proton is more acidic than diisopropylamine. Cold, dry LDA favors "
                 "enolate formation before workup; the displayed resonance contributor is not a separate isomer.")
    if key in {"primary alcohol/H+", "imidic acid tautomerization", "enol tautomerization"} and len(rows) == 1:
        return rows[0]["selectivity"]
    if key == "Excess H2O, catalytic H+" and len(rows) == 1 and (temperature is None or 0 <= temperature <= 25):
        return ("Excess water favors ketone and glycol on initial cleavage. Assumes mild conditions "
                "and prompt neutralization before further alkene reactions.")
    if (key == "TsOH (cat)" and temperature is None and medium == ""
            and rows[0]["template"] == "6-membered cyclic hemiacetal formation"
            and len(rows) == 2 and len({r["products"] for r in rows}) == 2
            and not m.GetRingInfo().NumRings() and len(Chem.GetMolFrags(m)) == 1
            and all(a.GetAtomicNum() in {6, 8} and not a.GetFormalCharge() and not a.GetIsotope()
                    and not a.GetNumRadicalElectrons() for a in m.GetAtoms())
            and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 3
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
        carbon = rows[0]["sites"][1][1]
        sizes = sorted(len(Chem.GetShortestPath(m, carbon, i))
                       for i, in m.GetSubstructMatches(Chem.MolFromSmarts("[OH]")))
        if sizes in ([3, 6], [4, 6]) and m.GetAtomWithIdx(rows[0]["sites"][3][1]).GetNeighbors()[0].GetTotalNumHs() == 2:
            return ("Under dilute, equilibrating conditions, the terminal OH forms a low-strain six-membered "
                    f"hemiacetal; the other OH would require a {sizes[0]}-membered ring. Favor closure as a set "
                    "without assigning a ratio between anomers. Ring opening remains reversible.")
    if key == _acid_endpoints._KETO and len(rows) == 1:
        return "With hot aqueous acid, CO2 loss drives the hydrolyzed beta-keto acid on to the ketone."
    if (key == "NH2NH2/KOH/heat" and len(rows) == 1 and rows[0]["template"] == "Wolff-Kishner reduction"
            and medium in {"", "ethyleneglycol", "diethyleneglycol"}
            and len(Chem.GetMolFrags(m)) == 1
            and all(not (a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons())
                    for a in m.GetAtoms())
            and [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] == [8]
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
        return ("With sustained heating and strong base, nitrogen loss drives the hydrazone to the "
                "alkane. Retention next to the carbonyl assumes no epimerization before condensation.")
    if key == "NaN3 then H2O/heat" and medium in {"", "water", "aqueous", "h2o"} and len(rows) == 1:
        return ("In excess water without a competing trap, hydrolysis of the isocyanate and "
                "loss of CO2 favor the amine over isolation of the isocyanate.")
    if key == "phenol deprotonation" and len(rows) == 1 and (temperature is None or 0 <= temperature <= 30):
        return ("For the initial proton transfer, phenol is substantially more acidic than water. "
                "Hydroxide favors the resonance-stabilized phenoxide.")
    if key == "LDA" and len(rows) == 1 and (temperature is None or temperature <= 0):
        return ("Assuming cold dry conditions, the ketone alpha proton is more acidic than "
                "diisopropylamine. The delocalized enolate is favored before quenching.")
    if (key == "DIBAL-H" and temperature is not None and -85 <= temperature <= -70
            and medium in {"", "dcm", "ether", "dryether", "thf", "drythf", "toluene", "hexane"}
            and len(rows) == 1 and rows[0]["template"] == "DIBAL-H ester reduction"
            and len(Chem.GetMolFrags(m)) == 1
            and sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6) == [8, 8]
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4]C(=O)!@O[CH3,CH2]"))):
        return ("Assume limited DIBAL-H and cold quenching. The tetrahedral aluminium complex "
                "can persist until hydrolysis releases the aldehyde. Excess hydride or warming "
                "can instead give the alcohol. Only the acyl-derived product is shown.")
    if key not in {_condition_products._DIAZO, "Na/NH3"} and temperature is not None and not 0 <= temperature <= 40:
        return
    if len(rows) == 1 and rows[0]["changes"].get("carbon_transfer"):
        return rows[0]["selectivity"]
    if any(len(Chem.GetMolFrags(g)) != 1 or any(a.GetIsotope() or a.GetNumRadicalElectrons()
            or a.GetAtomMapNum() for a in g.GetAtoms()) for g in (m, partner) if g is not None):
        return
    name = rows[0]["template"]
    if (key == "PBr3" and name == "PBr3 alcohol substitution" and len(rows) == 1
            and medium in {"", "ether", "dryether", "diethylether", "dcm", "pyridine"}
            and _accessible_alcohol(m, rows[0]["sites"][1][1])):
        return ("Assuming mild dry conditions, reaction at phosphorus activates the alcohol. "
                "Bromide is a good nucleophile and weak base. At this accessible carbon, "
                "favor backside substitution over elimination, with spatial inversion "
                "if stereogenic. Reassign CIP priorities independently.")
    if key == "LiAlH4" and name == "epoxide reduction" and len(rows) == 1:
        return rows[0]["selectivity"]
    if (key == "acyl chloride + nucleophile" and name == "acylation by amine"
            and len(rows) == 1 and partner is not None
            and partner.HasSubstructMatch(Chem.MolFromSmarts("[NH2]-[CH3,CH2]"))
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in partner.GetBonds())
            and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
        return ("A primary alkylamine attacks the acid chloride; chloride can depart as the "
                "carbonyl reforms. With a second amine equivalent trapping HCl, favor the amide.")
    if (key == "TsCl" and name == "alcohol tosylation" and medium == "pyridine" and len(rows) == 1
            and [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] == [8]
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CH,CH2,CH3]-[OH]"))):
        return ("The only alcohol attacks sulfonyl sulfur. Pyridine accepts acid; the C–O bond "
                "and spatial configuration are retained in this activation step.")
    if (key == "H2O/H+" and medium in {"water", "h2o", "aqueous"} and len(rows) == 1
            and name in {"dimethyl acetal hydrolysis", "diethyl acetal hydrolysis",
                         "cyclic acetal deprotection", "cyclic ketal deprotection"}
            and rows[0]["products"][1:] in {("CO", "CO"), ("CCO", "CCO"), ("OCCO",)}
            and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2
            and all(a.GetAtomicNum() in {6, 8} and not a.GetFormalCharge() for a in m.GetAtoms())
            and all(b.GetBondType() in {Chem.BondType.SINGLE, Chem.BondType.AROMATIC} for b in m.GetBonds())):
        return ("With water as solvent, excess water favors cleavage of the single acetal over "
                "re-formation. The carbonyl and released alcohols are products of the same event.")
    if (key == "ethylene glycol/H+" and name in {"cyclic acetal protection", "cyclic ketal protection"}
            and len(rows) == 1 and medium in {"", "toluene", "benzene", "dcm"}
            and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 1
            and all(a.GetAtomicNum() in (6, 8) or (a.GetAtomicNum() == 7 and a.GetDegree() == 1
                    and a.GetBonds()[0].GetBondType() == Chem.BondType.TRIPLE
                    and a.GetNeighbors()[0].GetAtomicNum() == 6) for a in m.GetAtoms())
            and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
        return ("With catalytic acid and continuous water removal, the single carbonyl favors "
                "five-membered acetal formation. Assume dry conditions without prolonged "
                "strong acid; aqueous acid reverses protection.")
    if (key in {"NaSMe", "NaSPh"} and len(rows) == 1 and rows[0]["mechanism"] == "SN2"
            and medium in {"dmf", "dmso", "acetonitrile", "mecn"}
            and sum(a.GetAtomicNum() != 6 for a in m.GetAtoms()) == 1
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
            and m.HasSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]-[CH3,CH2]"))
            and not m.HasSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]C[C;H0,H1]"))):
        return ("A polar aprotic medium leaves the thiolate nucleophilic. At this accessible "
                "methyl or primary site, backside displacement is favored over proton abstraction.")
    if (name == "terminal alkene hydroboration"
            and (len(rows) == 1 or _mirror_pair(rows))
            and ((key == "BH3" and medium in {"thf", "drythf"})
                 or (key == "9-BBN/H2O2" and medium in {"", "thf", "drythf", "ether", "dryether"}))
            and _isolated_terminal_alkene(m, dialkyl=key == "BH3")):
        return ("For an isolated terminal alkene, the less hindered end favors C–B formation. "
                "Oxidative workup replaces boron with OH, favoring the primary alcohol. "
                "This ranks connectivity, not one face over the other.")
    if len(rows) == 1 and name in {"alcohol to nitrile", "alcohol to aminomethyl"} and (
            rows[0]["mechanism"] == "alcohol homologation via cyanide"):
        return ("With a good sulfonate leaving group, accessible backside and polar aprotic conditions, "
                "cyanide is a stronger nucleophile than base. Substitution is favored over elimination."
                + (" Sufficient hydride reduces the isolated nitrile to an amine before isolation."
                   if name == "alcohol to aminomethyl" else ""))
    if (key == "Grignard" and name == "ester Grignard acyl substitution" and len(rows) == 1
            and medium in {"", "ether", "dryether", "diethylether", "thf", "drythf"}
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CH3,CH2,CH,c]-[C;!R](=O)O[CH3,CH2]"))
            and partner.HasSubstructMatch(Chem.MolFromSmarts("[CH3,CH2,c][Mg][Cl,Br,I]"))
            and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2
            and all(a.GetAtomicNum() in {6, 8} for a in m.GetAtoms())
            and all(a.GetAtomicNum() in {6, 12, 17, 35, 53} for a in partner.GetAtoms())
            and not any(g.HasSubstructMatch(Chem.MolFromSmarts("C=,#C")) for g in (m, partner))):
        return ("Assuming dry conditions and at least two equivalents, the intermediate ketone is more "
                "electrophilic than the ester. Addition to the ketone is favored over stopping there.")
    if len(rows) == 1 and "organometal_stages" in rows[0]["changes"] and temperature is None:
        if name == "lactone double addition" and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]C(=O)@[O]")):
            return ("Under dry addition conditions, the transient ketone is more electrophilic than the "
                    "starting ester. Two equivalents favor double addition before protonation.")
        if name == "protected alkenol extension":
            return ("Assuming complete protection and separate dry stages, backside attack on the less "
                    "hindered terminal epoxide carbon favors this connectivity. No face preference.")
    if (key in {"Br2", "Cl2"} and name in {"bromination", "alkene chlorination"}
            and medium in {"", "dcm", "ch2cl2", "ccl4"}
            and (temperature is None or -30 <= temperature <= 30)):
        from ._independent_review import _anti_dihalides
        anti = _anti_dihalides(m, key)
        if anti and {(s,) for s in anti[1]} == {row["products"] for row in rows}:
            return ("Assuming a non-nucleophilic medium, halide opens the halonium ion from behind. "
                    "Favor the anti product set; no ratio between faces is assigned.")
    if (key == "Br2" and name == "bromination" and _mirror_pair(rows)
            and medium in {"", "dcm", "ch2cl2", "ccl4"}
            and (temperature is None or -30 <= temperature <= 30)
            and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() and not a.GetIsotope()
                    and not a.GetNumRadicalElectrons() for a in m.GetAtoms())
            and len(Chem.GetMolFrags(m)) == 1
            and sum(b.GetBondType() == Chem.BondType.DOUBLE for b in m.GetBonds()) == 1
            and not any(b.GetBondType() == Chem.BondType.TRIPLE for b in m.GetBonds())
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CH;r5,r6,r7]=@[CH;r5,r6,r7]"))
            and not any(s.type == Chem.StereoType.Atom_Tetrahedral for s in Chem.FindPotentialStereo(m))):
        return ("In a non-nucleophilic medium, bromide opens the bromonium ion from behind. "
                "Anti addition favors the trans dibromide pair; neither mirror face is preferred.")
    if (len(rows) == 1 and "condensation_partner" in rows[0]["changes"]
            and (temperature is None or 0 <= temperature <= 35)):
        if key == "aldehyde/TsOH":
            return ("Assuming water removal, the neighboring OH groups can close a low-strain "
                    "five-membered acetal. This preference does not distinguish acetal faces.")
        if (key == "DCC coupling" and m.HasSubstructMatch(Chem.MolFromSmarts("[NH2][CH2]C(=O)O"))
                and not partner.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OH]"))):
            return ("A free glycine ester amine is more nucleophilic than the protected amide. "
                    "Assume prompt trapping of the activated acid before rearrangement or epimerization.")
    if key == "Ac2O (excess)/pyridine" and len(rows) == 1 and "acetyl_sites" in rows[0]["changes"]:
        return rows[0]["selectivity"]
    if len(rows) == 1 and "exhaustive_hydride" in rows[0]["changes"]:
        return ("Constitutional preference only: excess hydride and sufficient time favor reduction "
                "at all isolated sites over stopping at a partially reduced intermediate. "
                "No preference between faces of a ketone is implied.")
    if (key == "HI" and name == "ether cleavage with HI" and len(rows) == 1
            and rows[0]["mechanism"] == "SN2" and m.HasSubstructMatch(Chem.MolFromSmarts("[CH3,CH2]O[CH]"))):
        return "For the first cleavage, iodide attacks the less hindered alkyl end of the protonated ether."
    if (key in {"MeOH/H+", "EtOH/H+"} and len(rows) == 1
            and name in {"methyl ester formation", "ethyl ester formation"}
            and medium in {"meoh", "etoh", "ethanol", "methanol"}
            and (key == "MeOH/H+") == (medium in {"meoh", "methanol"})
            and all(a.GetAtomicNum() in (6, 8) and not a.GetFormalCharge() for a in m.GetAtoms())
            and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
        return "In excess alcohol with water removal, equilibrium favors esterification of the isolated acid."
    if len(rows) == 1 and key == _acid_endpoints._LACTONE:
        return ("Assuming water removal and dilute conditions, a five- or six-membered ring allows "
                "low-strain intramolecular esterification over intermolecular chain growth.")
    if (len(rows) == 1 and key == "NaOMe" and name == "terminal epoxide methoxide opening"
            and medium in {"meoh", "methanol"} and m.GetRingInfo().NumRings() == 1
            and sum(a.GetAtomicNum() != 6 for a in m.GetAtoms()) == 1
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]1O[CX4;H0,H1]1-[CX4]"))):
        return ("Methoxide opens the strained ring by backside attack at the less hindered "
                "terminal CH2. The schematic aqueous workup uses water to protonate the alkoxide.")
    if len(rows) == 1 and key in _carbon_substitution._KEYS:
        site = rows[0]["changes"]["carbon_substitution"]
        if key == _carbon_substitution._ALKYNE:
            if (partner.GetAtomWithIdx(site[3]).GetAtomicNum() in (35, 53)
                    and not partner.HasSubstructMatch(Chem.MolFromSmarts("[Br,I]C[C;H0,H1]"))
                    and all(b.GetBondType() == Chem.BondType.SINGLE for b in partner.GetBonds())):
                return ("Amide favors formation of the acetylide. With methyl or unhindered primary "
                        "bromide/iodide, open backside access favors SN2 over elimination.")
        elif (partner.HasSubstructMatch(Chem.MolFromSmarts("[CH3,CH2]-[Mg]"))
              and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]1O[CH]1"))
              and not m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]1O[CH]1-[c,CX3,CX2]"))):
            return ("Under basic conditions, opening relieves ring strain and backside attack is less "
                    "hindered at terminal CH2 than at the substituted epoxide carbon.")
    if (key in {"NaNO2/HCl", _condition_products._DIAZO} and len(rows) == 1
            and m.GetRingInfo().NumRings() == 1 and m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
            and all(a.GetAtomicNum() in (6, 7, 8, 9, 17, 35) for a in m.GetAtoms())
            and not m.HasSubstructMatch(Chem.MolFromSmarts("[OH,CX3,CX2]"))
            and sum(a.GetAtomicNum() == 7 for a in m.GetAtoms()) == (1 if key == "NaNO2/HCl" else 2)):
        if key == "NaNO2/HCl":
            return ("Assuming 0–5 °C in aqueous mineral acid, the primary aryl amine forms a "
                    "resonance-stabilized diazonium ion before warm solvolysis.")
        if temperature is None or 40 <= temperature <= 100:
            return "Assuming warming in water, N2 escapes and abundant water traps the aryl site."
    if any(a.GetFormalCharge() for a in m.GetAtoms()):
        return
    if (key == "LiAlH4" and len(rows) == 1 and medium in {"", "dryether", "ether", "thf", "drythf", "diethylether"}):
        hetero = sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
        unsaturated = [b for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
        if hetero == [7] and name == "LiAlH4 nitrile reduction" and len(unsaturated) == 1:
            return ("With sufficient hydride the isolated nitrile is reduced beyond the imine "
                    "stage to a primary amine. The neutral form assumes isolation as free base.")
        if (all(b.GetBondType() == Chem.BondType.DOUBLE for b in unsaturated)
                and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C~C=C"))
                and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C=C"))
                and not m.HasSubstructMatch(Chem.MolFromSmarts("[C;r3,r4]=C"))
                and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C-[C,N,O]=O"))
                and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C-[N,O]-C=O"))):
            if (hetero == [8, 8] and name == "LiAlH4 ester reduction"
                    and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4]C(=O)!@O[CX4]"))):
                return ("With sufficient hydride, the transient aldehyde is reduced further. An isolated "
                        "C=C normally survives. Workup protonates both alkoxides; the alcohols form together.")
            if hetero == [7, 8] and name == "LiAlH4 amide reduction":
                if (m.GetRingInfo().NumRings() == 1 and len(m.GetRingInfo().AtomRings()[0]) in (5, 6, 7)
                        and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4][C;R](=O)@[NH;R][CX4]"))):
                    return ("Sufficient hydride reduces the lactam through an iminium equivalent, retaining the "
                            "ring C–N bond. An isolated alkene normally survives. Assume neutral isolation.")
                if m.HasSubstructMatch(Chem.MolFromSmarts("[C](=O)-!@[NX3]")):
                    return ("With sufficient hydride, amide oxygen loss gives an iminium equivalent. "
                            "Further reduction retains C–N and gives the amine after workup. "
                            "An isolated alkene normally survives.")
    if (len(rows) == 1 and len(Chem.GetMolFrags(m)) == 1
            and not any(a.GetIsotope() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
        hetero = sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
        if (key in {"SOCl2", "SOCl2/acid"} and medium in {"", "dcm", "ch2cl2", "toluene"}
                and hetero == [8, 8] and name == "acid chloride formation"
                and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4]C(=O)[OH]"))):
            return ("For one saturated carboxylic acid in dry conditions, escape of SO2 and HCl "
                    "drives conversion to the acid chloride. Water would hydrolyze it.")
    if key in {"Na/NH3", "Lindlar", "9-BBN/H2O2"} and len(rows) == 1:
        if (not all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() for a in m.GetAtoms())
                or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
            return
        if m.HasSubstructMatch(Chem.MolFromSmarts("[C;H0]#!@[C;H0]")):
            if (key == "Na/NH3" and medium in {"", "nh3", "ammonia", "liquidammonia"}
                    and (temperature is None or -77 <= temperature <= -33)
                    and name == "dissolving metal reduction"):
                return "Stepwise reduction and protonation favor the less crowded trans alkene over cis."
            if key == "Lindlar" and name == "Lindlar reduction" and medium in {"", "ethanol", "etoh", "etoac"}:
                return ("Syn hydrogen delivery on poisoned palladium favors the Z alkene. "
                        "Assume partial reduction and no further hydrogenation or ring cleavage.")
        if (key == "9-BBN/H2O2" and medium in {"", "thf", "ether", "drythf", "dryether"}
                and name == "terminal alkyne hydroboration"):
            return "Bulky borane favors the less hindered terminal carbon; oxidation and tautomerization give aldehyde."
    if (key not in {"H2/Pt-C", "H2/Pd-C", "NaBH4"}
            or any(s.type == Chem.StereoType.Atom_Tetrahedral for s in Chem.FindPotentialStereo(m))):
        return
    if (key == "NaBH4" and name == "NaBH4 ketone reduction" and len(rows) == 1
            and medium in {"", "ethanol", "etoh", "methanol", "meoh", "water", "h2o"}
            and [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] == [8]
            and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4]C(=O)[CX4]"))
            and m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 2
            and not Chem.FindPotentialStereo(Chem.MolFromSmiles(rows[0]["products"][0]))):
        return ("Mild borohydride reduces the polarized ketone rather than the isolated alkene. "
                "The alcohol carbon has equivalent substituents, so the two faces converge.")
    if not _mirror_pair(rows):
        return
    if (key in {"H2/Pt-C", "H2/Pd-C"} and name == "alkene hydrogenation"
            and medium in {"", "ethanol", "etoh", "methanol", "meoh"}
            and all(a.GetAtomicNum() == 6 for a in m.GetAtoms())
            and sum(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1
            and all(len(r) >= 5 for r in m.GetRingInfo().AtomRings())):
        arene = ("Mild hydrogenation favors the alkene over the aromatic ring. "
                 if any(a.GetIsAromatic() for a in m.GetAtoms()) else "")
        return (arene + "Surface delivery favors syn over anti addition. "
                "Mirror-related faces give both hands without a preference.")
    if (key == "NaBH4" and name == "NaBH4 ketone reduction"
            and medium in {"", "ethanol", "etoh", "methanol", "meoh", "water", "h2o"}
            and [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] == [8]
            and m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))
            and not m.HasSubstructMatch(Chem.MolFromSmarts("C=C-C=O"))
            and not m.HasSubstructMatch(Chem.MolFromSmarts("C#C"))):
        return ("Mild borohydride favors the polarized ketone over isolated C=C bonds. "
                "The two mirror-related alcohols are favored together, not one over the other.")
