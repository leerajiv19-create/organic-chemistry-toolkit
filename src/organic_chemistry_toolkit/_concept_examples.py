"""Original practice prompts based on selected matched Clayden probes."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from io import StringIO
from string import ascii_uppercase

from rdkit import Chem

from . import (aromaticity, basic_sites, chirality, compare_acidity, conjugation,
               hybridization, meso_check, molecule, predict_c_nmr, predict_h_nmr,
               protonation_states, stereoisomers, verify_smiles)


@dataclass(frozen=True)
class _Concept:
    source: str
    topic: str
    difficulty: str
    prompt: str
    kind: str
    structures: tuple[str, ...]
    expected: str
    explanation: str


def _rank(kind, structures):
    if not 2 <= len(structures) <= 26:
        raise ValueError("Rank two to 26 structures, labelled A through Z.")
    scores = {}
    for label, s in zip(ascii_uppercase, structures):
        if kind == "acidity":
            values = compare_acidity([s]).midpoint
            score = values.min()
        else:
            values = basic_sites(s).midpoint
            score = -values.max()
        if values.empty:
            raise ValueError(f"No supported site for {label}.")
        scores.setdefault(score, []).append(label)
    return " > ".join(" = ".join(scores[x]) for x in sorted(scores))


def _single(kind, s):
    def listing(values):
        return ", ".join(map(str, values)) or "none"

    if kind in ("hybridization", "lone_pairs"):
        atoms = hybridization(s, return_details=True)["atoms"]
        return listing(str(a[kind]).lower() if a[kind] is not None else "?" for a in atoms)
    if kind == "base_sites":
        return listing(sorted(basic_sites(s).atom))
    if kind in ("charge7", "charge12"):
        top = protonation_states(s, pH=7 if kind == "charge7" else 12).iloc[0]
        return str(verify_smiles(top.SMILES)["formal_charge"])
    if kind == "aromaticity":
        return aromaticity(s, return_details=True)["classification"]
    if kind == "resonance":
        # Same supplier as core.resonance, without parsing printed image captions.
        count = len(Chem.ResonanceMolSupplier(molecule(s), maxStructs=257))
        if count > 256:
            raise ValueError("More than 256 contributors. Choose a smaller conjugated system.")
        return str(count)
    if kind == "conjugation":
        return listing(sorted(map(len, conjugation(s, return_details=True)["systems"])))
    if kind == "cip":
        return listing(label for _, label in chirality(s, return_details=True)["centres"])
    if kind == "meso":
        return {True: "yes", False: "no", None: "unresolved"}[meso_check(s)]
    if kind in ("isomers", "pairs"):
        if len(Chem.FindPotentialStereo(molecule(s))) > 9:
            raise ValueError("Choose a structure with at most nine potential stereo sites.")
        result = stereoisomers(s, return_details=True)
        return str(len(result["smiles" if kind == "isomers" else "enantiomer_pairs"]))
    if kind == "formula":
        return verify_smiles(s)["formula"]
    if kind == "carbons":
        return str(len(predict_c_nmr(s)))
    if kind == "integrals":
        return listing(sorted(predict_h_nmr(s).H))
    raise ValueError(f"Unknown concept calculation: {kind}")


def _solve(kind, structures):
    """Use SMILES in input order. Rankings compare class midpoints, strongest first.

    All other kinds report one result per structure separated by semicolons.
    Atom indices start at zero. Enumeration is graph-based and subject to RDKit limits.
    """
    if not structures or isinstance(structures, str):
        raise ValueError("Supply a sequence of one or more SMILES.")
    for s in structures:
        verify_smiles(s)  # Reject unknown names before any name-enabled function.
    with redirect_stdout(StringIO()):
        if kind in ("acidity", "basicity"):
            return _rank(kind, structures)
        return "; ".join(_single(kind, s) for s in structures)


_CONCEPTS = (
    _Concept("Clayden 8.5", "Acidity", "Introductory",
             "Rank A and B as acids, strongest first, using estimated pKa midpoints.",
             "acidity", ("Oc1ccccc1", "CC(=O)O"), "B > A",
             "Acetate shares charge between two equivalent oxygens. Phenoxide places some charge on carbon."),
    _Concept("Clayden 8.8", "Acidity", "Advanced",
             "Rank these phenols A to E by estimated acidity, strongest first.",
             "acidity", ("Oc1cccc(Cl)c1", "Oc1c(C)cc(C)c(C)c1", "Oc1ccc([N+](=O)[O-])cc1",
                         "Oc1ccccc1", "Oc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"), "E > C > A > D > B",
             "Ortho and para nitro groups stabilize phenoxide by resonance. Meta chlorine withdraws inductively; methyl groups donate."),
    _Concept("Clayden 8.11", "Acidity", "Intermediate",
             "Compare the strongest donor in each molecule A to D. Rank by class midpoint, most acidic first.",
             "acidity", ("C#Cc1ccccc1", "CC(C)NC(C)C", "CC(C)C(=O)O", "CCCCO"), "C > D > A > B",
             "Carboxylate delocalizes charge. Alkoxide holds it on oxygen. The high s character of an acetylide stabilizes its charge enough to put the alkyne ahead of the amine."),
    _Concept("Clayden 39.4", "Acidity", "Introductory",
             "Rank the alcohol A and thiol B from stronger to weaker acid.",
             "acidity", ("CCO", "CCS"), "B > A",
             "Sulfur spreads negative charge over a larger volume than oxygen, stabilizing the thiolate."),
    _Concept("Clayden 39.10", "Basicity", "Intermediate",
             "Rank these meta-substituted pyridines by estimated base strength, strongest first.",
             "basicity", ("Clc1cccnc1", "Cc1cccnc1"), "B > A",
             "Chlorine withdraws inductively. At pH 5.5 the model favors protonation of the methyl analogue but not the chloro analogue."),
    _Concept("Clayden 39.10", "Basicity", "Advanced",
             "Which methoxypyridine is the stronger base? Rank A and B by conjugate acid pKa midpoint, highest first.",
             "basicity", ("COc1ccncc1", "COc1cccnc1"), "A > B",
             "Para methoxy can donate by resonance toward the ring nitrogen. Meta substitution lacks that path. The predicted dominant forms differ at pH 5.5."),
    _Concept("Clayden 8.4", "Basicity", "Introductory",
             "Give the zero-based index of the proton-accepting atom in piperidine.",
             "base_sites", ("N1CCCCC1",), "0",
             "The first atom is a saturated amine nitrogen with an available lone pair."),
    _Concept("Clayden 8.4", "Basicity", "Advanced",
             "Which atom does the base-site model select in this cyclic amidine? Count from zero.",
             "base_sites", ("C#CC(O)N1C=NCCC1",), "6",
             "Protonating the imine nitrogen gives an amidinium ion whose charge can be shared by both nitrogens."),
    _Concept("Clayden 24.8", "Basicity", "Intermediate",
             "Which zero-based site is flagged as basic when an alcohol and pyridine compete?",
             "base_sites", ("OCc1cccnc1",), "6",
             "The pyridine lone pair lies outside the aromatic pi system and accepts a proton more readily than the alcohol oxygen."),
    _Concept("Clayden 8.2", "Ionization", "Introductory",
             "What net charge does the dominant form of benzoic acid carry at pH 7?",
             "charge7", ("O=C(O)c1ccccc1",), "-1",
             "The pH is above the carboxyl pKa, so benzoate dominates."),
    _Concept("Clayden 8.3", "Ionization", "Intermediate",
             "At pH 12, what is the predicted net charge of this hydroxybenzoic acid?",
             "charge12", ("Oc1ccc(C(=O)O)cc1",), "-2",
             "Both the carboxyl group and the phenolic oxygen lose a proton in the dominant model state."),

    _Concept("Clayden 2.4", "Hybridization", "Introductory",
             "List the carbon hybridizations along this enyne in SMILES order.",
             "hybridization", ("CC#CC=C",), "sp3, sp, sp, sp2, sp2",
             "The methyl carbon has four sigma bonds. The triple bond uses two p orbitals per carbon and the double bond uses one."),
    _Concept("Clayden 4.5", "Hybridization", "Intermediate",
             "Trace the ring and then the nitrile. Give every atom's hybridization in input order.",
             "hybridization", ("C1CCC=C1C#N",), "sp3, sp3, sp3, sp2, sp2, sp, sp",
             "Three saturated carbons precede the alkene. Both ends of the nitrile triple bond are linear."),
    _Concept("Clayden 4.5", "Hybridization", "Advanced",
             "Assign each atom in this ketene, including oxygen, in SMILES order.",
             "hybridization", ("CC=C=O",), "sp3, sp2, sp, sp2",
             "The central carbon of C=C=O needs two perpendicular p orbitals, leaving two sp orbitals for sigma bonds."),
    _Concept("Clayden 4.5", "Hybridization", "Intermediate",
             "List hybridizations for this branched enone, counting each branch where written.",
             "hybridization", ("CC(C)=CC(C)=O",), "sp3, sp2, sp3, sp2, sp2, sp3, sp2",
             "The two alkene atoms and both carbonyl atoms are sp2. The three methyl carbons are sp3."),
    _Concept("Clayden 4.6", "Hybridization", "Introductory",
             "What is the hybridization sequence from one end of allene to the other?",
             "hybridization", ("C=C=C",), "sp2, sp, sp2",
             "Each terminal carbon forms one pi bond. The middle carbon forms both, so its sigma framework is linear."),
    _Concept("Clayden 4.7", "Hybridization", "Intermediate",
             "Assign the three nitrogen hybridizations for the displayed azide contributor.",
             "hybridization", ("[N-]=[N+]=[N-]",), "sp2, sp, sp2",
             "The central nitrogen has two sigma directions. Each terminal nitrogen has one sigma bond and two lone pairs in this drawing."),
    _Concept("Clayden 4.2", "Lewis structures", "Introductory",
             "How many lone pairs belong to oxygen in neutral water?",
             "lone_pairs", ("O",), "2",
             "Two O-H bonds use two of oxygen's six valence electrons, leaving four nonbonding electrons."),
    _Concept("Clayden 4.8", "Lewis structures", "Introductory",
             "Give the lone-pair count on each nonhydrogen atom of acetone in input order.",
             "lone_pairs", ("CC(C)=O",), "0, 0, 0, 2",
             "Each carbon reaches four bonds. The double-bonded oxygen needs two pairs to complete its octet."),
    _Concept("Clayden 4.8", "Lewis structures", "Introductory",
             "How many lone pairs remain on each nitrogen after the triple bond forms?",
             "lone_pairs", ("N#N",), "1, 1",
             "Each nitrogen contributes three electrons to the bond and retains two as one lone pair."),

    _Concept("Clayden 7.3", "Resonance", "Introductory",
             "How many contributors does the default enumerator give for guanidinium?",
             "resonance", ("NC(=[NH2+])N",), "3",
             "Any one of the three nitrogen atoms can supply the pi bond and carry the formal positive charge."),
    _Concept("Clayden 7.4", "Resonance", "Intermediate",
             "How many contributors does the default model retain for nitrous oxide?",
             "resonance", ("[O-][N+]#N",), "2",
             "The negative charge can appear on oxygen or terminal nitrogen. Enumeration does not assign equal weights."),
    _Concept("Clayden 39.2", "Resonance", "Intermediate",
             "How many contributors are enumerated when one acetate oxygen is isotope-labelled?",
             "resonance", ("CC(=[18O])[O-]",), "2",
             "The C=O bond can be drawn to either oxygen. Moving electrons does not move the isotope."),
    _Concept("Clayden 39.2", "Resonance", "Intermediate",
             "Count the default resonance contributors of this cyclic allylic cation.",
             "resonance", ("CC(C)(C)C1C[CH+]C=CC1",), "2",
             "A pi-bond shift places the cation at the opposite end of the three-carbon allylic unit."),
    _Concept("Clayden 7.1", "Conjugation", "Intermediate",
             "Ignoring isolated double bonds, how many atoms form the conjugated system in this dienone?",
             "conjugation", ("CC(C)=CC(C)(C)C(=O)C=C(C)C",), "4",
             "A saturated carbon interrupts one path. Only the O=C-C=C segment stays connected through p orbitals."),
    _Concept("Clayden 7.1", "Conjugation", "Advanced",
             "How many atoms are connected by conjugated bonds when the amine and ester flank this alkene?",
             "conjugation", ("CN1C=C(C(=O)OCC)CCC1",), "6",
             "The nitrogen, two alkene carbons, carbonyl carbon and both ester oxygens belong to the connected system."),
    _Concept("Clayden 7.1", "Conjugation", "Intermediate",
             "What conjugated span remains when the ring alkene is separated from both nitrogen and ester?",
             "conjugation", ("CN1CC(C(=O)OCC)C=CC1",), "3",
             "The ester oxygen can donate into the carbonyl. Saturated positions isolate the alkene."),
    _Concept("Clayden 7.3", "Conjugation", "Introductory",
             "How many distinct atoms belong to the connected pi network of naphthalene?",
             "conjugation", ("c1ccc2ccccc2c1",), "10",
             "The six-membered rings share two atoms. Count each junction only once."),
    _Concept("Clayden 7.9", "Conjugation", "Introductory",
             "How many atoms participate in the conjugated unit of dimethylformamide?",
             "conjugation", ("CN(C)C=O",), "3",
             "The nitrogen lone pair overlaps with the carbonyl pi system. Neither methyl carbon extends it."),
    _Concept("Clayden 34.2", "Conjugation", "Intermediate",
             "Give the sizes of the two separate conjugated systems, smaller first.",
             "conjugation", ("C=CC(=C)CCc1ccccc1C(=O)C=C",), "4, 10",
             "The diene contributes four atoms. The benzene ring and the attached enone supply six plus four."),
    _Concept("Clayden 34.3", "Conjugation", "Advanced",
             "List connected conjugated atom counts in increasing order, including ester lone-pair donors.",
             "conjugation", (r"C/C=C/C=C/COC(=O)/C=C(\C(=O)O)C",), "4, 8",
             "A methylene separates the diene from the unsaturated ester and acid. Each carboxyl group adds three atoms to the latter network."),
    _Concept("Clayden 35.3", "Conjugation", "Advanced",
             "How large is the connected conjugated system when two alkenes share a carbonyl acceptor?",
             "conjugation", ("CC(C)=CC(=O)C1=CCCC1",), "6",
             "Both alkenes connect to the same carbonyl. This is a cross-conjugated network, not a linear triene."),

    _Concept("Clayden 7.5", "Aromaticity", "Advanced",
             "How does the aromaticity model classify this unsaturated six-membered lactone?",
             "aromaticity", ("O=c1cccco1",), "aromatic",
             "Donation from the ring oxygen allows a six-electron ring contributor with negative charge on the external oxygen."),
    _Concept("Clayden 7.6", "Aromaticity", "Intermediate",
             "Classify the fused ring system of indole with its N-H group intact.",
             "aromaticity", ("c1ccc2[nH]ccc2c1",), "aromatic",
             "The pyrrole-like nitrogen supplies two electrons to the ten-electron fused system."),
    _Concept("Clayden 7.6", "Aromaticity", "Advanced",
             "Does the fused five-seven ring system of azulene qualify as aromatic? Give the classification.",
             "aromaticity", ("c1ccc2cccc-2cc1",), "aromatic",
             "A ten-electron perimeter spans the two rings. Neither ring needs to be a benzene ring."),
    _Concept("Clayden 7.6", "Aromaticity", "Advanced",
             "Classify the fused purine system in this adenine tautomer.",
             "aromaticity", ("Nc1ncnc2[nH]cnc12",), "aromatic",
             "The N-H nitrogen donates a lone pair to the fused circuit. Pyridine-like lone pairs lie outside it."),
    _Concept("Clayden 7.7", "Aromaticity", "Intermediate",
             "Classify neutral cyclooctatetraene allowing its usual nonplanar geometry.",
             "aromaticity", ("C1=CC=CC=CC=C1",), "nonaromatic",
             "With eight pi electrons a planar circuit would be unfavorable. The tub conformation avoids continuous planar overlap."),
    _Concept("Clayden 7.7", "Aromaticity", "Intermediate",
             "How is the eight-membered dianion classified after two electrons are added?",
             "aromaticity", ("[CH-]1C=CC=C[CH-]C=C1",), "aromatic",
             "Three double bonds plus two anionic lone pairs provide ten pi electrons, satisfying the 4n + 2 count."),
    _Concept("Clayden 35.4", "Aromaticity", "Introductory",
             "Give the aromaticity classification of the cyclopentadienyl anion.",
             "aromaticity", ("[CH-]1C=CC=C1",), "aromatic",
             "The anionic lone pair joins two pi bonds to make a closed six-electron circuit."),

    _Concept("Clayden 14.1", "Stereochemistry", "Introductory",
             "How many distinct configurations does this hydroxy diacid have, counting the starting structure?",
             "isomers", ("CC(O)(CC(=O)O)CC(=O)O",), "1",
             "The alcohol carbon bears two identical carboxymethyl arms and is not stereogenic."),
    _Concept("Clayden 14.4", "Stereochemistry", "Intermediate",
             "How many enantiomer pairs are enumerated with a double bond at the shared ring edge?",
             "pairs", ("C1CCC2=C(C1)COC2",), "0",
             "Both junction atoms are trigonal. Neither provides a tetrahedral stereocenter."),
    _Concept("Clayden 14.4", "Stereochemistry", "Intermediate",
             "How many configurations are enumerated with just one saturated junction atom?",
             "isomers", ("C1CC=C2C(C1)COC2",), "2",
             "The remaining tetrahedral junction has distinct ring paths and can take either configuration."),
    _Concept("Clayden 14.4", "Stereochemistry", "Advanced",
             "Count unique configurations for the symmetric fused skeleton, including any meso form.",
             "isomers", ("C1=CCC2C(C1)COC2",), "3",
             "Interchanging the two equivalent junctions merges two assignments. One self-mirror form accompanies an enantiomer pair."),
    _Concept("Clayden 14.4", "Stereochemistry", "Advanced",
             "How many enantiomer pairs does the graph model find for the unsymmetrically placed alkene?",
             "pairs", ("C1C=CC2C(C1)COC2",), "2",
             "The alkene makes the two junctions inequivalent. Four assignments give two mirror pairs before any strain assessment."),
    _Concept("Clayden 14.5", "Stereochemistry", "Introductory",
             "How many stereoisomers can this hydroxymethyl-substituted lactone encode?",
             "isomers", ("O=C1CC(CO)CO1",), "2",
             "One direction around the ring reaches oxygen first and the other reaches a carbonyl carbon. The side-chain-bearing carbon is stereogenic."),
    _Concept("Clayden 14.7", "Stereochemistry", "Intermediate",
             "Assign the CIP letter at the specified alpha carbon of cysteine.",
             "cip", ("N[C@@H](CS)C(=O)O",), "R",
             "Nitrogen ranks first. Sulfur on the next layer puts the side chain ahead of the carboxyl carbon."),
    _Concept("Clayden 14.8", "Stereochemistry", "Advanced",
             "How many unique inositol configurations survive symmetry reduction?",
             "isomers", ("OC1C(O)C(O)C(O)C(O)C1O",), "9",
             "Rotation and reversal of the ring identify many up-down patterns. Seven self-mirror forms and one mirror pair remain."),
    _Concept("Clayden 15.7", "Stereochemistry", "Intermediate",
             "Is this substituted sulfur heterocycle meso in the tetrahedral mirror test?",
             "meso", ("C[C@H]1CC(C)(C)C[C@@H](C)S1",), "yes",
             "Exchanging the two paths from sulfur superposes the inverted centers on the original structure."),
    _Concept("Clayden 33.3", "Stereochemistry", "Advanced",
             "List the CIP labels in atom order. Use ? for a stereocenter without an assignment.",
             "cip", ("CC[C@@H](C)C(S(=O)(=O)c1ccccc1)CC[C@@H](C)CCOCc1ccccc1",), "R, ?, R",
             "Both methyl-bearing centers are specified. The sulfone-bearing carbon has four distinct substituents but no configuration marker."),
    _Concept("Clayden 35.8", "Stereochemistry", "Advanced",
             "Is this four-center pyrrolidine derivative meso? Compare the complete tetrahedral mirror.",
             "meso", ("c1ccccc1N1[C@H](c2ccccc2)[C@H](C(=O)OCC)[C@H](C(=O)OCC)[C@H]1c1ccccc1",), "no",
             "Matching pairs of substituents permit a connectivity symmetry, but that exchange does not superpose all four inverted centers."),
    _Concept("Clayden 36.6", "Stereochemistry", "Advanced",
             "Assign R or S to the fully substituted carbon between aldehyde and ester.",
             "cip", ("C[C@@](C=O)(c1ccccc1)C(=O)OCC",), "S",
             "The ester carbon sees three oxygens by duplicate-atom counting. The aldehyde sees two oxygens and hydrogen, ahead of phenyl and methyl."),

    _Concept("Clayden 2.10", "Molecular formula", "Introductory",
             "What molecular formula fits this five-membered lactam, including the implicit N-H?",
             "formula", ("O=C1CCCN1",), "C4H7NO",
             "Three methylene groups and one N-H give seven hydrogens. The ring and carbonyl account for two unsaturations."),
    _Concept("Clayden 13.8", "Molecular formula", "Intermediate",
             "Give the molecular formula of this nitro-substituted aminopyridine.",
             "formula", ("CCCNc1ccc([N+](=O)[O-])cn1",), "C8H11N3O2",
             "Three ring hydrogens, seven propyl hydrogens and one N-H give eleven. The two nitro charges cancel."),
    _Concept("Clayden 3.2", "Carbon NMR", "Introductory",
             "How many distinct carbon environments are expected in ethyl benzoate?",
             "carbons", ("CCOC(=O)c1ccccc1",), "7",
             "The monosubstituted ring gives four environments. The ester carbonyl and the ethyl group add three."),
    _Concept("Clayden 3.8", "Carbon NMR", "Introductory",
             "How many carbon signals remain when the tert-butyl methyl groups are equivalent?",
             "carbons", ("CC(=O)NC(C)(C)C",), "4",
             "Count the acetyl methyl, carbonyl, quaternary carbon and the set of three equivalent methyl groups."),
    _Concept("Clayden 3.9", "Carbon NMR", "Intermediate",
             "How many carbon environments does the adamantane cage produce?",
             "carbons", ("C1C2CC3CC1CC(C2)C3",), "2",
             "All bridgehead CH sites are equivalent, as are all bridging methylene sites."),
    _Concept("Clayden 3.9", "Carbon NMR", "Introductory",
             "How many separate carbon resonances does para-benzoquinone give by symmetry?",
             "carbons", ("O=C1C=CC(=O)C=C1",), "2",
             "The two carbonyls form one set and all four vinylic carbons form another."),
    _Concept("Clayden 3.9", "Carbon NMR", "Advanced",
             "Count carbon environments in the neutral symmetric drawing of this chelator.",
             "carbons", ("O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O",), "3",
             "All four acid arms match. They give one carboxyl and one methylene set; the central ethylene bridge gives a third."),
    _Concept("Clayden 3.10", "Carbon NMR", "Intermediate",
             "How many carbon environments are left in the 1,3,5-tri-tert-butylbenzene graph?",
             "carbons", ("CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1",), "4",
             "The ring has substituted and proton-bearing sites. The tert-butyl groups add one central and one methyl environment."),
    _Concept("Clayden 13.2", "Carbon NMR", "Introductory",
             "How many carbon signals distinguish the sites in this symmetric diketone?",
             "carbons", ("CC(=O)CCC(C)=O",), "3",
             "Reading from either end gives the same sequence of methyl, carbonyl and methylene carbons."),
    _Concept("Clayden 13.10", "Carbon NMR", "Intermediate",
             "Count carbon environments in para-isopropylanisole in an achiral medium.",
             "carbons", ("COc1ccc(C(C)C)cc1",), "7",
             "Four ring environments combine with methoxy, methine and one shared isopropyl methyl signal."),
    _Concept("Clayden 18.3", "Carbon NMR", "Intermediate",
             "How many distinct carbon sites occur in the keto form of ethyl acetoacetate?",
             "carbons", ("CCOC(=O)CC(C)=O",), "6",
             "The ester and ketone ends differ, so neither the carbonyls nor the methyl groups are equivalent."),
    _Concept("Clayden 18.8", "Carbon NMR", "Advanced",
             "How many carbon environments does this spirocyclic diester have by symmetry?",
             "carbons", ("CC1(C)OC(=O)C2(CC2)C(=O)O1",), "5",
             "Count paired methyls, paired carbonyls, paired cyclopropane methylenes, the spiro atom and the acetal carbon."),
    _Concept("Clayden 13.4", "Proton NMR", "Intermediate",
             "List the predicted proton counts per signal, smallest first, for this unsaturated lactone.",
             "integrals", ("CC1=CC(C)(C)OC(=O)C1",), "1, 2, 3, 6",
             "A vinyl proton, a methylene, one alkene methyl and a pair of equivalent methyl groups give the four areas."),
    _Concept("Clayden 18.3", "Proton NMR", "Introductory",
             "Give the two absolute proton integrals for methyl pivalate in increasing order.",
             "integrals", ("COC(=O)C(C)(C)C",), "3, 9",
             "The methoxy group contributes three protons and the three equivalent tert-butyl methyls contribute nine."),
    _Concept("Clayden 21.5", "Proton NMR", "Intermediate",
             "Give the proton counts per environment for para-fluoronitrobenzene, ignoring splitting by fluorine.",
             "integrals", ("Fc1ccc([N+](=O)[O-])cc1",), "2, 2",
             "Two protons are ortho to fluorine and two are meta. Coupling changes line shape, not the total area of each set."),
    _Concept("Clayden 21.5", "Proton NMR", "Intermediate",
             "What absolute proton integrals result from the symmetry of this dinitrobiphenyl?",
             "integrals", ("O=[N+]([O-])c1ccc(-c2ccc([N+](=O)[O-])cc2)cc1",), "4, 4",
             "Each para-substituted ring gives two pairs. Matching the rings doubles each pair to four protons."),
    _Concept("Clayden 37.7", "Proton NMR", "Introductory",
             "List proton counts per signal, smallest first, including the aldehyde proton.",
             "integrals", ("O=Cc1ccc(Cl)cc1",), "1, 2, 2",
             "The aldehyde supplies a single proton. Reflection through the para substituents pairs the four aromatic protons."),
)
