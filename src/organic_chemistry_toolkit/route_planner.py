"""Bounded inventory-aware route search with forward replay of every transformation."""

from functools import lru_cache, partial
from heapq import heappop, heappush
from html import escape
from itertools import chain as concatenate, count
from collections import Counter
from contextvars import ContextVar

import pandas as pd
from IPython.display import HTML, display
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import rdChemReactions

from ._ring_extensions import _AMINOTHIAZOLE, _MITS_SECONDARY, _PYRIDINES, _HALO_CLOSURE, _BROMINATE
from ._isoxazole_routes import _ACYLATIONS, _CLOSURES
from ._thp_routes import _PROTECT as _DHP, _RELEASE as _THP_RELEASE
from ._explicit_transfers import _PEROXY, _FLUORIDE_CN, _BOC_ALKYL, _BOC_TRANSFER
from . import _donor_roles461, _transfer466
from . import _nitrile467
from . import _partners468, _snar469, _nitrogen469, _aromatic469
from . import _assembly470, _closures474, _donors479
from . import _transfer480, _aminoalcohol480, _thiourea480, _fluoride495, _formyl496, _benzylic479
from . import _sulfur481, _azine481, _ester_release, _donors481, _aryl500, _capture501
from . import _protection501, _hetero501
from . import _capture503, _release502, _haloamide502, _secondary502, _dihalide502, _lactam502, _halogen502
from . import _oxadiazolone487, _sulfonyl487, _carbamate487, _azole487
from . import _phenoxy488, _peracid489, _isoxazoline489, _sulfonyl491, _nitrile493, _amines494
from . import _aminomethyl458, _condensations468, _indole507
from . import _pyrimidinone508
from . import _methyl513
from . import _heterohalogen515
from . import _furan533
from . import _diimide537
from . import _diol509
from . import _oxygen517
from . import _hydroxy_acid523
from ._advanced_families import _PYRIMIDINE as _HYDROXYPYRIMIDINE
from ._alcohol_donors import _ACETYL, _CARBONATE
from ._acyl_partners import _ACTIVATIONS
from ._diol_masks import _KETONE as _KETONE_MASKS, _RELEASE as _DIOL_RELEASE
from ._site_closures import _THIOL as _THIOESTER_RELEASE
from ._retained_esters import _ester_handles, _phenolic_acyl_handles, _precursors as _ester_precursors
from ._reduction_extent import _CARBAMATE, _DIAMIDE
from ._partners511 import _OPEN as _AZIRIDINIUM_OPEN
from . import _benzyl503, _hydrazine503
from . import _nitrogen504
from . import _aryl531, _cyclic_ethers, _fused_lactam, _pyridone_transfer, _stock_condensations, _triazole_transfer
from ._nitrogen_donors import _CYANO as _INDOLE_CN, _DIAZO as _EXPLICIT_DIAZO
from ._nitrogen_donors import _WATER as _DIAZO_WATER
from . import _dichloride_annulation, _primary_transfer, _pyrrole_acylation, _urea_arylation
from . import _aldoxime_ethers, _amidoxime_anhydrides, _epoxide_transfer, _formyl_transfer, _oxalate_routes
from ._sulfur_donors import _FAMSO, _METHYLTHIO
from ._nitrogen_assembly import _ENAMINONE, _PYRIMIDINE, _SECONDARY_UREA, _UREA
from ._site_competition import (
    _ACYL_X, _ALKYLATIONS, _ALPHA_X, _ANILIDE, _ETHERS, _FREE_AMINE, _THIOETHER,
    _alkylation_conflict, _carbonyl_conflict, _conflict, _haloamine,
)
from ._acyl_discovery import _AMMONOLYSIS
from ._benzylic_ketone import _OXIDATION as _BENZYLIC_KETONE
from . import _allyl_phenols, _aminouracil, _gould_jacobs, _quinazoline
from . import _stock_extensions as _ext
from . import _partner_capture
from ._advanced_families import (
    _AMINE_ANHYDRIDE, _KETONE_ACYL, _DIKETONE_RING, _DINITRILE_RING, _BIS_HALIDE,
    _NBH, _AUX_RELEASE, _ACYL_AUX, _GASSMAN, _DESULFURIZE, _BENZYLIC_HYDROGENOLYSIS, _C4_RING, _ALKYNE_RELEASE,
    _AMMONIA, _CN_ALKYL, _CN_ARYL, _LACTAM, _NBZ, _NBZ2, _OXADIAZOLE, _S_OXYGENS, _HANTZSCH,
    _NBS_RING, _CHLOROSULFONATION, _PROPIOLATE, _BENZOXAZOLE, _C5_IODINATION,
    _ALCOHOL_SOCL2, _ALKYL_THIOETHER, _ARYL_THIOETHER,
    _ARYL_OBZ, _ARYL_ALCOHOL, _AZA_STEPS, _DOEBNER, _cyanide_fragment, _oxidation_profile,
    _HCN_ADDITION, _NH_IMINE, _STRECKER, _AZINE_ALCOHOL, _ARYL_AMMONIA, _AZINE_AMMONIA, _OXIME_CAPTURE,
    _SULFONYL, _SULFONAMIDE,
    _CN_SULFONATE, _VINYL_ETHER, _O_SULFONYL, _SULFAMOYL, _PYRAZOLE_CHLORINATION,
    _NBS_METHYL, _BENZOTHIAZOLE, _URACIL_ALKYL, _CN_ACTIVATION,
)
from ._frontier import _cost, _forward_index, _frontier_priority, _priority_function
from ._skeleton import _can_trace, _compare, _cuts, _skeleton, _trace_route
from .core import molecule
from .planning import _AMINATIONS, _syn_key, _syn_size, reaction_outcomes
from .prediction import predict_reaction
from .reactions import _stereo_check, _retrosynthesis
from ._disconnections import _DEOXYGENATIONS
from .registry import reaction_registry
from . import _enol_ether


_DIAZONIUM = Chem.MolFromSmarts("c[N+]#N")
_RESTORE_AMINE = rdChemReactions.ReactionFromSmarts(
    "[cH;+0;$(c1ccccc1),$(c1nccs1),$(c1cnccc1),$(c1cccnc1):1]>>[cH0:1]N")
_TRANSIENT = (
    (_DIAZONIUM, ("Sandmeyer ", "diazonium ", "Balz-Schiemann ", _assembly470._AZO)),
    (Chem.MolFromSmarts("[#6][Mg]"), ("Grignard ", "Kumada ", "Weinreb Grignard ",
                                     "ester Grignard acyl substitution", "aryl boronic acid preparation")),
    (Chem.MolFromSmarts("[#6][Li]"), ("organolithium ", "Weinreb organolithium ")),
    (Chem.MolFromSmarts("[C-][P+]"), ("Wittig reaction",)),
)
_HALOARENE = Chem.MolFromSmarts("c[F,Cl,Br,I]")
_BENZYLIC_HALIDE = Chem.MolFromSmarts("c[CX4][Cl,Br,I]")
_PHENOL = Chem.MolFromSmarts("c[OH]")
_ESTER_LINK = Chem.MolFromSmarts("[#6]C(=O)O[#6]")
_SIDE_CHAIN_ALKENE = Chem.MolFromSmarts("[CH,CH2]=[CH,CH2]")
_PRIMARY_HALIDE = Chem.MolFromSmarts("[CX4;H2,H3][Cl,Br,I]")
_TERT_ESTER = Chem.MolFromSmarts("[#6]C(=O)OC([CH3])([CH3])[CH3]")
_DIKETONE_TRAP = Chem.MolFromSmarts("[#6]C(=O)[CX4;H1,H2]C(=O)[#6]")
_SMALL_ESTER = Chem.MolFromSmarts("[#6]C(=O)O[CH3,$([CH2][CH3])]")
_BOC_MASK = Chem.MolFromSmarts("NC(=O)OC(C)(C)C")
_TRIFLUOROACETAMIDE = Chem.MolFromSmarts("NC(=O)C(F)(F)F")
_TRITYL_AZOLE = Chem.MolFromSmarts("n-C(-c)(-c)-c")
_FMOC_MASK = Chem.MolFromSmarts("NC(=O)OCC1c2ccccc2-c2ccccc21")
_FMOC_HANDLE = Chem.MolFromSmarts("C(=O)OCC1c2ccccc2-c2ccccc21")
_STOCK_AMINE_MASKS = (
    ("Boc", _BOC_MASK, "Boc deprotection"),
    ("Cbz", Chem.MolFromSmarts("NC(=O)O[CH2]c1ccccc1"), "Cbz amine deprotection"),
    ("Fmoc", _FMOC_MASK, "Fmoc deprotection"),
)
_AMINE_RELEASES = frozenset(rx for _, _, rx in _STOCK_AMINE_MASKS)
_BOC_DONOR = Chem.MolFromSmarts("CC(C)(C)OC(=O)OC(=O)OC(C)(C)C")
_ACYL_CHLORIDE = Chem.MolFromSmarts("[#6][C](=O)Cl")
_PROTIC_DONOR = Chem.MolFromSmarts("[OH,SH,NH,NH2]")
_ALDEHYDE = Chem.MolFromSmarts("[CH](=O)[#6]")
_ENONE = Chem.MolFromSmarts("[#6]-[CX3](=O)-C=C")
_KETONE = Chem.MolFromSmarts("[#6]C(=O)[#6]")
_DEOXY_ACYL = Chem.MolFromSmarts("[$(C(=O)[F,Cl,Br,I]),$(C(=O)O[#6])]")
_YNONE = Chem.MolFromSmarts("[#6]-C(=O)-C#C")
_BORANE_CONFLICT = Chem.MolFromSmarts(
    "[$(C=,#C),$(C#N),$([CH]=O),$(C(=O)([#6])[#6]),$([N;!$(N-[C,S,P]=O)]-[CX4])]")
_FREE_ACID = Chem.MolFromSmarts("[#6]C(=O)[OH]")
_ALCOHOL = Chem.MolFromSmarts("[CX4][OH]")
_ANILINE = Chem.MolFromSmarts("c[N;H1,H2;+0;!$(NC=O);!$(NS=O)]")
_SECONDARY_ANILIDE = Chem.MolFromSmarts("c[N;D3;+0]([CX4])-!@C(=O)[#6]")
_SULFONAMIDE_NH = Chem.MolFromSmarts("[#6]S(=O)(=O)[NH,NH2]")
_PEROXYACID = Chem.MolFromSmarts("[OH]OC(=O)[#6]")
_BASE_SENSITIVE = Chem.MolFromSmarts("[$(C(=O)[O,Cl,Br]),$(C=O),$([CX4][Br,I]),$([O;r3])]")
_PRIMARY_ALCOHOL = Chem.MolFromSmarts("[CH2;X4][OH]")
_FREE_THIOL = Chem.MolFromSmarts("[SH;D1;+0]-[CX4,c]")
_THIOESTER = Chem.MolFromSmarts("[#6]C(=O)S[#6]")
_ACETAL_SITE = Chem.MolFromSmarts("[CX4](-[OX2])-[OX2]")
_OPEN_ACETALS = (
    ("dimethyl", Chem.MolFromSmarts("[CH](-O[CH3])-O[CH3]")),
    ("diethyl", Chem.MolFromSmarts("[CH](-O[CH2][CH3])-O[CH2][CH3]")),
)
_VINYL_MASK = Chem.MolFromSmarts("[CH2]=[CH]O[CX4]")
_SULFONYL_CHLORIDE = Chem.MolFromSmarts("[#6]S(=O)(=O)Cl")
_ANHYDRIDE_HANDLE = rdChemReactions.ReactionFromSmarts(
    "[#6:1][C:2](=[O:3])-!@OC(=O)[#6]>>[*:1][C:2](=[O:3])Cl")
_SULFONATE_HANDLE = rdChemReactions.ReactionFromSmarts(
    "[CX4:1][O:2]-!@S(=O)(=O)[#6]>>[C:1][O:2]S(=O)(=O)C")
_FROM_MESYLATE = rdChemReactions.ReactionFromSmarts(
    "[CX4:1][O:2]S(=O)(=O)[CH3]>>[C:1][OH:2]")
_METAL_ADDITIONS = ("Grignard addition", "organolithium addition")
_AZINE_AMINATIONS = (*_transfer466._AZINES, *_hetero501._STEPS, "chloroazine substitution with a primary amine",
                      "chloroazine substitution with a secondary amine")
_THIOUREA_RIVALS = {
    _thiourea480._CLOSURES[kind, halogen]: _thiourea480._CLOSURES[other, halogen]
    for halogen in ("Cl", "Br")
    for kind, other in (("N-arylaminothiazole", "3-substituted 2-iminothiazoline"),
                        ("3-substituted 2-iminothiazoline", "N-arylaminothiazole"))
}
_OTHER_CAPTURE = {**_THIOUREA_RIVALS, **_sulfonyl487._RIVALS, **_aryl531._OTHER_SITE,
                  **_isoxazoline489._RIVALS,
                  **dict(zip(_donors481._TRIAZOLE, reversed(_donors481._TRIAZOLE))),
                  _transfer466._UREA: _transfer466._CARBAMATE,
                  **_pyridone_transfer._OTHER_SITE, **_urea_arylation._OTHER_SITE,
                  **_oxalate_routes._OTHER_SITE, **_amidoxime_anhydrides._OTHER_SITE}
_PEROXY_TRANSFERS = {"epoxidation": _PEROXY, "sulfide to sulfoxide": _peracid489._FIRST,
                     "sulfoxide to sulfone": _peracid489._SECOND}
_IMPLICIT_PARTNER = {
    _capture501._PEROXIDE: "nitrile partial hydrolysis",
    _partners468._HYDRATE: "nitrile partial hydrolysis",
    _sulfonyl491._TRIFLATE: "phenol triflation",
    _ext._DITHIANE: "dithiane formation",
    "phenol Williamson synthesis": "phenol methylation",
    _EXPLICIT_DIAZO: "aniline diazotization",
    _DIAZO_WATER: "diazonium hydrolysis",
    _BOC_TRANSFER: "Boc amine protection",
    _amines494._MIXED: "Boc amine protection",
    _amines494._SECONDARY: "Boc amine protection",
    _transfer466._BOC: "Boc amine protection",
    _transfer466._CYANO: "cyanohydrin formation",
    _AMMONOLYSIS: "ester ammonolysis",
    _KETONE_MASKS[0]: "cyclic ketal protection",
    _KETONE_MASKS[1]: "six-membered ketal protection",
    **{name: "acid chloride formation" for name in _ACTIVATIONS},
    _ACETYL: "acetyl alcohol protection",
    _hydroxy_acid523._ACETYL: "acetyl alcohol protection",
    **{name: implicit for implicit, name in _PEROXY_TRANSFERS.items()},
    _DHP: "THP alcohol protection",
    _BROMINATE: "ketone alpha bromination",
    _donors481._ALPHA: "ketone alpha bromination",
    "Gattermann-Koch formylation with CO": "Gattermann-Koch formylation",
    _ALCOHOL_SOCL2: "alcohol to chloride",
    _NBS_RING: "aromatic bromination",
    _donors479._IODO: "aromatic iodination",
    **{name: "aromatic " + kind for name, (_, kind, _) in zip(_halogen502._STEPS, _halogen502._HALOGENS)},
    _donors479._BROMO: "aromatic bromination",
    _formyl496._BROMINE: "aromatic bromination",
    _donors479._CHLORO: "aromatic chlorination",
    _quinazoline._BROMINE: "aromatic bromination",
    _C5_IODINATION: "aromatic iodination",
    _NBS_METHYL: "benzylic bromination",
    _PYRAZOLE_CHLORINATION: "aromatic chlorination",
    _ARYL_ALCOHOL: "SNAr methoxylation",
    _ARYL_AMMONIA: "SNAr amination",
    _AZINE_AMMONIA: "SNAr amination",
    _OXIME_CAPTURE: "oxime formation",
    _CN_SULFONATE: "sulfonate to nitrile",
    _CN_ALKYL: "halide to nitrile",
    _CN_ARYL: "aryl halide cyanation",
    "Grignard addition to CO2": "Grignard carboxylation",
    "aldehyde protection with ethylene glycol": "cyclic acetal protection",
    "aldehyde protection with 1,3-propanediol": "six-membered acetal protection",
}


def _cautions(reaction, inputs, target=None):
    """Qualify a structural match when the simplified template omits competing chemistry."""
    substrate = Chem.MolFromSmiles(inputs[0])
    notes = []
    if reaction in _benzyl503._STEPS and _benzyl503._conditional(
            reaction, tuple(map(Chem.MolFromSmiles, inputs))):
        notes.append(_benzyl503._NOTE)
    if reaction in _dihalide502._STEPS:
        notes.append(_dihalide502._WARNING)
    if reaction in _capture501._REDUCTIONS:
        notes.append("Check ester survival and amine coordination. "
                     + ("Allow for amine–borane complexes and release the amine on workup."
                        if reaction == _capture501._REDUCTIONS[0] else
                        "Check imine capture, secondary amine formation and hydrogenolysis."))
    if reaction == "amide dehydration" and substrate.HasSubstructMatch(_FREE_AMINE):
        notes.append("The substrate has a free amine. Check competing acylation or cyclization "
                     "and whether a separate protection step is needed.")
    if reaction in (*_aryl500._STEPS, _aromatic469._LACTAM):
        notes.append("Check catalyst compatibility, dehalogenation and further arylation. "
                     + ("O-arylation and enolization can compete." if reaction == _aromatic469._LACTAM
                        else "The secondary amine can undergo a second coupling."))
    if reaction in _transfer480._SECONDARY and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[NH0;D3]1(-[CX4])CC[NH]CC1")):
        notes.append("The other piperazine nitrogen can be quaternized. No site preference is assigned.")
    if reaction == "borane carboxylic acid reduction":
        notes.append("Control borane exposure and check coordination or reduction of other groups before workup.")
    if reaction == _partners468._IONIC and substrate.HasSubstructMatch(Chem.MolFromSmarts("C#C")):
        notes.append("The propargylic site can rearrange to an allene. Alkyne retention is conditional.")
    if reaction == "aryl halide amination" and any(Chem.CanonSmiles(s) == "C1CNCCN1" for s in inputs):
        notes.append("Use excess piperazine and limiting aryl bromide. Both NH sites are equivalent; check bis-arylation.")
    if reaction == "alkyne complete hydrogenation" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("c-C#C-[#6]")):
        notes.append("Check hydrogenolysis of benzyl groups, dehalogenation and reduction of other unsaturated sites.")
    if reaction == "alkene hydrogenation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[n,NX3]")):
        notes.append("Nitrogen may bind the catalyst. Check catalyst activity and heteroarene survival.")
    if reaction == "alcohol dehydration" and substrate.HasSubstructMatch(_FREE_AMINE):
        notes.append("Acid will also protonate the amine. Restore the free base before using it as a nucleophile.")
    if reaction == _partners468._SULFONYL:
        notes.append("Compare aryl N-sulfonylation and multiple sulfonylations; the cyclic site is not assured.")
    if reaction == _partners468._ALKYL:
        notes.append("E2 can dominate substitution of a secondary bromide. No new configuration is assigned.")
    if reaction == "benzylic bromination" and substrate.HasSubstructMatch(_PHENOL):
        notes.append("Free phenol activates ring bromination. Check protection and competing oxidation.")
    if reaction == "ester hydrolysis" and substrate.HasSubstructMatch(Chem.MolFromSmarts("o:c(=O)")):
        notes.append("The lactone can open during hydrolysis. Check reclosure on acidification and decarboxylation.")
    if reaction == "secondary aliphatic amine addition to alkyl isocyanate" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("C=C-C(=O)O")):
        notes.append("Check competing aza-Michael addition before trapping the free amine.")
    if reaction in ("acid chloride formation", "carboxylic acid activation with thionyl chloride") and substrate.HasSubstructMatch(_FREE_AMINE):
        notes.append("Free amine can capture the acid chloride. Check protonation, protection "
                     "and competing intra- or intermolecular acylation before activation.")
    if reaction in _AMINATIONS and any(Chem.MolFromSmiles(s).HasSubstructMatch(_ACYL_X) for s in inputs):
        notes.append("Amine capture and water from imine formation threaten the acyl halide. "
                     "Consider reductive amination before acid chloride formation.")
    if reaction == _INDOLE_CN:
        notes.append("Check N capture and carboxamide formation. DMF precedes aqueous workup.")
    if reaction in _METHYLTHIO:
        notes.append("Hot aqueous base is assumed. Check dehalogenation and acetal survival. "
                     "MeSOH is a formal sulfur balance, not a stable isolated coproduct.")
    if reaction == _FAMSO:
        notes.append("Compare E/Z products and incomplete dehydration. Avoid acidic hydrolysis of the adduct.")
    if reaction == _ENAMINONE:
        notes.append("Use DMF-DMA, not DMF. Compare E/Z enaminones and exclude moisture.")
        if substrate.HasSubstructMatch(_PHENOL):
            notes.append("Check competing phenol methylation and possible cyclization.")
    if reaction == _assembly470._AZO:
        notes.append("Couple immediately in cold solution; check pH and compare ortho and para capture.")
    if reaction == _PYRIMIDINE:
        notes.append("Use free guanidine. Check competing displacement on halogenated rings.")
    if reaction == _UREA:
        notes.append("Assume exocyclic amine capture under dry conditions. Check competing ring nitrogen.")
    if reaction == _SECONDARY_UREA:
        notes.append("Use the free base after any acidic deprotection. Water can consume the isocyanate.")
    if reaction in _partner_capture._CAPTURES:
        notes.append("Use a dry free base, not an amine salt. Check competing capture and excess donor.")
        if _partner_capture._CAPTURES[reaction][1] == _partner_capture._ACYL:
            notes.append("Acyl substitution may compete with addition at N=C=S.")
    if reaction == _partner_capture._ACTIVE:
        notes.append("Check competing hydrolysis and the reactivity of the free amine.")
    if reaction == _partner_capture._LACTAM:
        notes.append("Use the free base without strong base. Check competing lactam N capture.")
    if reaction == _partner_capture._PHOSPHONATE:
        notes.append("Preform the carbanion before adding ester. Check enolization and overacylation.")
    if reaction == _AMMONOLYSIS and substrate.HasSubstructMatch(Chem.MolFromSmarts("[NH]C(=O)[NH]")):
        notes.append("Assume ester substitution before urea cleavage. Check hydrolysis and aryl halide displacement.")
    if reaction.startswith(_formyl_transfer._BENZYL):
        notes.append("Form the alkoxide before ortho metalation. Check benzylic reaction and "
                     "cyclization of the aldehyde to a five-membered hemiacetal.")
    if reaction.startswith(_formyl_transfer._AZOLE):
        notes.append("Assumes C2 metalation before formamide addition. Check ring opening and competing lithiation.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("c=O")):
            notes.append("Check survival of the xanthine-like carbonyls under the metalation conditions.")
    if reaction in _epoxide_transfer._OPEN:
        notes.append("Assumes attack at the terminal carbon. Check internal attack and other ring sites.")
    if reaction in _epoxide_transfer._YLIDES:
        notes.append("No facial selectivity assumed. Check enolization and epoxide survival.")
    if reaction in _aldoxime_ethers._REDUCE:
        notes.append("Check complete N–O cleavage. Allow extra hydride for any free alcohol before workup.")
    if reaction in (*_aldoxime_ethers._CAPTURE, _aldoxime_ethers._EXTENDED):
        notes.append("E/Z geometry is unresolved. Check reversible condensation and aldehyde availability.")
    if reaction in ("aniline diazotization", _EXPLICIT_DIAZO) and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[NH2]c:cC(=O)[OH]")):
        notes.append("An ortho carboxyl group can promote loss of nitrogen and carbon dioxide to form benzyne.")
    if reaction.startswith("NaBH4 ") and substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")):
        notes.append("Free acid consumes borohydride. Neutralize to carboxylate before reduction, "
                     "then acidify after the hydride workup.")
    if reaction == "phenol Williamson synthesis" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[nH]")):
        notes.append("Use mild base and limiting electrophile. Aromatic N-alkylation can compete with O-alkylation.")
    if reaction == "phenol Williamson synthesis" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("cOS(=O)(=O)C(F)(F)F")):
        notes.append("Use mild dry carbonate conditions and check triflate cleavage. Consider forming the ether first.")
    if reaction == _sulfonyl491._TRIFLATE and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CH]=O")):
        notes.append("Check aldehyde activation by triflic anhydride and monitor the low-temperature reaction.")
    if reaction in _AZINE_AMINATIONS and substrate.HasSubstructMatch(Chem.MolFromSmarts("c[NH][CX4]")):
        notes.append("Existing alkylamino groups can deactivate the azine. Check competing N-arylation and further substitution.")
    if reaction in _primary_transfer._BY_SITE:
        donor = Chem.MolFromSmiles(inputs[1])
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]CC(=O)[#6]")):
            notes.append("Use mild carbonate base. Check carbonyl addition, rearrangement and further N-alkylation.")
        if donor.HasSubstructMatch(Chem.MolFromSmarts("c[CH]=O")):
            notes.append("Use mild anhydrous carbonate conditions and monitor addition to the formyl group.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[NH0](-c)(-[CX4])-[CX4]")):
            notes.append("Check competing quaternization of the tertiary arylamine by the haloamide.")
        if donor.HasSubstructMatch(_THIOETHER) or substrate.HasSubstructMatch(_THIOETHER):
            notes.append("Check competing sulfide alkylation to a sulfonium salt.")
        if donor.HasSubstructMatch(Chem.MolFromSmarts("c[OH]")):
            notes.append("Phenoxide O-alkylation competes. Check base equivalents and protect the phenol if needed.")
        if donor.HasSubstructMatch(Chem.MolFromSmarts("c[NH2]")):
            notes.append("An adjacent acceptor may reduce amino nucleophilicity. Exocyclic amino "
                         "alkylation and further substitution may still compete with ring N capture.")
    if reaction == _primary_transfer._AMINO and substrate.HasSubstructMatch(Chem.MolFromSmarts("[nH]")):
        notes.append("Ring N-alkylation may compete with exocyclic amino attack.")
    if reaction in _urea_arylation._STEPS:
        notes.append("Compare cyclic urea N and O capture. Check remaining activated halides for further substitution.")
    if reaction == "aromatic dehalogenation":
        notes.append("Check catalyst compatibility and further reduction, including any remaining aromatic halide.")
    if reaction in _dichloride_annulation._STEPS:
        notes.append("Check elimination, rearrangement and intermolecular alkylation before ring closure.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("c-[F,Cl,Br]")):
            notes.append("The aryl halide deactivates the ring; alkyl substitution may not offset this.")
    if reaction in _pyrrole_acylation._STEPS:
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")):
            notes.append("Check mixed anhydride formation, acid protection and decarboxylation.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)CCl")):
            notes.append("Assumes chloroacetyl survival. Check competing alkylation and hydrolysis during workup.")
    if reaction in (*_cyclic_ethers._STEPS, _oxygen517._CYCLIC):
        notes.append("Secondary substitution competes with E2. Check backside access and anti "
                     "geometry, especially trans-diaxial elimination in six-membered rings.")
    if reaction == _fused_lactam._REDUCE:
        notes.append("Requires selective nitrile hydrogenation. Check ester survival and early "
                     "cyclization; the amino ester need not be isolable.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("n")):
            notes.append("Check catalyst coordination and competing reduction of the nitrogen heterocycle.")
    if reaction in _triazole_transfer._STEPS:
        notes.append("The NH position is one possible tautomer, not a predicted preference.")
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("C=C-C(=O)O")):
            notes.append("Conjugate addition to the unsaturated ester competes with acyl substitution.")
    if reaction in (*_pyridone_transfer._STEPS, *_pyridone_transfer._FOUR):
        notes.append(f"Both N- and O-alkylation of {reaction.split()[0]} are possible. Solvent and counterion "
                     "can change the site preference; the requested connectivity is not a ranking.")
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("[nH0]")):
            notes.append("Check additional heterocycle N or O alkylation; these sites are not ranked or enumerated.")
    if reaction == _stock_condensations._PICOLINE:
        notes.append("Form the picolyl anion before adding the aldehyde. Both carbonyl faces are "
                     "accessible; check competing dehydration and ring metalation.")
    if reaction == _stock_condensations._ISOBUTENE:
        notes.append("Use acid catalysis and neutralize promptly. Check acid-labile groups and "
                     "competing polymerization of isobutene.")
    if reaction == _stock_condensations._DICARBONATE:
        notes.append("Check competing Boc protection. The two dicarbonate arms are equivalent "
                     "only for an unlabelled donor.")
    if reaction == _BOC_ALKYL:
        notes.append("Check N versus O alkylation of the carbamate anion and competing elimination.")
    if reaction in (_BOC_TRANSFER, "acid chloride aminolysis") and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(_ALCOHOL) for s in inputs):
        notes.append("Check competing O-acylation of the amino alcohol and avoid excess acyl donor.")
    if reaction in _DIOL_RELEASE:
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CH2]1Oc2ccccc2O1")):
            notes.append("Assumes mild hydrolysis; check survival of the aromatic methylenedioxy bridge.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4;H0]([OH])([#6])([#6])[#6]")):
            notes.append("Check acid-promoted dehydration of the tertiary alcohol during ketal cleavage.")
    if reaction.startswith("LiAlH4 ") and substrate.HasSubstructMatch(_FREE_AMINE):
        notes.append("Allow for hydride consumption by free N-H and amine coordination to aluminium.")
    if reaction.startswith("DIBAL-H ") and substrate.HasSubstructMatch(Chem.MolFromSmarts("NC(=O)O[#6]")):
        notes.append("Check carbamate survival and hydride loading under controlled partial reduction.")
    if reaction in _ETHERS and substrate.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H0;+0]([CX4])([CX4])[CX4]")):
        notes.append("The tertiary amine can also trap the alkyl halide. Check competing quaternization.")
    if reaction == "ester hydrolysis" and substrate.HasSubstructMatch(Chem.MolFromSmarts("NC(=O)Oc")):
        notes.append("Use mild, monitored ester cleavage. Check survival of the O-phenyl carbamate.")
    if reaction == _OXIME_CAPTURE and substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[#6]")):
        notes.append("Limit hydroxylamine and monitor the aldehyde. Check for ester attack and hydroxamate formation.")
    if reaction == _OXIME_CAPTURE and substrate.HasSubstructMatch(_ENONE):
        notes.append("The oxime can cyclize to an isoxazoline on warming under basic conditions.")
    if reaction == "Williamson ether synthesis":
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[nH0;+0;r6]")):
            notes.append("Pyridine N-alkylation may compete with O-alkylation. Check for quaternary salts.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[NH]C(=O)OC(C)(C)C")):
            notes.append("Boc reduces amine nucleophilicity, but carbamate N-alkylation can compete. "
                         "Check base, equivalents and O/N selectivity.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4][Cl,Br,I]")):
            notes.append("The alcohol also bears an alkyl halide. Check internal displacement and oligomerization.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[CX4]")):
            notes.append("Check alkoxide attack on the ester and competing enolate formation.")
    if reaction in ("phenol Williamson synthesis", "Williamson ether synthesis") and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("[CH](=O)[CX4;!H0]"))
            for s in inputs):
        notes.append("An enolizable aldehyde is present. Check base strength and competing aldol addition.")
    if reaction == "phenol Williamson synthesis" and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")) for s in inputs):
        notes.append("Allow enough base to neutralize the acid and form phenoxide. Check competing "
                     "carboxylate alkylation and elimination; acidify at workup.")
    if reaction in ("dimethyl acetal hydrolysis", "diethyl acetal hydrolysis") and substrate.HasSubstructMatch(_FREE_THIOL):
        notes.append("The liberated carbonyl can capture a free thiol. Check cyclic hemithioacetal formation.")
    if reaction == "amide formation" and substrate.HasSubstructMatch(_THIOESTER):
        notes.append("Assume selective carboxyl activation. Aminolysis of the thioester may compete.")
    if reaction == _KETONE_ACYL:
        notes.append("Preform the methyl-side enolate. Check other alpha sites and ester self-condensation.")
    if reaction == _BENZYLIC_KETONE:
        notes.append("Compare both benzylic sites and further oxidation. Require O2 and the Co(II)/NHPI catalyst system.")
    if reaction == _ext._DITHIANE:
        notes.append("Check acid consumption by basic sites and competing thiol addition to unsaturation.")
    if reaction == _ext._OXAZOLINE:
        notes.append("Check competing amidine formation and hydrolysis of the oxazoline.")
    if reaction == _ext._HYDROXYMETHYL:
        notes.append("Use dry formaldehyde after deprotonation. Do not assume retention at the alpha carbon.")
    if reaction == _ext._FURAN:
        notes.append("Check acid sensitivity, ring degradation and competing electrophilic substitution.")
    if reaction == _BENZOXAZOLE:
        notes.append("Check competing O-acylation and arrest at the open amide. "
                     "The two waters are formal bookkeeping only.")
        if any(Chem.MolFromSmiles(s).HasSubstructMatch(_BOC_MASK) for s in inputs):
            notes.append("Boc survival during activation is conditional. Check acid exposure before workup.")
    if (reaction == "ester hydrolysis" and substrate.HasSubstructMatch(_BOC_MASK)
            and substrate.HasSubstructMatch(_SMALL_ESTER) and not substrate.HasSubstructMatch(_TERT_ESTER)):
        notes.append("Use basic ester hydrolysis with brief acidification to limit premature Boc cleavage.")
    if reaction == _PROPIOLATE:
        notes.append("Use the Zn-ProPhenol premix. Check methyl transfer and aldehyde self-condensation. "
                     "No ligand configuration or facial preference is assumed.")
    if reaction == "ester hydrolysis" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[#6]C(=O)C#CC(=O)O[#6]")):
        notes.append("Check addition to the activated alkyne and stability of the ynone acid during workup.")
    if reaction == _gould_jacobs._CONDENSE:
        notes.append("Check competing ester attack. Remove ethanol before thermal ring closure.")
    if reaction == _gould_jacobs._CLOSE:
        notes.append("Check thermal stability and 4-hydroxy/4-oxo tautomerism before assigning the isolated form.")
    if reaction == _gould_jacobs._DECARB:
        notes.append("Use the free acid, not its ester. Check for incomplete decarboxylation and decomposition.")
    if reaction == _allyl_phenols._CLAISEN:
        notes.append("Compare available ortho positions and check thermal stability.")
    if reaction == _allyl_phenols._CLOSURE:
        notes.append("No face preference at C2. Check alkene isomerization and ester survival under hot aluminum alkoxide.")
    if reaction == _CHLOROSULFONATION:
        notes.append("Compare ring positions and further substitution. Check amide survival and sulfonyl chloride hydrolysis.")
    if reaction == _quinazoline._BROMINE:
        notes.append("Compare open ortho and para sites. Check further bromination and quench excess Br2.")
    if reaction == _quinazoline._RING:
        notes.append("Check activated halides and remove residual bromine before adding guanidine.")
    if reaction in (_DIKETONE_RING, _C4_RING):
        notes.append("Compare pyrazole N-H tautomers before counting distinct products.")
    if reaction == _ALKYNE_RELEASE:
        notes.append("Remove acetone and complete protonation before a separate acetylide addition.")
    if reaction in _oxalate_routes._OTHER_SITE:
        notes.append("Compare N-H tautomers and competing ester hydrazinolysis. Check reaction extent.")
    if reaction in _amidoxime_anhydrides._OTHER_SITE:
        notes.append("Allow base for free acid. On esters compare nitrile addition with hydroxamate formation.")
    if reaction in _amidoxime_anhydrides._CLOSURES:
        notes.append("Check O versus N acylation and hydrolyze transient mixed anhydrides at workup.")
    if reaction in ("LiAlH4 ester reduction", "ester reduction") and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[nH]")):
        notes.append("Allow extra hydride for N-H deprotonation and restore N-H during aqueous workup.")
    if reaction in ("LiAlH4 ester reduction", "ester reduction") and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("n:o")):
        notes.append("Check reductive N–O cleavage before relying on survival of the heterocycle.")
    if reaction == _DINITRILE_RING:
        notes.append("Check which hydrazine nitrogen attacks first; regioselectivity is unresolved.")
    if reaction == _BIS_HALIDE:
        notes.append("Intramolecular closure competes with intermolecular alkylation and quaternization.")
    if reaction == _NBZ and substrate.HasSubstructMatch(Chem.MolFromSmarts("c[CH2]-@N")):
        notes.append("Benzylic C–N cleavage inside the ring may compete with exocyclic debenzylation.")
    if _oxidation_profile(reaction) and substrate.HasSubstructMatch(_THIOETHER):
        notes.append("Thioether oxidation can compete. Check sulfur products before assuming selective oxidation.")
    if reaction in _S_OXYGENS or reaction in _peracid489._STEPS:
        notes.append("Review other oxidizable sites and oxidant amount. Sulfur oxidation state is a proposed endpoint.")
    if reaction == _AMMONIA:
        notes.append("Excess ammonia assumed. Check further alkylation and competing carbonyl reduction.")
    if reaction == _NH_IMINE:
        notes.append("Reversible in situ intermediate; water can regenerate the carbonyl.")
    if reaction == _SULFONYL:
        notes.append("Exclude moisture and remove excess thionyl chloride before nucleophile addition.")
    if reaction == _SULFONAMIDE:
        notes.append("Excess ammonia traps the HCl equivalent; water can hydrolyze the sulfonyl chloride.")
    if reaction in (_HCN_ADDITION, _STRECKER):
        notes.append("Cyanide availability depends on pH. Check reversible capture and competing carbonyl or imine sites.")
    if reaction == _DOEBNER:
        notes.append("Check competing aldehyde condensation and alkene geometry. No E/Z preference assigned.")
    if reaction in (*_AZA_STEPS, _AZINE_ALCOHOL, _ARYL_AMMONIA):
        notes.append("Check competing substitution sites; no selectivity assumed.")
    if reaction in (*_AZA_STEPS, _AZINE_AMMONIA) and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("C(=O)O[CX4]")):
        notes.append("Confirm ring substitution before ester aminolysis; check temperature and amine excess.")
    if reaction in (_ARYL_ALCOHOL, _AZINE_ALCOHOL, "SNAr methoxylation") and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("C(=O)O[CX4]")):
        notes.append("Alkoxide can also attack the ester; check transesterification and hydrolysis.")
    if reaction == "aryl methyl ether cleavage":
        if substrate.HasSubstructMatch(_ALCOHOL):
            notes.append("A free alcohol can react with the Lewis acid. Check compatibility before demethylation.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[CX4]")):
            notes.append("Check ester stability under Lewis acid demethylation and workup.")
    if reaction == "LiAlH4 ester reduction" and substrate.HasSubstructMatch(_PHENOL):
        notes.append("Phenol consumes hydride. Allow for proton transfer and a separate aqueous workup.")
    if reaction == _ARYL_OBZ:
        notes.append("Confirm hydrogenolysis compatibility, especially with reducible rings or catalyst-binding groups.")
    if reaction == _FLUORIDE_CN:
        notes.append("Check activation at the displaced fluoride and competing carbonyl addition.")
    if reaction in (_ACETYL, _CARBONATE):
        notes.append("Check competing hydroxyl sites and repeated acylation; isolation may be needed.")
    if reaction == _hydroxy_acid523._ACETYL:
        notes.append("Check mixed anhydride formation and acetate survival during aqueous workup.")
    if reaction == _PEROXY:
        notes.append("Check competing alkene sites and acid-promoted opening; no face preference.")
    if reaction == _CN_ARYL:
        notes.append("Requires compatible metal-mediated cyanation; the ion alone does not displace an aryl halide.")
        if substrate.HasSubstructMatch(_PHENOL):
            notes.append("Free phenol may affect metal binding; compare protection before cyanation.")
    if reaction == _VINYL_ETHER:
        notes.append("Use mild aqueous acid; check other acid-sensitive groups and acetaldehyde reactivity.")
    if reaction in ("alcohol to chloride", "alcohol to bromide", "PBr3 alcohol substitution"):
        if substrate.HasSubstructMatch(_VINYL_MASK):
            notes.append("Acid released during activation can cleave a vinyl ether. Check acid scavenging.")
    if reaction in ("alcohol to chloride", "alcohol to bromide", "PBr3 alcohol substitution",
                    "alcohol mesylation", "alcohol tosylation") and len(substrate.GetSubstructMatches(_ALCOHOL)) > 1:
        notes.append("Several hydroxyls can react. Selective monoactivation is not established.")
    if reaction == _VINYL_ETHER and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[CX4]-[Cl,Br,I,$(OS(=O)(=O)[#6])]")):
        notes.append("Aqueous workup can also displace an alkyl halide or sulfonate.")
    if reaction in (_CN_ALKYL, _CN_SULFONATE):
        notes.append("Backside displacement assumed; check competing elimination and other electrophilic sites.")
    if reaction in ("aniline diazotization", _EXPLICIT_DIAZO, "amide hydrolysis", "acetanilide hydrolysis") and (
            substrate.HasSubstructMatch(_BENZYLIC_HALIDE)):
        notes.append("A benzylic halide can hydrolyze during aqueous treatment. Consider installing it later.")
    if reaction in ("benzylic bromination", "radical bromination") and substrate.HasSubstructMatch(_FREE_AMINE):
        notes.append("A free amine can undergo N-bromination. Check compatibility before radical bromination.")
    if reaction == "aromatic bromination" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CH]=O")):
        notes.append("Check competing aldehyde oxidation. Ring bromination requires conditions that preserve the formyl group.")
    if reaction == _LACTAM:
        notes.append("Check N versus O alkylation and competing enolate formation. No site preference assigned.")
    if reaction == "aniline diazotization" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[n,o,s]")):
        notes.append("Use the diazonium intermediate immediately. Heteroaryl diazotization requires "
                     "substrate-specific conditions; confirm feasibility before relying on this formal route.")
    if reaction in _CLOSURES:
        notes.append("Compare ketoxime and amidoxime pathways; neither aminoisoxazole orientation is ranked.")
    if reaction == _MITS_SECONDARY:
        notes.append("Backside substitution inverts the reacting site; check steric hindrance and elimination.")
    if reaction in _PYRIDINES:
        notes.append("Check catalyst and substituent compatibility; hydrogenation has no assigned face preference.")
    if reaction == _AMINOTHIAZOLE:
        notes.append("The alkylated nitrogen stays exocyclic in this proposal. Alternative N closure may compete.")
    if reaction in (*_HANTZSCH, _AMINOTHIAZOLE):
        notes.append("The neutral thiazole assumes basic workup. A secondary alpha halide "
                     "can also eliminate; the template does not predict a product ratio.")
    if reaction == "Cbz amine deprotection":
        notes.append("Hydrogenolysis releases the amine after decarboxylation. Check other reducible groups.")
    if reaction == "Boc deprotection":
        notes.append("Acid removes Boc. The neutral amine assumes a subsequent basic workup.")
    if reaction == "Fmoc deprotection":
        notes.append("Base promotes Fmoc elimination, then decarboxylation releases the amine. "
                     "Check base-sensitive sites and trap dibenzofulvene.")
    if reaction in (_NBZ, _NBZ2, _NBH):
        notes.append("Check hydrogenolysis compatibility and whether amine deprotection goes to completion.")
    if reaction == _AUX_RELEASE:
        notes.append("Check auxiliary recovery and retention at the adjacent stereocenter during workup.")
    if reaction == _PYRAZOLE_CHLORINATION:
        notes.append("Check N-chlorination, further ring substitution and radical side-chain chlorination.")
    if reaction == _NBS_METHYL:
        notes.append("Use radical conditions. Ring bromination or further benzylic bromination may compete.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C1=NCCO1")):
            notes.append("Check competing abstraction next to oxygen and oxazoline survival during workup.")
    if reaction == _BENZOTHIAZOLE:
        notes.append("Compare direct bromination and competing ortho sites before assigning a regioisomer.")
    if reaction == _URACIL_ALKYL or reaction in _aminouracil._METHYLATIONS:
        notes.append("Check N versus O alkylation, competing N sites and further alkylation before isolation.")
    if reaction == _SULFAMOYL and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4;H0][OH]")):
        notes.append("A hindered tertiary alcohol may react slowly. Check competing elimination or ring opening.")
    if reaction == _GASSMAN:
        notes.append("Check N-chlorination compatibility and competing ortho sites before rearrangement.")
    if reaction == _DESULFURIZE:
        notes.append("Check competing reductions on nickel. Methane is a formal carbon balance, not an isolation claim.")
    if reaction == _BENZYLIC_HYDROGENOLYSIS:
        notes.append("Check catalyst compatibility, ring reduction and acid-sensitive groups during dechlorination.")
    if reaction == "enolate alkylation":
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("[OX2H]-[CX4,c]")):
            notes.append("A free OH on the electrophile can consume strong base or protonate the enolate. "
                         "Check protection and competing alkoxide substitution before assuming C-alkylation.")
        if substrate.HasSubstructMatch(_ALDEHYDE):
            notes.append("The aldehyde can undergo self-aldol addition. Check enolate formation, "
                         "order of addition and C versus O alkylation.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts(_ACYL_AUX)):
            notes.append("Compare both enolate faces. The auxiliary alone does not establish a product ratio.")
    if reaction == _OXADIAZOLE:
        notes.append("Choose a dehydrating reagent compatible with any acid-sensitive groups.")
        if substrate.HasSubstructMatch(_FREE_AMINE):
            notes.append("A free amine may react with the dehydrating reagent; consider retaining protection.")
    if reaction in ("amide formation", "carboxylic acid to amide", "acid chloride aminolysis") and (
            substrate.HasSubstructMatch(_FREE_AMINE)):
        notes.append("An amine on the acyl donor can compete for acylation; consider retaining protection.")
    if reaction in ("secondary amine reductive amination", "reductive amination", "amide formation",
                    "acid chloride aminolysis", "ester aminolysis"):
        if any(len(Chem.MolFromSmiles(s).GetSubstructMatches(_FREE_AMINE)) > 1 for s in inputs):
            notes.append("Several free amines can react; check competing sites and repeated reaction.")
    if reaction in ("secondary amine reductive amination", "reductive amination"):
        if substrate.HasSubstructMatch(_FREE_AMINE):
            notes.append("The carbonyl partner has a free amine. Check self-condensation and "
                         "competing imine formation; consider protecting this nitrogen first.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("Clc1nc2ccccc2o1")):
            notes.append("The incoming amine can also displace chloride at benzoxazole C2. "
                         "Check the order of substitution and reductive amination.")
    if reaction == "DIBAL-H nitrile reduction" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("Clc1nc2ccccc2o1")):
        notes.append("Check competing reduction at benzoxazole C2 and hydrolysis of the "
                     "activated chloride during aqueous workup.")
    if reaction == "Michael addition" and substrate.HasSubstructMatch(Chem.MolFromSmarts("C=CC(=O)C")):
        notes.append("The donor is also an enone. Preform the intended enolate and check self-addition, "
                     "direct carbonyl attack and alternative conjugate additions.")
    if reaction in ("oxidative alkene cleavage", "esterification",
                    "cyclic ethyl beta-keto ester hydrolysis and decarboxylation",
                    "acetoacetic ester hydrolysis and decarboxylation",
                    "cyclic beta-keto ester hydrolysis and decarboxylation") and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("[OX2][CX4]([OX2])([#6])[#6]"))
            for s in inputs):
        notes.append("Acid can open the ketal. Its survival requires compatible reaction and workup conditions.")
    if reaction == "Grignard copper-catalyzed vinyl addition":
        notes.append("The 1,4 route assumes copper catalysis. Compare direct 1,2 attack at the ketone.")
    if reaction == "esterification" and any(Chem.MolFromSmiles(s).HasSubstructMatch(_FREE_AMINE)
                                             for s in inputs):
        notes.append("Check amine protonation and N-acylation before assuming selective esterification.")
    if reaction == "aldehyde to nitrile" and substrate.HasSubstructMatch(_KETONE):
        notes.append("Oxime formation can also involve the ketone. Check aldehyde selectivity.")
    if reaction == "DIBAL-H nitrile reduction" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[OH]")):
        notes.append("Free O–H consumes hydride and complicates partial reduction.")
    if reaction in ("PCC primary alcohol oxidation", "benzyl alcohol oxidation") and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[CH;X4][OH]")):
        notes.append("A secondary alcohol can also oxidize; check whether the two sites can be distinguished.")
    if reaction == "NaBH4 aldehyde reduction" and substrate.HasSubstructMatch(_KETONE):
        notes.append("A ketone may also be reduced; verify selective aldehyde reduction.")
    if reaction in _METAL_ADDITIONS:
        if substrate.HasSubstructMatch(_KETONE) and substrate.HasSubstructMatch(_ALDEHYDE):
            notes.append("The ketone can also react. Check stoichiometry and site selectivity.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C#N")):
            notes.append("The nitrile can also undergo addition. Check stoichiometry and site selectivity.")
    if reaction.startswith("Wittig ") and not reaction.endswith("formation"):
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[OH]")):
            notes.append("Unprotected O–H can consume a basic ylide.")
        if substrate.HasSubstructMatch(_KETONE) and substrate.HasSubstructMatch(_ALDEHYDE):
            notes.append("Ketone olefination may compete. Check the choice of ylide and carbonyl protection.")
    if reaction in ("TBS alcohol protection", "TBDPS alcohol protection") and len(substrate.GetSubstructMatches(_ALCOHOL)) > 1:
        notes.append("Several alcohols can be silylated. Check site selectivity and overprotection.")
    if (reaction in ("cyclic acetal protection", "six-membered acetal protection")
            or reaction.startswith("aldehyde protection with ")) and substrate.HasSubstructMatch(_KETONE):
        notes.append("Ketone protection can compete with aldehyde protection.")
    if reaction in ("cyclic acetal deprotection", "six-membered acetal deprotection") and any(
            substrate.HasSubstructMatch(Chem.MolFromSmarts("[OH]" + "[CX4]" * n + "[CH]1O" + ring + "O1"))
            for ring in ("CC", "CCC")
            for n in (3, 4)):
        notes.append("The released hydroxyaldehyde can form a five- or six-membered hemiacetal. "
                     "The open chain is a formal endpoint, not an equilibrium assignment.")
    if reaction == "amine alkylation":
        notes.append("Further alkylation can compete; the template shows one substitution.")
        if any(Chem.MolFromSmiles(s).HasSubstructMatch(_THIOETHER) for s in inputs):
            notes.append("A sulfide can also attack the halide to give a sulfonium salt.")
    if reaction == "acid chloride aminolysis" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[CH2][Cl,Br,I]")):
        notes.append("Acylate first. Limit excess amine and isolate the haloamide before displacement.")
    if reaction == "amide hydrolysis" and substrate.HasSubstructMatch(_ACYL_THIOUREA):
        notes.append("Use controlled aqueous base, then neutralize and isolate the thiourea. "
                     "Check further cleavage at the thiocarbonyl before heating longer.")
    if reaction == "amide hydrolysis" and substrate.HasSubstructMatch(Chem.MolFromSmarts("C#N")):
        notes.append("Check nitrile survival during heated aqueous hydrolysis.")
    if reaction in ("acid chloride aminolysis", "amide formation") and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(_SULFONAMIDE_NH) for s in inputs):
        notes.append("Check competing sulfonamide N-acylation, particularly under strongly basic conditions.")
    if reaction == "LiAlH4 amide reduction" and substrate.HasSubstructMatch(_SULFONAMIDE_NH):
        notes.append("Sulfonamide NH consumes hydride. Check competing S-N cleavage under forcing conditions.")
    if reaction == "halide to primary amine":
        notes.append("This formal step combines azide substitution and reduction. Exclude "
                     "halide to primary amine to search for separate operations.")
    if reaction == "ester aminolysis":
        notes.append("Simple esters may need heat or excess amine. Check competing acylation sites.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("C=C-C(=O)O[CX4]")):
            notes.append("The conjugated ester can also undergo aza-Michael addition. "
                         "Aminolysis is not established as selective.")
    if reaction == "aza-Michael addition" and substrate.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O")):
        notes.append("Check competing ester aminolysis, polymerization and retro-addition during heating.")
    if reaction == "ester hydrolysis" and substrate.HasSubstructMatch(_ALPHA_X):
        notes.append("Hydroxide can also displace the alpha halide. Check acidic hydrolysis conditions.")
    if (reaction == "ester hydrolysis" and target and substrate.HasSubstructMatch(_TERT_ESTER)
            and substrate.HasSubstructMatch(_SMALL_ESTER)):
        product = Chem.MolFromSmiles(target)
        if product.HasSubstructMatch(_TERT_ESTER) and not product.HasSubstructMatch(_SMALL_ESTER):
            notes.append("Prefer mild saponification followed by brief cold acidification. "
                         "Prolonged acid exposure can also cleave the tert-butyl ester.")
        elif product.HasSubstructMatch(_SMALL_ESTER) and not product.HasSubstructMatch(_TERT_ESTER):
            notes.append("Use short acid exposure for tert-butyl cleavage. Check survival of the "
                         "methyl or ethyl ester; basic saponification can reverse the site preference.")
    if reaction in ("ester enolate acylation", "malonic ester alkylation", "acetoacetic ester alkylation"):
        notes.append("Check competing enolates and repeat substitution at remaining acidic sites.")
    if (reaction in _METAL_ADDITIONS or reaction == "Grignard epoxide opening") and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("[#6]1O" + ring + "O1"))
            for s in inputs for ring in ("CC", "CCC")):
        notes.append("Use a mild workup if the acetal must survive until a separate hydrolysis. "
                     "Assume a brief, buffered aqueous quench to protonate the alkoxide. "
                     "Prolonged aqueous acid can cleave the acetal or ketal prematurely.")
    if reaction == "Friedel-Crafts acryloylation":
        notes.append("Acryloyl compounds can polymerize or undergo conjugate addition.")
    if reaction in ("Friedel-Crafts cyclopentylation", "Friedel-Crafts cyclohexylation"):
        notes.append("The alkylating reagent supplies the ring carbons. Check rearrangement and multiple alkylation.")
    if reaction == "dehydrohalogenation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4;r5][Cl,Br,I]")):
        notes.append("Five-membered ring: verify the H–C–C–halogen geometry; no chair assignment was made.")
    if reaction == "aromatic nitration":
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OH]")):
            notes.append("Mixed acid can also react with the alcohol; check dehydration or nitrate ester formation.")
    if reaction in ("aromatic nitration", "aromatic sulfonation", "aromatic chlorination",
                    "aromatic bromination") and substrate.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        notes.append("Electrophilic addition to the alkene can compete with substitution on the aromatic ring.")
    if reaction == "double Friedel-Crafts annulation":
        notes.append("The two tertiary alcohols can eliminate or rearrange instead of closing the ring.")
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("C=C")):
            notes.append("The alkene may also react under acidic cyclization conditions.")
    if reaction.startswith("phenol acylation with") and substrate.HasSubstructMatch(
        Chem.MolFromSmarts("[NX3;H1,H2;!$(NC=O)]")
    ):
        notes.append("An unprotected amine can compete with oxygen for acylation.")
    if reaction.startswith(("Friedel-Crafts ", "Gattermann-Koch ")):
        if substrate.HasSubstructMatch(_HALOARENE):
            notes.append("Halogen substitution deactivates the ring; check whether it reacts.")
        if substrate.HasSubstructMatch(_PHENOL):
            notes.append("Phenolic oxygen can bind Lewis acid or react instead of the ring.")
    if reaction in ("Wittig reaction", "Wittig ethylidenation", "alcohol dehydration"):
        notes.append("Check alkene geometry; this template does not select E or Z.")
    if reaction == "terminal alkene isomerization":
        notes.append("Both E and Z are candidates. Further double-bond migration or a mixture is possible.")
    if reaction == "Diels-Alder":
        partner = Chem.MolFromSmiles(inputs[1])
        if not partner.HasSubstructMatch(Chem.MolFromSmarts("C=C-[$(C=O),$(C#N),$([N+](=O)[O-])]")):
            notes.append("No directly conjugated carbonyl, nitrile or nitro group detected on the dienophile. Check activation and steric crowding.")
        if any(
            partner.GetBondBetweenAtoms(i, j).GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
            for _, i, j, _ in partner.GetSubstructMatches(Chem.MolFromSmarts("[#6][CH]=!@[CH][#6]"))
        ):
            notes.append("Dienophile geometry is unspecified; the relative configuration of its substituents is unresolved.")
        notes.append("The diene must adopt an s-cis conformation. A match does not establish endo/exo preference.")
    if reaction == "Grignard formation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("cCl")):
        notes.append("Aryl chloride insertion can be difficult; check substrate activation.")
    return tuple(notes)


def _carbon_trace(inputs, product, origins):
    """Trace carbons, new C-C connections and mapped product-side bond edits."""
    mol = Chem.MolFromSmiles(product)
    sources = [Chem.MolFromSmiles(s) for s in inputs]
    if len(origins) != mol.GetNumAtoms():
        return {}, (), ()
    carbon = {
        atom.GetIdx(): origins[atom.GetIdx()]
        for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6
    }
    formed, edits = [], []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        a, b = origins[i], origins[j]
        if a is None or b is None:
            continue
        old = sources[a[0]].GetBondBetweenAtoms(a[1], b[1]) if a[0] == b[0] else None
        if old is None or old.GetBondType() != bond.GetBondType():
            edits.append((min(i, j), max(i, j)))
        if old is None and i in carbon and j in carbon:
            formed.append((i, j))
    return carbon, tuple(formed), tuple(sorted(edits))


def _bypasses_aldehyde(inputs, reaction, target):
    """Reject unsupported ketone attack while every aldehyde survives."""
    if reaction not in _METAL_ADDITIONS and reaction not in _FIXED_GRIGNARDS.values():
        return False
    for source in inputs:
        mol = Chem.MolFromSmiles(source)
        if mol.HasSubstructMatch(_KETONE) and mol.HasSubstructMatch(_ALDEHYDE):
            return len(Chem.MolFromSmiles(target).GetSubstructMatches(_ALDEHYDE)) >= len(
                mol.GetSubstructMatches(_ALDEHYDE))
    return False


def _step(inputs, reaction, target, reason):
    """Find a reproducing reactant order. Never turn a stereo mismatch into a match."""
    if reaction == "aromatic bromination" and Chem.MolFromSmiles(inputs[0]).HasSubstructMatch(
            Chem.MolFromSmarts("o1cccc1")):
        # A mild site comparison does not validate the default FeBr3 route.
        return None
    if reaction == "cyclic ketal deprotection" and Chem.MolFromSmiles(inputs[0]).HasSubstructMatch(
            Chem.MolFromSmarts("[CX4]1([#6])([#6])O[CX4;!H2][CX4]O1")):
        # The implicit ethylene glycol cut cannot discard a substituted
        # vicinal diol. Use the release rule that replays its coproduct.
        return None
    if reaction == "amide formation" and any(
            Chem.MolFromSmiles(s).HasSubstructMatch(_DIKETONE_TRAP)
            for s in inputs if s.count("O") >= 2):
        # Generic conditions do not ensure that a free primary or secondary
        # amine avoids enaminone formation. Consider a separate activation.
        if any(Chem.MolFromSmiles(s).HasSubstructMatch(
                Chem.MolFromSmarts("[NH,NH2;!$(N-C=O)]")) for s in inputs if "N" in s):
            return None
    if reaction in ("ester aminolysis", "ester ammonolysis", _AMMONOLYSIS):
        if reaction == "ester aminolysis" and len(inputs) == 2:
            # A secondary aniline is less nucleophilic than an alkylamine.
            # Generic heating is insufficient support for its acylation by
            # an ordinary methyl/ethyl ester. Keep formates separate.
            ester = Chem.MolFromSmarts("[#6]C(=O)O[CH3,$([CH2][CH3])]")
            aniline = Chem.MolFromSmarts("c-[NH]-[CX4]")
            if any(Chem.MolFromSmiles(s).HasSubstructMatch(ester)
                   and Chem.MolFromSmiles(t).HasSubstructMatch(aniline)
                   for s, t in (inputs, inputs[::-1]) if "O" in s and "N" in t):
                return None
        # Generic amine/heat conditions do not establish direct substitution
        # of a hindered tert-butyl ester. A separate methyl ester may react.
        count = sum(len(Chem.MolFromSmiles(s).GetSubstructMatches(_TERT_ESTER))
                    for s in inputs if "O" in s)
        if count and len(Chem.MolFromSmiles(target).GetSubstructMatches(_TERT_ESTER)) < count:
            return None
    if reaction == "Heck coupling":
        partners = [Chem.MolFromSmiles(s) for s in inputs]
        if (any(m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]=[CH]C(=O)O[CX4]")) for m in partners)
                and any(m.HasSubstructMatch(Chem.MolFromSmarts("[NH,NH2;!$(N-[!#6]);!$(N-c);!$(N-C=O)]"))
                        for m in partners)):
            # A free dialkylamine can consume acrylate directly. Keep its
            # mask until after coupling rather than assuming Pd selectivity.
            return None
    acetylide = reaction == "acetylide carbonyl addition"
    if (acetylide or reaction in _AMINATIONS) and _carbonyl_conflict(inputs, acetylide):
        return None
    if reaction == "amine alkylation" and _haloamine(Chem.MolFromSmiles(target)):
        return None
    if _bypasses_aldehyde(inputs, reaction, target):
        return None
    if reaction == "borane carboxylic acid reduction":
        substrate = Chem.MolFromSmiles(inputs[0])
        if substrate.HasSubstructMatch(_BORANE_CONFLICT) or len(
                substrate.GetSubstructMatches(_FREE_ACID, maxMatches=2)) != 1:
            return None
    if reaction in _DEOXYGENATIONS:
        # Conjugated alkenes and alkynes can be reduced or cyclize
        # with hydrazine. Do not infer selective monoreduction either.
        substrate = Chem.MolFromSmiles(inputs[0])
        if (substrate.HasSubstructMatch(_ALDEHYDE) or substrate.HasSubstructMatch(_ENONE)
                or substrate.HasSubstructMatch(_YNONE)
                or len(substrate.GetSubstructMatches(_KETONE, maxMatches=2)) != 1):
            return None
        # Strong aqueous acid or hot basic hydrazine is not a selective
        # way to carry an ester or acyl halide through deoxygenation.
        if substrate.HasSubstructMatch(_DEOXY_ACYL):
            return None
        if reaction == "Clemmensen reduction" and substrate.HasSubstructMatch(_ACETAL_SITE):
            return None
    if reaction.startswith("Wittig ") and any(Chem.MolFromSmiles(s).HasSubstructMatch(
            Chem.MolFromSmarts("C(=O)[OH]")) for s in inputs):
        return None
    for s in inputs:
        mol = Chem.MolFromSmiles(s)
        if _conflict(mol, reaction, target):
            return None
        if reaction in ("Fmoc deprotection", "Fmoc alcohol deprotection") and len(
                mol.GetSubstructMatches(_FMOC_HANDLE, maxMatches=2)) > 1:
            # Base cannot be assumed to remove just one fluorenylmethyl group.
            return None
        if reaction == "LiAlH4 amide reduction" and mol.HasSubstructMatch(
                Chem.MolFromSmarts("[C;$(C(-[#6])-N)]=O.[C;$(C(-[#6])-N)]=O")):
            # Two acyl groups can share an imide N. A single-site edit is
            # not evidence for stopping after reduction of just one carbonyl.
            return None
        if reaction in ("PCC primary alcohol oxidation", "Jones primary alcohol oxidation",
                        "hypochlorite primary alcohol oxidation") and len(
                mol.GetSubstructMatches(_PRIMARY_ALCOHOL, maxMatches=2)) > 1:
            # Equivalent ends can give one unique mono-product even though
            # the remaining primary OH can still oxidize under the same conditions.
            return None
        if reaction == "halide to nitrile" and mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")):
            # A bare NaCN step cannot supply the net template's separate neutralization.
            return None
        if reaction in _METAL_ADDITIONS and mol.HasSubstructMatch(_ACYL_CHLORIDE):
            # A plain carbonyl addition cannot assume the acid chloride survives.
            return None
        if reaction == "alcohol acylation with acid chloride" and mol.HasSubstructMatch(_ACYL_CHLORIDE):
            if len(mol.GetSubstructMatches(_ACYL_CHLORIDE)) != 1 or mol.HasSubstructMatch(_PROTIC_DONOR):
                return None
        if reaction in ("alcohol acylation with acid chloride", "phenol methylation",
                        *_ETHERS) and mol.HasSubstructMatch(_FREE_AMINE):
            # A bare O-transfer does not establish selectivity over a free amine.
            return None
        if any(mol.HasSubstructMatch(pattern) and not reaction.startswith(allowed)
               for pattern, allowed in _TRANSIENT):
            return None
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            return None
    for order in dict.fromkeys((inputs, inputs[::-1])):
        second = order[1] if len(order) == 2 else None
        result = reaction_outcomes(order[0], reaction, second, explain=True)
        if result["blocked"] or result["hit_match_cap"] or result["invalid_outcomes"]:
            continue
        for status in ("exact_match", "stereochemistry_unspecified"):
            for row in result["ranked_outcomes"]:
                actual = next((s for s in row["products"] if _stereo_check(s, target) == status), None)
                if actual is None:
                    continue
                conditions = reaction_registry[reaction]["conditions"] or "Check conditions"
                selectivity = row["label"]
                groups = result.get("product_outcomes", result["outcomes"])
                from ._salt_joins import _RULES
                if reaction in _RULES:
                    if actual != row["products"][0]:
                        continue
                    loss = "sulfonate elimination" if reaction.endswith("sulfonate") else "dehydrohalogenation"
                    elimination = reaction_outcomes(order[1], loss)
                    groups = tuple(dict.fromkeys((*groups, *elimination["outcomes"])))
                    selectivity = "unranked"
                for sites in (_dihalide502._STEPS, _partners468._SITES,
                              (_HYDROXYPYRIMIDINE, *_pyrimidinone508._STEPS),
                              (*_snar469._ARYL, _snar469._O_ATTACK), _nitrogen469._HYDROXY,
                              _aromatic469._ARYL, _aromatic469._SULFONYL, _snar469._TRANSFERS,
                              _assembly470._SMe, (_closures474._THIOL, _closures474._THIONE)):
                    if reaction not in sites:
                        continue
                    rivals = [g for site in sites if site != reaction
                              for g in reaction_outcomes(order[0], site, second)["outcomes"]]
                    groups = tuple(dict.fromkeys((*groups, *rivals)))
                    selectivity = "unranked"
                if reaction == "sulfonamide formation with a secondary amine":
                    other = reaction_outcomes(order[0], _snar469._O_TRANSFER, second)
                    if other["outcomes"] and not other["blocked"] and not other["invalid_outcomes"]:
                        groups = tuple(dict.fromkeys((*groups, *other["outcomes"])))
                        selectivity = "unranked"
                if reaction in ("ester aminolysis", "aza-Michael addition") and Chem.MolFromSmiles(
                        order[0]).HasSubstructMatch(Chem.MolFromSmarts("C=C-C(=O)O[CX4]")):
                    rival = "ester aminolysis" if reaction == "aza-Michael addition" else "aza-Michael addition"
                    other = reaction_outcomes(order[0], rival, second)
                    if other["outcomes"] and not other["blocked"] and not other["invalid_outcomes"]:
                        groups = tuple(dict.fromkeys((*groups, *other["outcomes"])))
                        selectivity = "unranked"
                if reaction in _aminouracil._METHYLATIONS:
                    groups = tuple(dict.fromkeys((*groups, *_aminouracil._rivals(reaction, order))))
                    selectivity = "unranked"
                if reaction in (*_cyclic_ethers._STEPS, *_transfer480._DISPLACEMENTS, *_sulfur481._STEPS):
                    sulfonate = order[1] if reaction in _transfer480._DISPLACEMENTS else order[0]
                    elimination = reaction_outcomes(sulfonate, "sulfonate elimination")
                    groups = tuple(dict.fromkeys((*groups, *elimination["outcomes"])))
                if reaction == _AMINOTHIAZOLE or reaction in _thiourea480._CLOSURES.values():
                    if reaction == _AMINOTHIAZOLE:
                        rivals = [_thiourea480._CLOSURES["3-substituted 2-iminothiazoline", x]
                                  for x in ("Br", "Cl")]
                    else:
                        rivals = [_AMINOTHIAZOLE]
                    groups = tuple(dict.fromkeys((*groups, *(group for name in rivals
                        for group in reaction_outcomes(order[0], name, second)["outcomes"]))))
                if reaction in _epoxide_transfer._OPEN:
                    groups = tuple(dict.fromkeys((*groups, *(
                        g for site in _epoxide_transfer._OPEN if site != reaction
                        for g in reaction_outcomes(order[0], site, second)["outcomes"]))))
                if reaction in _RING_ALKYLATIONS or reaction in (
                        _primary_transfer._PHENOL, _primary_transfer._AMINO):
                    rivals = tuple(_alkylation_rivals(reaction, order))
                    if rivals:
                        selectivity = "unranked"
                    groups = tuple(dict.fromkeys((*groups, *rivals)))
                if reaction in _AZINE_AMINATIONS:
                    # A different leaving group can compete on the same ring.
                    rivals = [group for site in _AZINE_AMINATIONS if site != reaction
                              for group in reaction_outcomes(order[0], site, second)["outcomes"]]
                    if rivals:
                        groups = tuple(dict.fromkeys((*groups, *rivals)))
                        selectivity = "unranked"
                if reaction in _OTHER_CAPTURE:
                    # Each site has its own reverse cut but both compete in
                    # the same flask. Keep the full competing product tuple.
                    other_site = _OTHER_CAPTURE[reaction]
                    rival = reaction_outcomes(order[0], other_site, second)
                    if rival["outcomes"] and (reaction in _isoxazoline489._RIVALS
                                              or reaction in _aryl531._OTHER_SITE
                                              or reaction in _amidoxime_anhydrides._OTHER_SITE
                                              or reaction in _THIOUREA_RIVALS or reaction in _sulfonyl487._RIVALS):
                        selectivity = "unranked"
                    groups = tuple(dict.fromkeys((*groups, *rival["outcomes"])))
                others = tuple(group for group in groups if group != row["products"])
                alternatives = len(others)
                if reaction == "alcohol dehydration" and "product_outcomes" in result and selectivity == "major":
                    selectivity = "favored position; E/Z unresolved"
                if reaction in ("dehydrohalogenation", "sulfonate elimination", "halide to alcohol", "halide to nitrile"):
                    # A bare template does not test chair accessibility or SN2 competition.
                    choices = []
                    bases = {
                        "dehydrohalogenation": ("NaOEt", "KOtBu"),
                        "sulfonate elimination": ("NaOEt", "KOtBu"),
                        "halide to alcohol": ("NaOH",),
                        "halide to nitrile": ("NaCN",),
                    }
                    elimination = reaction in ("dehydrohalogenation", "sulfonate elimination")
                    for base in bases[reaction]:
                        medium = "water" if base == "NaOH" else ""
                        model = predict_reaction(
                            order[0], base, solvent=medium, temperature=80 if elimination else 20
                        )
                        if model["status"] == "incomplete":
                            continue
                        for option in model["candidates"].itertuples():
                            if option.template == reaction and option.products == row["products"]:
                                choices.append(
                                    (
                                        option.rank != "favored",
                                        len(model["candidates"]) - 1,
                                        base,
                                        option.rank,
                                    )
                                )
                    if not choices:
                        continue
                    _, alternatives, base, selectivity = min(choices)
                    conditions = base + (
                        " · heated model (80 °C)"
                        if elimination
                        else " · aqueous model (20 °C)"
                        if base == "NaOH"
                        else " · SN2 model"
                    )
                elif reaction.startswith(("NaBH4 ", "PCC ")):
                    model = predict_reaction(order[0], reaction.split()[0])
                    if model["status"] == "incomplete":
                        continue
                    alternatives = max(alternatives, len(model["candidates"]) - 1)
                    for option in model["candidates"].itertuples():
                        if option.products == row["products"]:
                            selectivity = option.rank
                changes = row["why"]["changes"]
                if reaction in _ALKYLATIONS and _alkylation_conflict(order, changes, reaction):
                    continue
                traces = changes.get("product_origins")
                origins = traces[row["products"].index(actual)] if traces else ()
                carbon, formed, edits = _carbon_trace(order, actual, origins)
                bonds = [
                    x["atoms"] for k in ("formed_bonds", "changed_bonds") for x in changes.get(k, [])
                ]
                return dict(
                    inputs=order,
                    reaction=reaction,
                    product=target,
                    forward_product=actual,
                    conditions=conditions,
                    check=status,
                    stereo_scope=_stereo_scope(actual, target, status),
                    selectivity=selectivity,
                    alternatives=alternatives,
                    coproducts=tuple(s for i, s in enumerate(row["products"])
                                     if i != row["products"].index(actual)),
                    other_products=others,
                    cautions=_cautions(reaction, order, target),
                    rationale=reason,
                    site_reason=row["why"].get("site_explanation", ""),
                    ai_supported=False,
                    bond_sites=bonds,
                    carbon_origins=carbon,
                    atom_origin_options=tuple(dict.fromkeys(
                        tuple(mapping[row["products"].index(actual)])
                        for mapping in (traces, *changes.get("alternative_product_origins", ()))
                        if mapping
                    )),
                    new_cc_bonds=formed,
                    product_bond_edits=edits,
                    stereo=result["stereochemistry"],
                )


def _stereo_scope(actual, target, status):
    """Distinguish supplied extra detail from a missing target configuration."""
    if status == "exact_match":
        return "exact"
    product, requested = map(Chem.MolFromSmiles, (actual, target))
    if product.HasSubstructMatch(requested, useChirality=True):
        return "additional product stereo"
    return "missing target stereo"


def _final_stereoisomers(step):
    """Return only final replay products consistent with all supplied stereo."""
    requested = step["product"]
    candidates = [step["forward_product"], *(s for group in step["other_products"] for s in group)]
    return tuple(dict.fromkeys(s for s in candidates
                               if _stereo_check(s, requested) == "stereochemistry_unspecified"
                               and _stereo_scope(s, requested, "stereochemistry_unspecified")
                               == "additional product stereo"))


_RING_ALKYLATIONS = {**_primary_transfer._BY_SITE, **_oxadiazolone487._BY_SITE, **_pyridone_transfer._BY_SITE}


def _alkylation_rivals(reaction, order):
    """Compare ring orientations and protic sites on the same two inputs."""
    ring = reaction in _RING_ALKYLATIONS
    halide, donor = order if ring else order[::-1]
    if not ring and "nH]" not in donor:
        return
    mol = Chem.MolFromSmiles(donor)
    if ring:
        sites = _RING_ALKYLATIONS[reaction]
        if mol.HasSubstructMatch(Chem.MolFromSmarts("c[OH]")):
            yield from reaction_outcomes(donor, _primary_transfer._PHENOL, halide)["outcomes"]
        if mol.HasSubstructMatch(Chem.MolFromSmarts("c[NH2]")):
            yield from reaction_outcomes(donor, _primary_transfer._AMINO, halide)["outcomes"]
    else:
        # Legacy Williamson and amine templates put the electrophile last.
        electrophile = Chem.MolFromSmiles(halide)
        sites = [name for tail in ("Br", "I", "Cl")
                 if electrophile.HasSubstructMatch(Chem.MolFromSmarts("[CX4]" + tail))
                 for name in (*_primary_transfer._RING_SITES[tail], *_oxadiazolone487._SITES.get(tail, ()),
                              *_pyridone_transfer._HALIDES[tail])]
    for site in sites:
        if site != reaction:
            yield from reaction_outcomes(halide, site, donor)["outcomes"]


def _products(inputs, rx):
    report = reaction_outcomes(inputs[0], rx, inputs[1] if len(inputs) > 1 else None)
    if not report["hit_match_cap"] and not report["invalid_outcomes"]:
        for group in report["outcomes"]:
            if len(group) == 1:
                yield group[0]


def _mask_pairs(excluded):
    """Prefer the standard pair; replace both halves together if either is excluded."""
    options = {
        "alcohol": (("TBS alcohol protection", "TBS deprotection"),
                    ("TBDPS alcohol protection", "TBDPS deprotection")),
        **{group: tuple((f"{name} {group} protection", f"{name} {group} deprotection")
                        for name in ("cyclic", "six-membered")) for group in ("acetal", "ketal")},
    }
    return {group: pair for group, choices in options.items()
            if (pair := next((p for p in choices if excluded.isdisjoint(p)), None))}


def _protection(inputs, rx, target, masks):
    """Mask one competing site, transform the exposed site and verify release."""
    if rx in _METHYLTHIO:
        group = "acetal"
        why = "Protect the aldehyde against disproportionation in hot aqueous base before copper coupling."
    elif rx in ("NaBH4 ketone reduction", "Wittig methylenation") or _bypasses_aldehyde(inputs, rx, target):
        group = "acetal"
        why = "Mask the competing aldehyde before reacting at the ketone. Check acid stability."
    elif rx == "PCC secondary alcohol oxidation":
        group = "alcohol"
        why = "Mask the primary alcohol before oxidizing the secondary alcohol."
    else:
        group = "alcohol"
        why = "Mask a free alcohol to prevent quenching the carbon nucleophile. Check silyl ether stability."
    if group not in masks:
        return
    protect, remove = masks[group]
    for x in inputs:
        if rx != "PCC secondary alcohol oxidation" and not Chem.MolFromSmiles(x).HasSubstructMatch(
                Chem.MolFromSmarts("[CX3]=O")):
            continue
        partners = list(inputs)
        partners.remove(x)
        for mask in _products((x,), protect):
            if group == "acetal" and _has_aldehyde(mask):
                continue
            pair = (mask, *partners)
            if rx in _METHYLTHIO:
                # Keep only the coupled arene for unmasking. _step still
                # checks the entire outcome, including the second sulfur.
                intermediates = (p for outcome in reaction_outcomes(mask, rx, *partners)["outcomes"]
                                 for p in outcome if _has_acetal(p))
            else:
                intermediates = _products(pair, rx)
            for intermediate in intermediates:
                steps = (
                    _step((x,), protect, mask, why),
                    _step(pair, rx, intermediate, why),
                    _step(
                        (intermediate,),
                        remove,
                        target,
                        "Restore the masked group; check other sensitive sites.",
                    ),
                )
                if all(steps):
                    yield steps


def _has_aldehyde(smiles):
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(_ALDEHYDE)


def _has_acetal(smiles):
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(_ACETAL_SITE)


def _masked_ester_routes(start, masks):
    """Build from an actual ester, so the discarded alcohol is never guessed."""
    mol = Chem.MolFromSmiles(start)
    if not mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[#6]")):
        return
    if _has_aldehyde(start):
        group = "acetal"
    elif mol.HasSubstructMatch(_KETONE):
        group = "ketal"
    else:
        return
    if group not in masks:
        return
    protect, release = masks[group]
    reduction = "LiAlH4 ester reduction"
    for masked in _products((start,), protect):
        if _has_aldehyde(masked) or Chem.MolFromSmiles(masked).HasSubstructMatch(_KETONE):
            continue
        report = reaction_outcomes(masked, reduction)
        if report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]:
            continue
        for group in report["outcomes"]:
            for intermediate in group:
                for product in _products((intermediate,), release):
                    steps = (
                        _step((start,), protect, masked, "Protect the competing carbonyl before strong hydride reduction."),
                        _step((masked,), reduction, intermediate, "Retain the masked fragment after ester cleavage."),
                        _step((intermediate,), release, product, "Restore the carbonyl after reduction."),
                    )
                    if all(steps):
                        yield steps


def _ester_additions(start, reagents, protection, masks):
    """Two additions of the same stock RMgX, never offer the ketone as an endpoint."""
    mol = Chem.MolFromSmiles(start)
    if len(mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)!@O[CX4]"))) != 1:
        return
    if mol.HasSubstructMatch(_KETONE) or mol.HasSubstructMatch(_ALDEHYDE):
        return
    hydroxyls = mol.GetSubstructMatches(_ALCOHOL)
    if hydroxyls:
        if not protection or "alcohol" not in masks or len(hydroxyls) != 1 or mol.HasSubstructMatch(Chem.MolFromSmarts("O[Si]")):
            return
        mask, release = masks["alcohol"]
    substitution = "ester Grignard acyl substitution"
    for ester in (_products((start,), mask) if hydroxyls else (start,)):
        for reagent in reagents:
            pair = (ester, reagent)
            for ketone in _products(pair, substitution):
                for alcohol in _products((ketone, reagent), "Grignard addition"):
                    steps = (
                        _step(pair, substitution, ketone, "Formal ketone only; further addition is expected."),
                        _step((ketone, reagent), "Grignard addition", alcohol,
                              "Use the same Grignard partner again before workup."),
                    )
                    if not all(steps):
                        continue
                    if not hydroxyls:
                        yield steps
                        continue
                    for product in _products((alcohol,), release):
                        block = (_step((start,), mask, ester, "Mask the alcohol to avoid quenching RMgX."),
                                 *steps, _step((alcohol,), release, product, "Restore the original alcohol."))
                        if all(block):
                            yield block


def _metal_precursors(metal, available):
    """Match an inverse RMgBr handle to actual RX and the corresponding RMgX."""
    if "[Mg]" not in metal:
        return
    mol = Chem.MolFromSmiles(metal)
    site = mol.GetSubstructMatch(Chem.MolFromSmarts("[#6][Mg;D2][Br,Cl,I;D1]"))
    if not site:
        return
    _, mg, leaving = site
    for number in (35, 17, 53):
        halide = Chem.RWMol(mol)
        halide.ReplaceAtom(mg, Chem.Atom(number))
        halide.RemoveAtom(leaving)
        Chem.SanitizeMol(halide)
        precursor = _syn_key(halide)
        if precursor in available:
            reagent = Chem.RWMol(mol)
            reagent.ReplaceAtom(leaving, Chem.Atom(number))
            yield precursor, halide, _syn_key(reagent)


def _retain_carbonyl_mask(inputs, reaction, target, stock, prepared):
    """Use an observed hydrolysis edge as a lookup, not as a synthesis step."""
    for opened, metal in (inputs, inputs[::-1]):
        if metal not in stock and metal not in prepared:
            continue
        for feeds, release in prepared.get(opened, ()):
            if release not in _DIOL_RELEASE or feeds[0] not in stock:
                continue
            pair = (feeds[0], metal)
            for adduct in _products(pair, reaction):
                last = _step((adduct,), release, target, "Hydrolyze the retained mask after metal addition.")
                if last and last["check"] == "exact_match":
                    first = _step(pair, reaction, adduct, "Add to the exposed carbonyl with the other site masked.")
                    if first and first["check"] == "exact_match":
                        yield first, last


def _masked_metal_routes(inputs, target, stock, reaction, masks):
    """Mask an electrophile or protic alcohol before metal insertion."""
    for metal, partner in (inputs, inputs[::-1]):
        for precursor, halide, _ in _metal_precursors(metal, stock):
            if halide.HasSubstructMatch(_ALDEHYDE):
                group = "acetal"
            elif halide.HasSubstructMatch(_KETONE):
                group = "ketal"
            elif len(halide.GetSubstructMatches(_ALCOHOL)) == 1:
                group = "alcohol"
            else:
                continue
            if group not in masks:
                continue
            protect, release = masks[group]
            site_name = "alcohol" if group == "alcohol" else "carbonyl"
            for mask in _products((precursor,), protect):
                for reagent in _products((mask,), "Grignard formation"):
                    pair = (reagent, partner) if reaction == "Grignard epoxide opening" else (partner, reagent)
                    for adduct in _products(pair, reaction):
                        steps = (
                            _step((precursor,), protect, mask, f"Mask the {site_name} before metal insertion."),
                            _step((mask,), "Grignard formation", reagent, "Prepare the masked nucleophile."),
                            _step(pair, reaction, adduct, f"Join the carbon fragments before unmasking the {site_name}."),
                            _step((adduct,), release, target, f"Restore the {site_name} after addition."),
                        )
                        if all(steps):
                            yield steps


def _malonate_esters(stock):
    """Restrict discarded ester groups to simple malonates present in stock."""
    for name, alkyl in (("methyl", "[CH3]"), ("ethyl", "[CH2][CH3]")):
        pattern = Chem.MolFromSmarts(f"[CX4](C(=O)O{alkyl})C(=O)O{alkyl}")
        if any(Chem.MolFromSmiles(s).HasSubstructMatch(pattern) for s in stock):
            yield name + " ester formation"


_DITHIANE_CUTS = {
    name: rdChemReactions.ReactionFromSmarts(
        f"[#6:2]-{center}-[CX4;H2,H3;!$([CH2][CX4;H0]);!$([CH2]F):3]"
        ">>[#6:2][CH:1]1SCCCS1.[C:3]Br"
    )
    for name, center in (
        ("dithiane hydrolysis", "[C;!R:1](=O)"),
        ("Mozingo reduction", "[CH2;!R:1]"),
    )
}
_DITHIANE_PARENT = rdChemReactions.ReactionFromSmarts("[CH:1]1SCCCS1>>[CH:1]=O")
_UNSATURATED_CC = Chem.MolFromSmarts("[#6]=,#[#6]")
_DITHIANE_CAP = "Dithiane cut cap reached; some precursor sets were omitted."


def _dithiane_options(target, endings, stock, incoming, issues):
    """Undo loss of the sulfur auxiliary together with the adjacent C–C cut."""
    mol = Chem.MolFromSmiles(target)
    # Keep this bridge to simple saturated/aryl fragments. Avoid other
    # electrophiles, acidic groups and reducible pi bonds during alkylation
    # and desulfurization. The sole oxygen, if present, must be the ketone.
    if any(a.GetAtomicNum() not in (6, 8, 9) or a.GetFormalCharge() for a in mol.GetAtoms()):
        return
    oxygens = sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms())
    if oxygens > 1 or mol.HasSubstructMatch(_UNSATURATED_CC):
        return
    ending = "dithiane hydrolysis" if oxygens else "Mozingo reduction"
    if ending not in endings:
        return
    cuts = _DITHIANE_CUTS[ending].RunReactants((mol,), maxProducts=33)
    if len(cuts) > 32:
        issues.add(_DITHIANE_CAP)
    seen = set()
    for donor, bromide in cuts[:32]:
        Chem.SanitizeMol(donor)
        Chem.SanitizeMol(bromide)
        inputs = _syn_key(donor), _syn_key(bromide)
        if inputs in seen:
            continue
        seen.add(inputs)
        # Anchor the donor side to an actual dithiane or its parent aldehyde.
        # This lookup is a filter only: the search must still make both inputs.
        if inputs[0] not in stock and inputs[0] not in incoming:
            parent, = _DITHIANE_PARENT.RunReactants((donor,), maxProducts=1)[0]
            Chem.SanitizeMol(parent)
            aldehyde = _syn_key(parent)
            if aldehyde not in stock and aldehyde not in incoming:
                continue
        for intermediate in _products(inputs, "dithiane alkylation"):
            release = _step((intermediate,), ending, target,
                            "Remove the sulfur auxiliary to reveal the "
                            + ("ketone." if oxygens else "methylene group."))
            if release and release["check"] == "exact_match":
                join = _step(inputs, "dithiane alkylation", intermediate,
                             "Reverse the aldehyde carbon's polarity: the dithiane anion "
                             "displaces bromide at methyl or primary carbon.")
                if join and join["check"] == "exact_match":
                    yield join, release


def _malonate_options(target, esters):
    """Restore a lost carboxyl, then undo both hydrolyses. Verify all three arrows."""
    acid = Chem.MolFromSmiles(target)
    if len(acid.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[OH]"))) != 1:
        return
    restore = rdChemReactions.ReactionFromSmarts(
        "[CX4;!H0:1][C:2](=[O:3])[OH:4]>>[C:1](C(=O)O)[C:2](=[O:3])[OH:4]")
    for (product,) in restore.RunReactants((acid,)):
        Chem.SanitizeMol(product)
        diacid = _syn_key(product)
        for ester in esters:
            for mono in _products((diacid,), ester):
                for diester in _products((mono,), ester):
                    steps = (
                        _step((diester,), "ester hydrolysis", mono, "Expose the first carboxyl group."),
                        _step((mono,), "ester hydrolysis", diacid, "Complete hydrolysis of the malonate."),
                        _step((diacid,), "malonic acid derivative decarboxylation", target,
                              "Lose one carboxyl group; the other supplies the acid carbon."),
                    )
                    if all(steps):
                        yield steps


def _alcohol_acylation(inputs, stock, protection, target):
    """Use an actual acid chloride for an ester cut; mask a competing amine."""
    if not any("Cl" in s for s in stock):
        return
    for alcohol, acid in (inputs, inputs[::-1]):
        substrate = Chem.MolFromSmiles(alcohol)
        if len(substrate.GetSubstructMatches(Chem.MolFromSmarts("[CX4][OH]"))) != 1:
            continue
        mol = Chem.MolFromSmiles(acid)
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)[OH]"))
        if len(sites) != 1:
            continue
        leaving = mol.GetAtomWithIdx(sites[0][-1])
        leaving.SetAtomicNum(17)
        leaving.SetNumExplicitHs(0)
        leaving.SetIsotope(0)
        mol.UpdatePropertyCache()
        chloride = _syn_key(mol)
        if chloride not in stock:
            continue
        reaction = "alcohol acylation with acid chloride"
        amines = substrate.GetSubstructMatches(_FREE_AMINE)
        if not amines:
            step = _step((alcohol, chloride), reaction, target, "Use the stock acid chloride directly.")
            if step:
                yield (step,)
            continue
        if protection and alcohol in stock:
            yield from _protected_oxygen(alcohol, chloride, reaction, target)


_BOC_CONFLICT = Chem.MolFromSmarts("[$([SH]),$(O-C(C)(C)C),$([CX4](-O)(-O)),$(O[Si])]")


def _protected_oxygen(alcohol, donor, reaction, target):
    """Count protection, O-transfer and release as three replayed steps."""
    substrate, partner = map(Chem.MolFromSmiles, (alcohol, donor))
    site = _PHENOL if reaction == "phenol Williamson synthesis" else _ALCOHOL
    if (len(substrate.GetSubstructMatches(_FREE_AMINE)) != 1
            or len(substrate.GetSubstructMatches(site)) != 1
            or any(m.HasSubstructMatch(_BOC_CONFLICT) for m in (substrate, partner))):
        return
    alkylation = reaction in _ETHERS
    if alkylation and (partner.HasSubstructMatch(_ALCOHOL) or
                       Chem.MolFromSmiles(target).HasSubstructMatch(_BOC_CONFLICT)):
        return
    release_note = ("Remove Boc under acid, then neutralize to the free amine." if alkylation else
                    "Remove Boc under acid. Check ester stability and O-to-N acyl migration "
                    "on neutralization; the target shows the free base.")
    for mask in _products((alcohol,), "Boc amine protection"):
        if Chem.MolFromSmiles(mask).HasSubstructMatch(_FREE_AMINE):
            continue
        for intermediate in _products((mask, donor), reaction):
            steps = (
                _step((alcohol,), "Boc amine protection", mask, "Mask the competing amine first."),
                _step((mask, donor), reaction, intermediate, "React at the exposed hydroxyl group."),
                _step((intermediate,), "Boc deprotection", target, release_note),
            )
            if all(steps):
                yield steps


def _ester_sources(available, *, unmask=False, ammonia_sources=None, nitrile_sources=None):
    """Index acyclic esters by acyl fragment, separating reduction from exchange."""
    from ._acyl_exchange import _SITE, _exchange_sites

    sources, reductions = {}, {}
    if unmask:
        # A deprotected ester is a proposal, never a new stock entry.
        # The reverse search must still find and replay its cleavage.
        methyl_ether = Chem.MolFromSmarts("cO[CH3]")
        ester = Chem.MolFromSmarts("[#6]C(=O)O[CX4]")
        candidates = set(available)
        for feed in sorted(available):
            if "c" not in feed or feed.count("O") < 3:
                continue
            mol = Chem.MolFromSmiles(feed)
            if mol.HasSubstructMatch(methyl_ether) and mol.HasSubstructMatch(ester):
                candidates.update(_products((feed,), "aryl methyl ether cleavage"))
        available = candidates
    for smiles in sorted(available):
        if smiles.count("O") < 2 or "=" not in smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        sites = mol.GetSubstructMatches(_SITE)
        exchange = _exchange_sites(mol)
        if len(sites) != 1 and not exchange:
            continue
        _, carbon, _, oxygen = (exchange or sites)[0][:4]
        if mol.GetAtomWithIdx(oxygen).GetAtomicNum() != 8:
            continue
        # Use the acid as a lookup key only. The actual ester must be made
        # or supplied and the substitution must replay with that exact ester.
        alkyl = next(a.GetIdx() for a in mol.GetAtomWithIdx(oxygen).GetNeighbors()
                     if a.GetIdx() != carbon)
        graph = Chem.RWMol(mol)
        graph.RemoveBond(oxygen, alkyl)
        graph.ReplaceAtom(oxygen, Chem.Atom(8))
        indices = []
        pieces = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=indices)
        acid = next(p for p, ids in zip(pieces, indices) if carbon in ids)
        key = _syn_key(acid)
        # Carbon acylation has its own spectator screen. Do not require an
        # ester to pass the unrelated alcohol exchange screen as well.
        if nitrile_sources is not None and len(sites) == 1:
            nitrile_sources.setdefault(key, []).append(smiles)
        if ammonia_sources is not None and len(sites) == 1 and not exchange:
            # An ester bearing a urea can fail the general acyl exchange
            # screen. Only explicit ammonia gets the independent replay.
            if mol.HasSubstructMatch(Chem.MolFromSmarts("[#6][NH]C(=O)[NH][#6]")):
                ammonia_sources.setdefault(key, []).append(smiles)
        if exchange:
            sources.setdefault(key, []).append(smiles)
        if len(sites) == 1 and not mol.HasSubstructMatch(Chem.MolFromSmarts("[$(C#N),$([N+](=O)[O-]),$(C(=O)[OH])]")):
            reductions.setdefault(key, []).append(smiles)
    return sources, reductions


def _stock_handles(stock, sulfonyl_chlorides=()):
    """Index actual stock by the representative handles emitted by inverse rules.

    These keys generate proposals only. Never add the representative to inventory.
    """
    from collections import defaultdict
    handles = defaultdict(set)
    if sulfonyl_chlorides:
        # Inverse C-alkylation writes bromide. Index actual primary
        # sulfonates by that key, including activations of prepared alcohols.
        # The planner must still synthesize each activated intermediate.
        key_rule = rdChemReactions.ReactionFromSmarts(
            "[CH2;$(C-[#6]):1]-!@OS(=O)(=O)[#6]>>[CH2:1]Br")
        for alcohol in sorted(stock):
            if "O" not in alcohol or not Chem.MolFromSmiles(alcohol).HasSubstructMatch(_PRIMARY_ALCOHOL):
                continue
            for chloride in sulfonyl_chlorides:
                for group in reaction_outcomes(alcohol, _O_SULFONYL, chloride)["outcomes"]:
                    for product in group:
                        if "S" not in product:
                            continue
                        for key, in key_rule.RunReactants((Chem.MolFromSmiles(product),)):
                            if not Chem.SanitizeMol(key, catchErrors=True):
                                handles[("enolate", _syn_key(key))].add(product)
    for smiles in sorted(stock):
        if "@" in smiles and "O" in smiles and "." not in smiles:
            # Reverse enolate cuts cannot reconstruct the former configuration
            # at the planarized carbon. Index one alpha methine at a time;
            # every other stereocenter and isotope remains part of the key.
            ketone = Chem.MolFromSmiles(smiles)
            for i in {j for a, _, _, b in ketone.GetSubstructMatches(_KETONE) for j in (a, b)}:
                atom = ketone.GetAtomWithIdx(i)
                if atom.GetTotalNumHs() != 1 or atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                    continue
                key = Chem.Mol(ketone)
                key.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                handles[("planar_alpha", _syn_key(key))].add(smiles)
        if smiles.count("O") >= 3 and "." not in smiles:
            # Either arm of a mixed anhydride can supply the retained acyl
            # group. The chloride is a lookup key, never a generated feed.
            for (acyl,) in _ANHYDRIDE_HANDLE.RunReactants((Chem.MolFromSmiles(smiles),)):
                if not Chem.SanitizeMol(acyl, catchErrors=True):
                    handles[("anhydride", _syn_key(acyl))].add(smiles)
        if "S" in smiles:
            for (representative,) in _SULFONATE_HANDLE.RunReactants((Chem.MolFromSmiles(smiles),)):
                if not Chem.SanitizeMol(representative, catchErrors=True):
                    handles[_syn_key(representative)].add(smiles)
        if "." in smiles and ("[Na+]" in smiles or "[K+]" in smiles):
            ion = _cyanide_fragment(Chem.MolFromSmiles(smiles))
            if ion is not None:
                handles[_syn_key(ion)].add(smiles)
        if not any(token in smiles for token in ("I", "Cl", "[Zn", "[Mg")):
            continue
        mol = Chem.MolFromSmiles(smiles)
        alpha_sites = {i for a, _, _, b in mol.GetSubstructMatches(_KETONE) for i in (a, b)}
        for atom in mol.GetAtoms():
            if atom.GetDegree() != 1 or atom.GetAtomicNum() not in (17, 35, 53):
                continue
            other = atom.GetNeighbors()[0]
            if other.GetAtomicNum() == 6 and other.GetIsAromatic() and atom.GetAtomicNum() == 53:
                replacement = 35
            elif (other.GetAtomicNum() == 6 and other.GetHybridization() == Chem.HybridizationType.SP3
                  and (other.GetTotalNumHs() >= 2 or
                       (other.GetTotalNumHs() == 1 and other.GetIdx() in alpha_sites))):
                replacement = 35
            elif other.GetAtomicNum() in (12, 30):
                replacement = 35 if other.GetAtomicNum() == 12 else 17
            else:
                continue
            if atom.GetAtomicNum() == replacement:
                continue
            representative = Chem.Mol(mol)
            site = representative.GetAtomWithIdx(atom.GetIdx())
            site.SetAtomicNum(replacement)
            site.SetIsotope(0)
            handles[_syn_key(representative)].add(smiles)
    return {key: tuple(sorted(values)) for key, values in handles.items()}


def _stock_couplings(inputs, rx, *, handles, donors, reductions, available, sulfonyl_chlorides=(),
                     nitrile_sources=None):
    """Propose supported coupling partners, including changes to both handles."""
    if rx == "aldol addition" and len(inputs) == 2:
        for donor, partner in (inputs, inputs[::-1]):
            for actual in handles.get(("planar_alpha", donor), ()):
                yield (actual, partner), rx
        return
    if rx in ("phenol acylation with acid chloride", "acid chloride aminolysis"):
        transfer = _AMINE_ANHYDRIDE if rx == "acid chloride aminolysis" else "phenol acylation with anhydride"
        for chloride, partner in (inputs, inputs[::-1]):
            for feed in sorted(handles.get(("anhydride", chloride), ())):
                yield (partner, feed), transfer
        return
    if rx in _ACYLATIONS:
        # The inverse writes a methyl ester. Compare only the retained acyl
        # fragment, then replay the actual donor including its leaving group.
        for ester, nitrile in (inputs, inputs[::-1]):
            arms = {}
            _ester_sources([ester], nitrile_sources=arms)
            for acid in arms:
                for feed in (nitrile_sources or donors).get(acid, ()):
                    if feed != ester:
                        yield (feed, nitrile), rx
        return
    if rx == "carboxylic acid reduction":
        for ester in reductions.get(inputs[0], ()):
            yield (ester,), "LiAlH4 ester reduction"
        return
    if len(inputs) == 2 and rx in ("amide formation", "esterification"):
        reaction = "ester aminolysis" if rx == "amide formation" else "transesterification"
        for acid, partner in (inputs, inputs[::-1]):
            for ester in donors.get(acid, ()):
                if rx == "amide formation" and Chem.MolFromSmiles(partner).HasSubstructMatch(
                        Chem.MolFromSmarts("[NH3;D0;+0]")):
                    yield (ester, partner), _AMMONOLYSIS
                else:
                    yield (ester, partner), reaction
        return
    from itertools import product
    if rx not in {_CN_ALKYL, _CN_ARYL, _FLUORIDE_CN, _CN_SULFONATE, _LACTAM, *_HANTZSCH, _AMINOTHIAZOLE, _HALO_CLOSURE, _ALKYL_THIOETHER, _ARYL_THIOETHER,
                  "Suzuki coupling", "Sonogashira coupling", "Heck coupling", *_ALKYLATIONS,
                  "Stille coupling", "Negishi coupling", "Kumada coupling",
                  "Miyaura borylation", "aryl pinacol boronate Suzuki coupling",
                  "acetylide alkylation", "Grignard nitrile addition", "Grignard addition to CO2",
                  "Grignard addition", "Grignard epoxide opening", "enolate alkylation",
                  "malonic ester alkylation", "acetoacetic ester alkylation"}:
        return
    choices = []
    for s in inputs:
        alternatives = set(handles.get(s, ()))
        if rx == "enolate alkylation":
            alternatives.update(handles.get(("enolate", s), ()))
            alternatives.update(handles.get(("planar_alpha", s), ()))
        if rx == _CN_SULFONATE and sulfonyl_chlorides and "S" in s:
            # Recover the alcohol from the representative mesylate, then use
            # the actual chloride. Both activation and displacement must replay.
            for (alcohol,) in _FROM_MESYLATE.RunReactants((Chem.MolFromSmiles(s),)):
                if Chem.SanitizeMol(alcohol, catchErrors=True):
                    continue
                for chloride in sulfonyl_chlorides:
                    result = reaction_outcomes(_syn_key(alcohol), _O_SULFONYL, chloride)
                    for group in result["outcomes"]:
                        alternatives.update(p for p in group if "S" in p)
        # These are proposals, never stock. The insertion still costs one
        # step and must replay from the corresponding halide.
        alternatives.update(metal for _, _, metal in _metal_precursors(s, available))
        choices.append((s, *sorted(alternatives - {s})))
    for proposal in product(*choices):
        if proposal != inputs:
            yield proposal, rx


def _terminal_extensions(target):
    """Work back from a terminal two-carbon unit to an alkyne; verify all changes."""
    mol = Chem.MolFromSmiles(target)
    for pattern, reaction in (
        ("[CH3;D1;+0:1][CH2;D2;+0:2][#6:3]", "alkyne complete hydrogenation"),
        ("[CH2;D1;+0:1]=[CH;D2;+0:2][#6:3]", "alkyne partial hydrogenation"),
    ):
        rule = rdChemReactions.ReactionFromSmarts(pattern + ">>[CH:1]#[C:2][#6:3]")
        seen = set()
        for precursor, in rule.RunReactants((mol,)):
            Chem.SanitizeMol(precursor)
            key = _syn_key(precursor)
            if key in seen:
                continue
            seen.add(key)
            step = _step((key,), reaction, target, "Check a terminal unsaturated precursor by forward replay.")
            if step:
                yield (step,)


def _aryl_alkyne_releases(target, stock, incoming, max_steps):
    """Reverse saturation only for a complete inventory-supported coupling."""
    available = stock | incoming.keys()
    if "c" not in target or not any("#" in s for s in available):
        return
    mol = Chem.MolFromSmiles(target)
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[$(C=C),$(C#C),$(c[Br,I]),$([N+](=O)[O-])]")):
        return
    seen = set()
    for x in ("Br", "I"):
        if not any(x in s for s in available):
            continue
        # Split at a non-ring bond and check both entire fragments, including
        # substituents and remote stereo. Neither is granted as a new leaf.
        rule = rdChemReactions.ReactionFromSmarts(
            "[c:1]-!@[CH2:2]-!@[CH2:3]-[#6:4]>>[c:1]" + x + ".[CH:2]#[CH0:3]-[#6:4]")
        for aryl, terminal in rule.RunReactants((mol,)):
            if any(Chem.SanitizeMol(m, catchErrors=True) for m in (aryl, terminal)):
                continue
            inputs = _syn_key(aryl), _syn_key(terminal)
            if inputs in seen or not set(inputs) <= available:
                continue
            pending = set(inputs) - stock
            if len(pending) + 2 > max_steps or any(
                    not any(set(feeds) <= stock for feeds, _ in incoming[s]) for s in pending):
                continue
            seen.add(inputs)
            # Use the matched positions in the original goal. Only propose
            # reduction; the search must expand and verify the coupling.
            left, right = (a.GetIntProp("react_atom_idx") for a in terminal.GetAtoms()
                           if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") in (2, 3))
            precursor = Chem.RWMol(mol)
            precursor.GetBondBetweenAtoms(left, right).SetBondType(Chem.BondType.TRIPLE)
            for idx in (left, right):
                precursor.GetAtomWithIdx(idx).SetNumExplicitHs(0)
            Chem.SanitizeMol(precursor)
            reduction = _step((_syn_key(precursor),), "alkyne complete hydrogenation", target,
                              "Reduce the coupled internal alkyne after carbon assembly.")
            if reduction:
                yield (reduction,)


def _alkynyl_alcohols(target, stock, incoming, protection):
    """Join available terminal alkynes to stocked carbonyls before saturation."""
    from itertools import product

    goal = Chem.MolFromSmiles(target)
    if not goal.HasSubstructMatch(Chem.MolFromSmarts("[#6]-[CH2]-[CH2]-[CX4][OH]")):
        return
    carbonyl = Chem.MolFromSmarts("[CX3;!$(C(=O)[!#6;!#1])]=O")
    partners = [s for s in sorted(stock) if Chem.MolFromSmiles(s).HasSubstructMatch(carbonyl)]
    if not partners:
        return
    terminal = Chem.MolFromSmarts("[CH]#[C]-[#6]")
    mask = Chem.MolFromSmarts("[#6]-C#CC([OH])([CH3])[CH3]")
    for feed in sorted(stock | incoming.keys()):
        if "#" not in feed:
            continue
        mol = Chem.MolFromSmiles(feed)
        alkynes = [feed] if mol.HasSubstructMatch(terminal) else []
        if protection and mol.HasSubstructMatch(mask):
            report = reaction_outcomes(feed, _ALKYNE_RELEASE)
            for group in report["outcomes"]:
                alkynes.extend(s for s in group if Chem.MolFromSmiles(s).HasSubstructMatch(terminal))
        for alkyne, partner in product(dict.fromkeys(alkynes), partners):
            addition = "acetylide carbonyl addition"
            for alcohol in _products((alkyne, partner), addition):
                finish = _step((alcohol,), "alkyne complete hydrogenation", target,
                               "Reduce the triple bond after carbonyl addition and workup.")
                if not finish or finish["check"] != "exact_match":
                    continue
                steps = []
                if alkyne != feed:
                    steps.append(_step((feed,), _ALKYNE_RELEASE, alkyne,
                                       "Unmask the terminal alkyne before forming the acetylide."))
                steps.append(_step((alkyne, partner), addition, alcohol,
                                   "Add the terminal alkyne as its acetylide, then protonate."))
                if all(s and s["check"] == "exact_match" for s in steps):
                    yield (*steps, finish)


def _stock_displacements(feeds, target, max_steps):
    """Compose a short stock-side bridge, retaining a registry witness per operation."""
    from . import _role_engine

    goal = Chem.MolFromSmiles(target)
    # The terminal handle narrows the donor search. A match alone cannot
    # establish the carbon skeleton, accessible site or hand of the product.
    donors = (
        ("[CX4][OH]", "NaOAc", "acetate", "ester hydrolysis"),
        ("[CX4]OC(=O)[CH3]", "NaOAc", "acetate", None),
        ("[CX4]N=[N+]=[N-]", "NaN3", "azide", None),
        ("[CX4][NH2]", "NaN3", "azide", "azide reduction"),
        ("[CX4]C#N", "NaCN", "nitrile", None),
        ("[CX4]S[CH3]", "NaSMe", "methyl sulfide", None),
        ("[CX4]Sc", "NaSPh", "phenyl sulfide", None),
    )
    for pattern, donor, group, finish in donors:
        if not goal.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
            continue
        for start in feeds:
            handle = _role_engine._handle(Chem.MolFromSmiles(start))
            if not handle or handle[0] not in {"alcohol", "halide"}:
                continue
            activate = handle[0] == "alcohol"
            count = int(activate) + 1 + int(bool(finish))
            if not 2 <= count <= max_steps:
                continue
            names = ["alcohol mesylation"] if activate else []
            names.append(("sulfonate" if activate else "halide") + " to " + group)
            labels = (["MsCl, Et3N"] if activate else []) + [donor + " in DMF"]
            if finish:
                names.append(finish)
                labels.append("KOH, water, heat" if group == "acetate" else "LiAlH4 then water")
            rows = _role_engine._predict(Chem.MolFromSmiles(start), " then ".join(labels), "", None, [])
            if len(rows) != 1 or rows[0]["products"] != (target,):
                continue
            stages = rows[0]["changes"]["steps"]
            block = []
            for name, stage, label in zip(names, stages, labels, strict=True):
                step = _step((stage["substrate"],), name, stage["product"], stage["reason"])
                if not step or step["check"] != "exact_match":
                    break
                if name == "ester hydrolysis":
                    # The registry witness includes the neutral acid after workup.
                    label += " then H3O+"
                step["conditions"] = label
                if stage["template"] == "displace":
                    step["cautions"] = (*step["cautions"], "Backside substitution assumed; elimination can compete.")
                block.append(step)
            else:
                yield tuple(block)


def _activated_elimination(alcohol, target):
    """Try E2 from an available alcohol via a real, replayed sulfonate."""
    mol = Chem.MolFromSmiles(alcohol)
    if len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]"))) != 1 or mol.HasSubstructMatch(_FREE_AMINE):
        return
    for activation in ("alcohol tosylation", "alcohol mesylation"):
        for ester in _products((alcohol,), activation):
            elimination = _step((ester,), "sulfonate elimination", target,
                                "Remove a beta hydrogen anti to the sulfonate leaving group.")
            if elimination:
                first = _step((alcohol,), activation, ester,
                              "Activate the alcohol at oxygen without breaking the carbon–oxygen bond.")
                if first:
                    yield first, elimination


def _ring_hydroboration(target, *, oxidize_to=None):
    """Trace a ring alcohol back to an alkene, optionally replaying oxidation of each face."""
    mol = Chem.MolFromSmiles(target)
    if (not any(len(ring) in (5, 6, 7) for ring in mol.GetRingInfo().AtomRings())
            or any(a.GetAtomicNum() not in (6, 8) or a.GetIsotope() or a.GetFormalCharge()
                   for a in mol.GetAtoms()) or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in mol.GetBonds())):
        return
    query = Chem.MolFromSmarts("[OH]-[CH;R1]@[CH;R1](-[#6])")
    # Either carbon attached to the neighboring CH can satisfy the branch.
    for oxygen, c, neighbor in dict.fromkeys(match[:3] for match in mol.GetSubstructMatches(query)):
        graph = Chem.RWMol(mol)
        graph.GetBondBetweenAtoms(c, neighbor).SetBondType(Chem.BondType.DOUBLE)
        for i in (c, neighbor):
            graph.ReplaceAtom(i, Chem.Atom(6))
        graph.RemoveAtom(oxygen)
        Chem.SanitizeMol(graph)
        alkene = Chem.MolToSmiles(graph)
        reaction = "internal alkene hydroboration"
        # A reversed oxidation cannot tell us the configuration at the former
        # carbonyl. Carry each actual alcohol through PCC rather than assigning
        # a face to the inverse proposal or erasing the adjacent stereocenter.
        alcohols = _products((alkene,), reaction) if oxidize_to else (target,)
        for alcohol in alcohols:
            step = _step((alkene,), reaction, alcohol,
                         "Restore the ring alkene. Syn delivery of H and OH puts the neighboring "
                         "carbon substituent trans to OH. Both attack faces must be considered.")
            if not step or step["check"] != "exact_match":
                continue
            if not oxidize_to:
                yield (step,)
                continue
            oxidation = _step((alcohol,), "PCC secondary alcohol oxidation", oxidize_to,
                              "Oxidize the exact alcohol from this face. The alcohol center becomes "
                              "planar; check the adjacent configuration against the target.")
            if oxidation and oxidation["stereo_scope"] != "missing target stereo":
                oxidation["cautions"] += (
                    "The other face can lead to a different ketone stereoisomer. "
                    "This route does not establish enantioselectivity.",)
                yield step, oxidation


_PYRIMIDINE_CORE = Chem.MolFromSmarts("n1cnc(~O)cc1")
_KETO_ESTER = Chem.MolFromSmarts("[#6]C(=O)[CH,CH2]C(=O)O[CX4]")
_AMMONIA_SOURCE = Chem.MolFromSmarts("[NH3;D0;+0]")


def _amidine_annulations(target, stock, prepared):
    """Keep the real departing alcohol and charge activation as its own operation."""
    available = sorted(stock | prepared.keys())
    esters = [s for s in available if s.count("O") >= 3
              and Chem.MolFromSmiles(s).HasSubstructMatch(_KETO_ESTER)]
    if not esters:
        return
    donors = [s for s in sorted(stock) if "." not in s and
              Chem.MolFromSmiles(s).HasSubstructMatch(_AMMONIA_SOURCE)]
    for nitrile in available:
        if "#" not in nitrile or "N" not in nitrile:
            continue
        for ammonia in donors:
            pair = (nitrile, ammonia)
            for amidine in _products(pair, _nitrogen504._AMIDINE):
                first = _step(pair, _nitrogen504._AMIDINE, amidine, "Isolate the amidine before cyclization.")
                if not first or first["check"] != "exact_match":
                    continue
                for ester in esters:
                    for name in (_HYDROXYPYRIMIDINE, *_pyrimidinone508._STEPS):
                        last = _step((amidine, ester), name, target, "Condense with the available beta-keto ester.")
                        if last and last["check"] == "exact_match":
                            yield first, last


def _prepared_reductions(target, stock, prepared):
    """Test missing inverse cuts only at stock-supported condensation products."""
    if "N" not in target:
        return
    for intermediate, origins in prepared.items():
        if "=" not in intermediate or "N" not in intermediate:
            continue
        for feeds, name in origins:
            if len(feeds) != 2 or not set(feeds) <= stock:
                continue
            if name in (*_condensations468._KETO,
                        *_aldoxime_ethers._CAPTURE, _aldoxime_ethers._EXTENDED):
                reduction = "imine reduction"
                caution = ("Assume selective C=N reduction with N–O retention. "
                           "Check N–O cleavage and avoid catalytic dehalogenation.")
            elif name == _indole507._CONDENSE:
                reduction = "alkene hydrogenation"
                caution = ("Check indole reduction and catalyst inhibition by free amine. "
                           "Hydrogenation is proposed only at the nonaromatic alkene.")
            else:
                continue
            if _skeleton(target)[0] != _skeleton(intermediate)[0]:
                continue
            last = _step((intermediate,), reduction, target, "Reduce the stock-derived condensation product.")
            if not last or last["check"] != "exact_match":
                continue
            first = _step(feeds, name, intermediate, "Verify condensation before reduction.")
            if first and first["check"] == "exact_match":
                last["cautions"] += (caution,)
                yield first, last


_AMIDE_ACID = Chem.MolFromSmarts("[#6]C(=O)N.[C](=O)[OH]")


def _prepared_diamides(target, stock, prepared):
    """Form the second amide before reducing both acyl groups together."""
    if target.count("N") < 2 or "O" in target:
        return
    acids = [s for s in sorted(stock | prepared.keys()) if "N" in s and s.count("O") >= 3
             and Chem.MolFromSmiles(s).HasSubstructMatch(_AMIDE_ACID)]
    for acid in acids:
        for donor in sorted(stock):
            if ("N" not in donor or not Chem.MolFromSmiles(donor).HasSubstructMatch(_FREE_AMINE)
                    or _skeleton(acid)[1] + _skeleton(donor)[1] != _skeleton(target)[1]):
                continue
            for amide in _products((acid, donor), "amide formation"):
                last = _step((amide,), _DIAMIDE, target, "Reduce both amides after isolating the coupled product.")
                if last and last["check"] == "exact_match":
                    first = _step((acid, donor), "amide formation", amide,
                                  "Activate the free acid. Check imide formation and epimerization.")
                    if first and first["check"] == "exact_match":
                        yield first, last


def _prepared_deoxygenation(target, prepared):
    """Dehydrate a prepared diaryl carbinol, then reduce the isolated alkene."""
    if not prepared or "N" not in target or "c" not in target:
        return
    product = Chem.MolFromSmiles(target)
    if (not product.HasSubstructMatch(Chem.MolFromSmarts("[CH](-c)(-c)-[CX4]"))
            or any(a.GetAtomicNum() not in (6, 7) for a in product.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in product.GetBonds())):
        return
    for feed in sorted(prepared):
        if "O" not in feed or _skeleton(feed)[0] != _skeleton(target)[0]:
            continue
        if not Chem.MolFromSmiles(feed).HasSubstructMatch(
                Chem.MolFromSmarts("[OH]-[CX4](-c)(-c)-[CX4;!H0]")):
            continue
        for alkene in _products((feed,), "alcohol dehydration"):
            first = _step((feed,), "alcohol dehydration", alkene, "Isolate the diaryl alkene.")
            last = _step((alkene,), "alkene hydrogenation", target, "Reduce the isolated nonaromatic alkene.")
            if first and last and first["check"] == last["check"] == "exact_match":
                last["cautions"] += ("Check catalyst inhibition by nitrogen, hydrogenolysis "
                                     "and competing heteroarene reduction.",)
                yield first, last


_ORTHO_PROPYL = Chem.MolFromSmarts("[OH]c:c-[CH2][CH2][CH3]")
_ALLYL_HALIDE = Chem.MolFromSmarts("[CH2]=[CH][CH2][Cl,Br,I]")
_REDUCTION_RIVAL = Chem.MolFromSmarts(
    "[$(c[Br,I]),$(C=C),$(C#C),$(C=O),$(C#N),$(c[CH2]O),$([#16])]")


def _reduced_allyl_phenols(target, mol, stock, prepared):
    """Meet a real phenol at the start of an allylation–Claisen–reduction sequence."""
    if not mol.HasSubstructMatch(_ORTHO_PROPYL) or mol.HasSubstructMatch(_REDUCTION_RIVAL):
        return
    donors = [s for s in sorted(stock) if "=" in s and
              Chem.MolFromSmiles(s).HasSubstructMatch(_ALLYL_HALIDE)]
    if not donors:
        return
    williamson = _primary_transfer._PHENOL
    shift = _allyl_phenols._CLAISEN
    for phenol in sorted(stock | prepared.keys()):
        if "O" not in phenol or "c" not in phenol:
            continue
        feed = Chem.MolFromSmiles(phenol)
        if feed.GetNumHeavyAtoms() + 3 != mol.GetNumHeavyAtoms() or not feed.HasSubstructMatch(_PHENOL):
            continue
        for donor in donors:
            pair = (phenol, donor)
            for ether in _products(pair, williamson):
                for allyl in _products((ether,), shift):
                    end = _step((allyl,), "alkene hydrogenation", target,
                                "Reduce the terminal alkene after rearrangement. Check competing "
                                "heteroarene reduction, especially with benzofurans.")
                    if not end or end["check"] != "exact_match":
                        continue
                    start = _step(pair, williamson, ether, "Allylate the phenol on oxygen.")
                    move = _step((ether,), shift, allyl, "Transfer the distal allyl carbon to an open ortho site.")
                    if all(s and s["check"] == "exact_match" for s in (start, move)):
                        yield start, move, end


def _prepared_alkene_additions(target, prepared):
    """Join an exact dehydration product to a saturated hydrocarbon or tertiary alcohol."""
    end = Chem.MolFromSmiles(target)
    if not prepared or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                           for b in end.GetBonds()):
        return
    carbons = sum(a.GetAtomicNum() == 6 for a in end.GetAtoms())
    if carbons == end.GetNumAtoms():
        reaction = "alkene hydrogenation"
        reason = "Hydrogenate the alkene accessible by dehydration of a stock alcohol."
    elif (carbons + 1 == end.GetNumAtoms()
          and end.HasSubstructMatch(Chem.MolFromSmarts("[OH;+0]-[CX4]([#6])([#6])[#6]"))):
        reaction = "alkene hydration"
        reason = ("Hydrate the prepared alkene at the more substituted carbon. "
                  "Use aqueous acid after isolating the alkene from the dehydration mixture.")
    else:
        return
    for alkene, origins in prepared.items():
        if "=" not in alkene or not any(rx == "alcohol dehydration" for _, rx in origins):
            continue
        mol = Chem.MolFromSmiles(alkene)
        if (mol.GetNumAtoms() != carbons
                or sum(b.GetBondType() == Chem.BondType.DOUBLE for b in mol.GetBonds()) != 1
                or any(a.GetAtomicNum() != 6 for a in mol.GetAtoms())):
            continue
        step = _step((alkene,), reaction, target, reason)
        if step and step["check"] == "exact_match":
            if reaction == "alkene hydration":
                if step["selectivity"] != "major":
                    continue
                step["cautions"] += ("Hydration is reversible. Subsequent dehydration can regenerate "
                                     "the starting alkene; check competing alkene isomers.",)
            yield (step,)


_FIXED_GRIGNARDS = {
    Chem.CanonSmiles(smiles): f"ketone {group} addition"
    for smiles, group in (("C[Mg]Br", "methyl"), ("CC[Mg]Br", "ethyl"), ("c1ccccc1[Mg]Br", "phenyl"))
}


def _fixed_ketone_addition(inputs, target, available):
    """Use a named one-input template only for a simple, available ketone."""
    for ketone, reagent in (inputs, inputs[::-1]):
        if reagent not in _FIXED_GRIGNARDS or ketone not in available:
            continue
        mol = Chem.MolFromSmiles(ketone)
        if (not mol.HasSubstructMatch(_KETONE)
                or any(a.GetAtomicNum() not in (6, 8) for a in mol.GetAtoms())
                or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1
                or sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                       for b in mol.GetBonds()) != 1):
            continue
        step = _step((ketone,), _FIXED_GRIGNARDS[reagent], target,
                     f"The named reagent supplies {reagent} from outside stock. "
                     "Use carbon stock tracing to require an explicit donor.")
        if step and step["check"] == "exact_match":
            step["cautions"] += (f"Reagent carbon from {reagent} is not traced to stock.",)
            yield (step,)


def _reductive_deamination(mol, target, stock, prepared):
    """Try only amino precursors already reachable from the inventory."""
    seen = set()
    for candidate, in _RESTORE_AMINE.RunReactants((mol,)):
        if Chem.SanitizeMol(candidate, catchErrors=True):
            continue
        amine = _syn_key(candidate)
        if amine in seen or (amine not in stock and amine not in prepared):
            continue
        seen.add(amine)
        if len(candidate.GetSubstructMatches(_FREE_AMINE)) != 1:
            continue
        why = "Remove an available aryl amino group through its transient diazonium ion."
        for ion in _products((amine,), "aniline diazotization"):
            first = _step((amine,), "aniline diazotization", ion, why)
            last = _step((ion,), "diazonium reduction", target, why)
            if first and last and first["check"] == last["check"] == "exact_match":
                yield first, last


def _acetate_joins(target, mol, prepared, stock):
    """Find an exact prepared acetate, including one additional N-oxide transfer."""
    if not prepared or not mol.HasSubstructMatch(_ALCOHOL):
        return
    media = [name for name, pattern in _ester_release._MATCHING.items()
             if mol.HasSubstructMatch(pattern)]
    if not media:
        return
    for acetate in _products((target,), "acetyl alcohol protection"):
        for name in media:
            release = _step((acetate,), name, target, "Match the solvent to the ester that must survive.")
            if not release or release["check"] != "exact_match":
                continue
            if acetate in prepared:
                yield (release,)
            elif "CC(=O)OC(C)=O" in stock and "n" in acetate:
                for oxide in sorted(prepared):
                    if "[n+]" not in oxide or "[O-]" not in oxide:
                        continue
                    transfer = _step((oxide, "CC(=O)OC(C)=O"), _azine481._BOEKELHEIDE, acetate,
                                     "Isolate the required acetate before alcoholysis.")
                    if transfer and transfer["check"] == "exact_match":
                        yield transfer, release


_MOM_ETHER = Chem.MolFromSmarts("[CX4]-O-[CH2]-O-[CH3]")
_MOM_CONFLICT = Chem.MolFromSmarts(
    "[$([O;r3]),$(C(=O)[Cl,Br]),$(C(=O)OC(=O)),$([CX4](O)O),"
    "$(OC([CH3])([CH3])[CH3]),$(O[Si]),$(C=N),$(C=C-O)]")


def _unmask_alcohol(target, mol, prepared):
    """Release an exact inventory intermediate under compatible conditions."""
    if not prepared or not mol.HasSubstructMatch(_ALCOHOL):
        return
    # Test the retained groups, not the deliberately acid-labile MOM arm.
    # Look up actual ethers to retain isotope labels on discarded atoms.
    if not mol.HasSubstructMatch(_MOM_CONFLICT):
        for feed in sorted(prepared):
            if feed.count("O") != target.count("O") + 1:
                continue
            precursor = Chem.MolFromSmiles(feed)
            if precursor.GetNumHeavyAtoms() != mol.GetNumHeavyAtoms() + 3:
                continue
            if not precursor.HasSubstructMatch(_MOM_ETHER):
                continue
            step = _step((feed,), "MOM deprotection", target,
                         "Release the methoxymethyl ether with aqueous acid before using the alcohol.")
            if step and step["check"] == "exact_match":
                yield (step,)
    if mol.HasSubstructMatch(_BASE_SENSITIVE):
        return
    for mask in ("benzoyl", "acetyl"):
        for ester in _products((target,), f"{mask} alcohol protection"):
            if ester not in prepared:
                continue
            step = _step((ester,), f"{mask} alcohol deprotection", target,
                         "Use mild basic ester cleavage; avoid acidic workup with acid-sensitive masks.")
            if step and step["check"] == "exact_match":
                yield (step,)


_FREE_THIOUREA = Chem.MolFromSmarts("[NH2]C(=S)[NH][CX4,c]")
_ACYL_THIOUREA = Chem.MolFromSmarts("[#6]C(=O)[NH]C(=S)[NH][CX4,c]")


def _amide_to_amine(target, cuts, prepared, stock):
    """Connect an available primary amide via an exact, isolated nitrile."""
    for cut in cuts:
        name = cut["forward_reaction"]
        if name not in _capture501._REDUCTIONS or cut["forward_status"] != "exact_match":
            continue
        nitrile, = cut["precursors"]
        if nitrile in stock or nitrile in prepared:
            continue
        for amide in sorted(stock | prepared.keys()):
            if "O" not in amide or "N" not in amide or "=" not in amide:
                continue
            if not Chem.MolFromSmiles(amide).HasSubstructMatch(_PRIMARY_CARBOXAMIDE):
                continue
            dry = _step((amide,), "amide dehydration", nitrile,
                        "Dehydrate the available primary amide; isolate the nitrile before reduction.")
            if dry and dry["check"] == "exact_match":
                reduce = _step((nitrile,), name, target, "Retain both atoms of the nitrile in the aminomethyl group.")
                if reduce and reduce["check"] == "exact_match":
                    yield dry, reduce


_PRIMARY_CARBOXAMIDE = Chem.MolFromSmarts("[#6]C(=O)[NH2]")


def _ester_before_arylation(inputs, reaction, target, prepared, stock):
    """Consume a prepared benzyl halide before introducing an NH nucleophile."""
    from ._carboxylate449 import _STEPS as substitutions

    for aryl, donor in (inputs, inputs[::-1]):
        if donor not in stock or aryl.count("O") < 2 or aryl in stock or aryl in prepared:
            continue
        for halide in sorted(prepared):
            if not any(rx == _NBS_METHYL and all(s in stock for s in feeds)
                       for feeds, rx in prepared[halide]):
                continue
            for acid in sorted(stock):
                if acid.count("O") < 2:
                    continue
                ester = _step((acid, halide), substitutions[0], aryl,
                              "Displace the benzylic bromide before adding the nitrogen donor.")
                if not ester or ester["check"] != "exact_match":
                    continue
                join = _step((aryl, donor), reaction, target,
                             "Couple at the aryl halide after consuming the alkyl bromide.")
                if join and join["check"] == "exact_match":
                    yield ester, join


def _nitrogen_joins(target, cuts, prepared, stock):
    """Finish a prepared side chain before exposing its nitrogen."""
    for cut in cuts:
        name = cut["forward_reaction"]
        if name not in (*_azole487._STEPS, _carbamate487._FREE):
            continue
        masked, = cut["precursors"]
        if masked in prepared or masked in stock:
            continue
        release = _step((masked,), name, target, "Isolate the protected intermediate before N-deprotection.")
        if not release or release["check"] != "exact_match":
            continue
        if name in _azole487._STEPS:
            for feed in sorted(prepared):
                if "=" not in feed or "n" not in feed or not Chem.MolFromSmiles(feed).HasSubstructMatch(
                        _SIDE_CHAIN_ALKENE):
                    continue
                reduction = _step((feed,), "alkene hydrogenation", masked,
                                  "Reduce the prepared alkene before acidic cleavage. Check catalyst compatibility.")
                if reduction and reduction["check"] == "exact_match":
                    yield reduction, release
            continue
        # Keep a cyclic amine masked through phenoxide alkylation. The
        # discarded ester arm must come from the actual prepared structure.
        for feed in sorted(prepared):
            if not any(rx == _carbamate487._MASK for _, rx in prepared[feed]):
                continue
            links = Chem.MolFromSmiles(feed).GetSubstructMatches(_ESTER_LINK, maxMatches=2)
            if len(links) != 1:
                continue
            for group in reaction_outcomes(feed, "ester hydrolysis")["outcomes"]:
                for phenol in group:
                    if "N" not in phenol or not Chem.MolFromSmiles(phenol).HasSubstructMatch(_PHENOL):
                        continue
                    hydrolysis = _step((feed,), "ester hydrolysis", phenol, "Expose phenol under mild conditions.")
                    if not hydrolysis or hydrolysis["check"] != "exact_match":
                        continue
                    for donor in sorted(stock):
                        if not Chem.MolFromSmiles(donor).HasSubstructMatch(_PRIMARY_HALIDE):
                            continue
                        ether = _step((phenol, donor), "phenol Williamson synthesis", masked,
                                      "Keep nitrogen masked to avoid competing quaternization.")
                        if ether and ether["check"] == "exact_match":
                            yield hydrolysis, ether, release


def _hydroxy_amide(alcohol, prepared, stock, *, amide=None, restore=None):
    """Meet an exact amino alcohol via a prepared hydroxy acid and stock amine."""
    if "N" not in alcohol or "O" not in alcohol or alcohol in prepared or alcohol in stock:
        return
    acids = [(acid, feeds) for acid, edges in prepared.items()
             for feeds, name in edges if name == "NaBH4 ketone reduction"
             and feeds[0] in stock and Chem.MolFromSmiles(acid).HasSubstructMatch(_FREE_ACID)]
    if not acids:
        return
    donors = [s for s in sorted(stock) if "N" in s and Chem.MolFromSmiles(s).HasSubstructMatch(_FREE_AMINE)]
    for acid, feeds in acids:
        for donor in donors:
            if _skeleton(acid)[1] + _skeleton(donor)[1] != _skeleton(alcohol)[1]:
                continue
            candidates = (amide,) if amide else _products((acid, donor), "amide formation")
            for intermediate in candidates:
                reduce = _step((intermediate,), "LiAlH4 amide reduction", alcohol,
                               "Allow for hydride consumption by OH and complete the aqueous workup.")
                if not reduce or reduce["check"] != "exact_match":
                    continue
                start = _step(feeds, "NaBH4 ketone reduction", acid,
                              "Reduce the ketone before amide reduction.")
                join = _step((acid, donor), "amide formation", intermediate,
                             "Couple the hydroxy acid with the supplied amine. Check lactonization.")
                if not start or not join or start["check"] != "exact_match" or join["check"] != "exact_match":
                    continue
                if restore is None:
                    yield start, join, reduce
                else:
                    finish = _step((alcohol,), "PCC secondary alcohol oxidation", restore,
                                   "Restore the ketone last. Check competing oxidation of the amine.")
                    if finish and finish["check"] == "exact_match":
                        yield start, join, reduce, finish


def _reacylate_aniline(target, inputs, reaction, prepared, stock):
    """Join a stock-side preparation to hydrolysis and a separate N-acylation."""
    for donor, amine in (inputs, inputs[::-1]):
        if donor not in stock or amine in stock or amine in prepared:
            continue
        mol = Chem.MolFromSmiles(amine)
        if not mol.HasSubstructMatch(_ANILINE):
            continue
        for block in _release_options(amine, mol, prepared, ()):
            if len(block) != 1 or block[0]["reaction"] != "amide hydrolysis":
                continue
            release, = block
            masked, = release["inputs"]
            if masked == target or masked not in prepared:
                continue
            for feeds, name in prepared[masked]:
                if not all(s in stock for s in feeds):
                    continue
                first = _step(feeds, name, masked, "Retain the original acyl arm during preparation.")
                if not first or first["check"] != "exact_match":
                    continue
                last = _step(inputs, reaction, target,
                             "Isolate the free amine after hydrolysis before introducing the acyl donor.")
                if last and last["check"] == "exact_match":
                    yield first, release, last


def _release_options(target, mol, prepared, acetals):
    """Join one or two verified unmaskings to an exact prepared intermediate."""
    if mol.HasSubstructMatch(_FREE_THIOUREA):
        # A reverse cut cannot identify the discarded acyl group. Recover
        # it from the actual forward inventory; never invent a benzoyl arm.
        for candidate in sorted(prepared):
            if "S" not in candidate or "O" not in candidate:
                continue
            precursor = Chem.MolFromSmiles(candidate)
            if not precursor.HasSubstructMatch(_ACYL_THIOUREA):
                continue
            step = _step((candidate,), "amide hydrolysis", target,
                         "Remove the acyl arm from the prepared thiourea before ring formation.")
            if step and step["check"] == "exact_match":
                yield (step,)
    if mol.HasSubstructMatch(_PHENOL):
        for candidate in sorted(prepared):
            if candidate.count("O") < 2:
                continue
            precursor = Chem.MolFromSmiles(candidate)
            links = precursor.GetSubstructMatches(_ESTER_LINK, maxMatches=2)
            if len(links) != 1 or not precursor.GetAtomWithIdx(links[0][-1]).GetIsAromatic():
                continue
            step = _step((candidate,), "ester hydrolysis", target,
                         "Release the phenol from the prepared aryl ester and recover its acid.")
            if step and step["check"] == "exact_match":
                yield (step,)
    if mol.HasSubstructMatch(_ANILINE):
        # The free aniline cannot identify a lost acyl arm. Require an
        # actual prepared anilide, preserving the acid as a coproduct.
        for candidate in sorted(prepared):
            if "N" not in candidate or "O" not in candidate:
                continue
            precursor = Chem.MolFromSmiles(candidate)
            if not (precursor.HasSubstructMatch(_ANILIDE)
                    or precursor.HasSubstructMatch(_SECONDARY_ANILIDE)):
                continue
            step = _step((candidate,), "amide hydrolysis", target,
                         "Keep nitrogen acylated through earlier steps, then release the aniline.")
            if step and step["check"] == "exact_match":
                yield (step,)
    if mol.HasSubstructMatch(_KETONE) or mol.HasSubstructMatch(_ALDEHYDE):
        for candidate in sorted(prepared):
            if candidate.count("O") < 2:
                continue
            precursor = Chem.MolFromSmiles(candidate)
            # Even ethylene glycol removes three heavy atoms net (water
            # supplies the new carbonyl oxygen).
            if (precursor.GetNumHeavyAtoms() < mol.GetNumHeavyAtoms() + 3
                    or not precursor.HasSubstructMatch(_ACETAL_SITE)):
                continue
            for name in _DIOL_RELEASE:
                step = _step((candidate,), name, target,
                             "Hydrolyze the prepared cyclic mask and recover its actual diol.")
                if step and step["check"] == "exact_match":
                    yield (step,)
    if acetals and mol.HasSubstructMatch(_ALDEHYDE) and not mol.HasSubstructMatch(_ACETAL_SITE):
        for kind in acetals:
            for masked in _products((target,), f"aldehyde {kind} acetal formation"):
                step = _step((masked,), f"{kind} acetal hydrolysis", target,
                             "Carry the supplied acetal through compatible steps. Release the aldehyde last.")
                if step and step["check"] == "exact_match":
                    # Look for an exact meeting before spending nodes on
                    # unrelated routes to a hypothetical protected aldehyde.
                    if masked in prepared:
                        yield (step,)
                    masked_mol = Chem.MolFromSmiles(masked)
                    for first in _unmask_alcohol(masked, masked_mol, prepared):
                        yield (*first, step)
                    for first in _release_thiol(masked, masked_mol, prepared):
                        yield (*first, step)
    yield from _release_thiol(target, mol, prepared)


def _release_thiol(target, mol, prepared):
    if mol.HasSubstructMatch(_FREE_THIOL):
        # An acyl fragment is lost. Never guess it from the free thiol.
        for candidate in sorted(prepared):
            if "S" not in candidate:
                continue
            precursor = Chem.MolFromSmiles(candidate)
            if not precursor.HasSubstructMatch(_THIOESTER) or not precursor.HasSubstructMatch(mol):
                continue
            step = _step((candidate,), _THIOESTER_RELEASE, target,
                         "Recover the exact S-acyl intermediate and verify cleavage of its acyl–S bond.")
            if step and step["check"] == "exact_match":
                yield (step,)


_PRIMARY_N = Chem.MolFromSmarts("[NH2;D1;+0]-[CX4,c]")
_ALPHA_HALO_KETONE_FEED = Chem.MolFromSmarts("[Cl,Br][CH2]C(=O)[#6]")
_THIOUREA_FEED = Chem.MolFromSmarts("[NH2]C(=S)[NH2]")
_AMINOTHIAZOLE_SITE = Chem.MolFromSmarts("[NH2]c1nccs1")


def _prepared_capture(goal, stock, prepared, substrate, partner, reaction, reason):
    """Meet a prepared electrophile and stocked partner at a carbon-retaining cut."""
    donors = [s for s in sorted(stock) if "N" in s and Chem.MolFromSmiles(s).HasSubstructMatch(partner)]
    if not donors:
        return
    needed = _skeleton(goal)[1]
    for feed in sorted(prepared):
        if "O" not in feed or not Chem.MolFromSmiles(feed).HasSubstructMatch(substrate):
            continue
        for donor in donors:
            if _skeleton(feed)[1] + _skeleton(donor)[1] != needed:
                continue
            step = _step((feed, donor), reaction, goal, reason)
            if step and step["check"] == "exact_match":
                yield step


_ALDIMINE_MASK = Chem.MolFromSmarts("[c]-[CH]=!@[N;D2;+0]-[CX4]")
_IMINE_RIVAL = Chem.MolFromSmarts(
    "[$(C=N.C=N),$(C(=O)Cl),$(C(=O)OC(C)(C)C),$(O[Si]),$([CX4]([O;H0])[O;H0]),$([O;r3])]")
_OBN_MASK = Chem.MolFromSmarts("[CX4]OCc1ccccc1")


def _matching_fragments(feeds, reaction, query):
    report = reaction_outcomes(feeds[0], reaction, *feeds[1:])
    if not report["hit_match_cap"] and not report["invalid_outcomes"]:
        for group in report["outcomes"]:
            for fragment in group:
                if Chem.MolFromSmiles(fragment).HasSubstructMatch(query):
                    yield fragment


def _imine_exchange(target, mol, stock, prepared, donors):
    """Only release a real benzaldimine; never invent the discarded aryl arm."""
    if not mol.HasSubstructMatch(Chem.MolFromSmarts("[NH]C(=O)OC(C)(C)C")):
        return
    release_benzyl = (mol.HasSubstructMatch(_ALCOHOL)
                      and not mol.HasSubstructMatch(_HYDROGENOLYSIS_COMPETITOR)
                      and not mol.HasSubstructMatch(Chem.MolFromSmarts(
                          "[$(C=N),$(C#N),$(cCl),$([N+](=O)[O-]),$([CH]=O),$([#16])]")))
    for feed in sorted(stock | prepared.keys()):
        if "=" not in feed or "N" not in feed:
            continue
        source = Chem.MolFromSmiles(feed)
        if not source.HasSubstructMatch(_ALDIMINE_MASK) or source.HasSubstructMatch(_IMINE_RIVAL):
            continue
        for amine in _matching_fragments((feed,), "imine hydrolysis", _PRIMARY_N):
            first = _step((feed,), "imine hydrolysis", amine,
                          "Hydrolyze the imine, neutralize and separate the aldehyde before Boc transfer.")
            if not first or first["check"] != "exact_match":
                continue
            for donor in donors:
                for masked in _matching_fragments((amine, donor), _BOC_TRANSFER, _BOC_MASK):
                    if masked != target and not (release_benzyl and Chem.MolFromSmiles(
                            masked).HasSubstructMatch(_OBN_MASK)):
                        continue
                    protect = _step((amine, donor), _BOC_TRANSFER, masked,
                                    "Protect the released primary amine using supplied Boc2O.")
                    if not protect or protect["check"] != "exact_match":
                        continue
                    if masked == target:
                        yield first, protect
                    else:
                        last = _step((masked,), "benzyl deprotection", target,
                                     "Hydrogenolyze the benzyl ether after removing the reducible imine.")
                        if last and last["check"] == "exact_match":
                            yield first, protect, last


def _prepared_amine_options(target, mol, stock, prepared):
    """Join exact prepared amines to supplied Boc2O without assuming clean monoalkylation."""
    if not mol.HasSubstructMatch(_BOC_MASK):
        return
    donors = [s for s in sorted(stock) if s.count("O") >= 5
              and Chem.MolFromSmiles(s).HasSubstructMatch(_BOC_DONOR)]
    if not donors:
        return
    yield from _imine_exchange(target, mol, stock, prepared, donors)
    if not prepared:
        return
    for amine in _products((target,), "Boc deprotection"):
        # An N-methyl group may come from the carbonyl of a prepared
        # carbamate. Match the entire intermediate, including any isotope.
        reductions = []
        # Direct alkylation can continue to the tertiary amine. Prefer
        # protection followed by carbamate N-alkylation in that case.
        if any(rx != "amine alkylation" for _, rx in prepared.get(amine, ())):
            reductions.append(())
        # Reduction creates an N-bound methylene from the carbonyl carbon.
        # The reverse Boc rule omits detachable primary arms to avoid
        # promoting unselective amine alkylation. A stock-derived amide
        # reaches that amine by a different, independently replayable path.
        if Chem.MolFromSmiles(amine).HasSubstructMatch(Chem.MolFromSmarts("[CH2][NH][CX4]")):
            for step in _prepared_capture(
                    amine, stock, prepared, _ALDEHYDE, _PRIMARY_N, "reductive amination",
                    "Condense the prepared aldehyde with the supplied primary amine, then reduce "
                    "before protection. Check aldehyde reduction and overalkylation."):
                reductions.append((step,))
            for intermediate, edges in prepared.items():
                if not any(rx in ("amide formation", "acid chloride aminolysis")
                           and set(feeds) <= stock for feeds, rx in edges):
                    continue
                step = _step((intermediate,), "LiAlH4 amide reduction", amine,
                             "Reduce the isolated amide and complete workup before Boc protection.")
                if step and step["check"] == "exact_match":
                    reductions.append((step,))
        # A radical bromination followed by N capture cannot be seen in a
        # single forward layer. Keep the exact isolated bromide and require
        # the supplied primary amine to give this particular secondary amine.
        if Chem.MolFromSmiles(amine).HasSubstructMatch(Chem.MolFromSmarts("c[CH2][NH][CX4]")):
            for bromide, edges in prepared.items():
                if not any(rx == _NBS_METHYL and set(feeds) <= stock for feeds, rx in edges):
                    continue
                for feed in sorted(stock):
                    if "N" not in feed or not Chem.MolFromSmiles(feed).HasSubstructMatch(
                            Chem.MolFromSmarts("[NH2;D1]-[CX4]")):
                        continue
                    join = _step((bromide, feed), "amine alkylation", amine,
                                 "Limit the benzyl bromide and isolate the secondary amine before protection.")
                    if join and join["check"] == "exact_match":
                        join["cautions"] += ("Further alkylation can compete before Boc transfer.",)
                        reductions.append((join,))
        if Chem.MolFromSmiles(amine).HasSubstructMatch(Chem.MolFromSmarts("[NH][CH3]")):
            for feed in sorted(prepared):
                if not any(rx == "acid chloride aminolysis" for _, rx in prepared[feed]):
                    continue
                step = _step((feed,), _CARBAMATE, amine, "Reduce the prepared carbamate to the N-methyl amine.")
                if step and step["check"] == "exact_match":
                    reductions.append((step,))
        for prefix in reductions:
            for donor in donors:
                step = _step((amine, donor), _BOC_TRANSFER, target,
                             "Transfer Boc from supplied dicarbonate to the prepared amine.")
                if step and step["check"] == "exact_match":
                    yield (*prefix, step)


def _prepared_aldoximes(target, cuts, stock, prepared):
    """Keep a supplied alkoxyamine rather than guessing an implicit N source."""
    for name, reduction, donor in zip(_aldoxime_ethers._CAPTURE, _aldoxime_ethers._REDUCE, ("CON", "CCON")):
        if donor not in stock:
            continue
        candidates = {cut["precursors"][0] for cut in cuts if cut["forward_reaction"] == reduction}
        if not candidates:
            continue
        for aldehyde in sorted(prepared):
            if not Chem.MolFromSmiles(aldehyde).HasSubstructMatch(_ALDEHYDE):
                continue
            for intermediate in sorted(candidates):
                capture = _step((aldehyde, donor), name, intermediate, "Condense the prepared aldehyde with stock alkoxyamine.")
                if capture and capture["check"] == "exact_match":
                    release = _step((intermediate,), reduction, target, "Retain the alkoxyamine nitrogen on reduction.")
                    if release and release["check"] == "exact_match":
                        yield capture, release


def _prepared_dehalogenation(target, mol, prepared):
    """Recover a lost halide only from an actual stock-side product."""
    if not mol.HasSubstructMatch(Chem.MolFromSmarts("[cH]")):
        return
    for candidate in sorted(prepared):
        if not any(candidate.count(x) > target.count(x) for x in ("Cl", "Br", "I")):
            continue
        precursor = Chem.MolFromSmiles(candidate)
        if precursor.GetNumHeavyAtoms() != mol.GetNumHeavyAtoms() + 1:
            continue
        if not precursor.HasSubstructMatch(mol, useChirality=True):
            continue
        step = _step((candidate,), "aromatic dehalogenation", target,
                     "Remove the residual aryl halide after the stock-side transformation.")
        if step and step["check"] == "exact_match":
            yield (step,)


def _ester_aminations(target, stock, prepared, excluded):
    """Keep a prepared ester through two activated aryl substitutions."""
    mol = Chem.MolFromSmiles(target)
    if not mol.HasSubstructMatch(_FREE_ACID) or len(
            mol.GetSubstructMatches(Chem.MolFromSmarts("c-N"), maxMatches=2)) < 2:
        return
    donors = []
    for feed in sorted(stock):
        if "N" not in feed:
            continue
        partner = Chem.MolFromSmiles(feed)
        for h, name in zip((2, 1), _snar469._ARYL[:2]):
            if partner.HasSubstructMatch(Chem.MolFromSmarts(f"[NH{h};!$(N-C=O)]")):
                donors.append((feed, name))
    if not donors:
        return
    for ester, edges in prepared.items():
        if ester.count("F") < 2:
            continue
        for feeds, rx in edges:
            if rx != "esterification" or not set(feeds) <= stock:
                continue
            for release, masked in _ester_precursors(mol, _ester_handles((ester,)), excluded):
                if release != "ester hydrolysis":
                    continue
                for first, second in _double_amination(ester, masked, donors):
                    start = _step(feeds, rx, ester, "Esterify the acid before amination.")
                    end = _step((masked,), release, target, "Hydrolyze after both substitutions.")
                    if start and end and start["check"] == end["check"] == "exact_match":
                        yield start, first, second, end


def _double_amination(ester, masked, donors):
    needed = _skeleton(masked)[1] - _skeleton(ester)[1]
    for a, first in donors:
        partners = [(b, name) for b, name in donors if _skeleton(a)[1] + _skeleton(b)[1] == needed]
        if not partners:
            continue
        report = reaction_outcomes(ester, first, a)
        if report["hit_match_cap"] or report["invalid_outcomes"]:
            continue
        for intermediate in (s for group in report["outcomes"] for s in group if "c" in s and "F" in s):
            for b, second in partners:
                join = _step((intermediate, b), second, masked,
                             "Replace another activated fluoride before hydrolysis.")
                if not join or join["check"] != "exact_match":
                    continue
                begin = _step((ester, a), first, intermediate, "Check each activated site on the ester.")
                if begin and begin["check"] == "exact_match":
                    yield begin, join


def _prepared_haloester(target, mol, stock, prepared):
    """Use the prepared haloester as the electrophile, then release its acid."""
    if not mol.HasSubstructMatch(_FREE_ACID) or not mol.HasSubstructMatch(
            Chem.MolFromSmarts("c-O-[CX4]")):
        return
    acylation = "alcohol acylation with acid chloride"
    phenols = [s for s in sorted(stock) if "O" in s and Chem.MolFromSmiles(s).HasSubstructMatch(_PHENOL)]
    for ester, edges in prepared.items():
        if not any(x in ester for x in ("Cl", "Br", "I")):
            continue
        for feeds, rx in edges:
            if rx != acylation or not all(s in stock for s in feeds):
                continue
            chlorides = [s for s in feeds if Chem.MolFromSmiles(s).HasSubstructMatch(_ACYL_CHLORIDE)]
            if len(chlorides) != 1:
                continue
            for phenol in phenols:
                if _skeleton(phenol)[1] + _skeleton(chlorides[0])[1] != _skeleton(target)[1]:
                    continue
                pair = (phenol, ester)
                for intermediate in _products(pair, _primary_transfer._PHENOL):
                    release = _step((intermediate,), "ester hydrolysis", target,
                                    "Remove the temporary ester after forming the ether.")
                    if not release or release["check"] != "exact_match":
                        continue
                    start = _step(feeds, rx, ester, "Mask the acyl chloride before adding phenoxide.")
                    join = _step(pair, _primary_transfer._PHENOL, intermediate,
                                 "Displace the alkyl halide while retaining the ester.")
                    if start and join and start["check"] == join["check"] == "exact_match":
                        yield start, join, release


def _ether_before_hydrolysis(pair, target, ester_goals, stock, prepared):
    """Keep a real ester through phenol alkylation to avoid carboxylate capture."""
    for acid, halide in (pair, pair[::-1]):
        if halide not in stock or acid.count("O") < 3:
            continue
        substrate = Chem.MolFromSmiles(acid)
        if not substrate.HasSubstructMatch(_PHENOL):
            continue
        for name, ester in ester_goals(substrate):
            if name != "ester hydrolysis" or (ester not in stock and ester not in prepared):
                continue
            if Chem.MolFromSmiles(ester).HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")):
                continue
            for intermediate in _products((ester, halide), _primary_transfer._PHENOL):
                ether = _step((ester, halide), _primary_transfer._PHENOL, intermediate,
                              "Retain the ester during ether formation to avoid carboxylate alkylation.")
                release = _step((intermediate,), name, target,
                                "Hydrolyze the ester after consuming the alkyl halide.")
                if all(s and s["check"] == "exact_match" for s in (ether, release)):
                    yield ether, release


def _closure_esters(free, available):
    """Find intact esters by the alcohol they would release, without consuming them."""
    for ester in sorted(available):
        if ester.count("O") < 2 or "=" not in ester:
            continue
        donor = Chem.MolFromSmiles(ester)
        if len(donor.GetSubstructMatches(_ester_release._ESTER, maxMatches=2)) != 1:
            continue
        for arm in _ester_handles((ester,)):
            # A discarded halogen or stereocentre can distinguish the
            # real feed from the inverse. Only exact replay may accept it.
            if Chem.MolToSmiles(arm, isomericSmiles=False) == Chem.MolToSmiles(free, isomericSmiles=False):
                yield ester, donor.HasSubstructMatch(_KETONE)


def _ester_before_closure(inputs, reaction, target, available):
    """Restore a supplied O-acyl arm on either partner before ring closure."""
    for free, other in (inputs, inputs[::-1]):
        if "O" not in free:
            continue
        mol = Chem.MolFromSmiles(free)
        if not mol.HasSubstructMatch(_ALCOHOL):
            continue
        for ester, ketone in _closure_esters(mol, available):
            # The other feed may lose configuration, a labelled oxygen
            # or a labelled halide. Never strip those from actual replay.
            for partner, in concatenate(((other,),), _labelled_partners((other,), available, lost_center=True)):
                pair = (ester, partner) if ketone else (partner, ester)
                report = reaction_outcomes(pair[0], reaction, pair[1])
                if report["hit_match_cap"] or report["invalid_outcomes"]:
                    continue
                for intermediate in concatenate.from_iterable(report["outcomes"]):
                    ring = Chem.MolFromSmiles(intermediate)
                    if len(ring.GetSubstructMatches(_ester_release._ESTER, maxMatches=2)) != 1:
                        continue
                    close = _step(pair, reaction, intermediate, "Carry the supplied ester through ring formation.")
                    release = _step((intermediate,), "ester hydrolysis", target,
                                    "Hydrolyze the ester after forming the ring.")
                    if all(s and s["check"] == "exact_match" for s in (close, release)):
                        yield close, release


def _ketone_index(feeds):
    """Index a lost carbonyl oxygen without erasing any surviving label."""
    index = {}
    for feed in sorted(feeds):
        if "O" not in feed or "=" not in feed:
            continue
        mol = Chem.MolFromSmiles(feed)
        sites = mol.GetSubstructMatches(_KETONE, maxMatches=2)
        if len(sites) != 1:
            continue
        oxygen = mol.GetAtomWithIdx(sites[0][2])
        key = feed
        if oxygen.GetIsotope():
            oxygen.SetIsotope(0)
            key = _syn_key(mol)
        index.setdefault(key, []).append(feed)
    return index


def _labelled_partners(inputs, available, *, lost_center=False):
    """Index by connectivity only for proposals. Replay the intact stereoisomers."""
    from itertools import product

    labelled = {}
    for item in sorted(available):
        if "[" not in item:
            continue
        mol = Chem.MolFromSmiles(item)
        if (lost_center and "@" in item) or any(atom.GetIsotope() for atom in mol.GetAtoms()):
            labelled.setdefault(Chem.MolToSmiles(mol, isomericSmiles=False), []).append(item)
    if not labelled:
        return
    choices = []
    for feed in inputs:
        key = Chem.MolToSmiles(Chem.MolFromSmiles(feed), isomericSmiles=False)
        choices.append([feed, *(x for x in labelled.get(key, ()) if x != feed)])
    for pair in product(*choices):
        if pair != tuple(inputs):
            yield pair


def _labelled_diazonium_routes(inputs, target, available):
    """Both nitrogens disappear in solvolysis. Replay actual feeds before loss."""
    ion, water = sorted(inputs, key=lambda x: Chem.MolFromSmiles(x).GetNumAtoms(), reverse=True)
    for feed, in _labelled_partners((ion,), available):
        step = _step((feed, water), _DIAZO_WATER, target, "Check the supplied labelled diazonium ion.")
        if step and step["check"] == "exact_match":
            yield (step,)

    # Restore NH2 only at the site being hydrolyzed. The isotope-free
    # comparison proposes inputs; the two exact steps verify every label.
    mol = Chem.MolFromSmiles(ion)
    _, proximal, distal = mol.GetSubstructMatch(_DIAZONIUM)
    amine = Chem.RWMol(mol)
    nitrogen = amine.GetAtomWithIdx(proximal)
    nitrogen.SetFormalCharge(0)
    nitrogen.SetNumExplicitHs(2)
    amine.RemoveAtom(distal)
    Chem.SanitizeMol(amine)
    candidate = _syn_key(amine)
    explicit = _labelled_partners((candidate, "O=NO"), available)
    implicit = _labelled_partners((candidate,), available)
    for feeds in concatenate(explicit, implicit):
        if not set(feeds) <= available:
            continue
        name = _EXPLICIT_DIAZO if len(feeds) == 2 else "aniline diazotization"
        report = reaction_outcomes(feeds[0], name, *feeds[1:])
        if report["hit_match_cap"] or report["invalid_outcomes"]:
            continue
        for group in report["outcomes"]:
            ions = [s for s in group if Chem.MolFromSmiles(s).HasSubstructMatch(_DIAZONIUM)]
            if len(ions) != 1:
                continue
            intermediate, = ions
            first = _step(feeds, name, intermediate, "Use the supplied nitrogen labels.")
            last = _step((intermediate, water), _DIAZO_WATER, target, "Release the labelled nitrogen pair.")
            if first and last and first["check"] == last["check"] == "exact_match":
                yield first, last


def _masked_partners(ester, feeds):
    """Use the registered reactant order; keep cyanide activation explicit."""
    alcohol = Chem.MolFromSmiles(ester).HasSubstructMatch(_ALCOHOL)
    for partner in sorted(feeds):
        if "#" in partner:
            for ion in _products((partner,), _CN_ACTIVATION):
                activation = _step((partner,), _CN_ACTIVATION, ion, "Activate the supplied HCN before capture.")
                if activation and activation["check"] == "exact_match":
                    yield (ester, ion), _nitrile493._ION, (activation,)
            if "[C-]" in partner:
                yield (ester, partner), _nitrile493._ION, ()
        if not any(x in partner for x in ("Br", "Cl", "I")):
            continue
        if "[nH]" in ester:
            for x in ("Br", "Cl", "I"):
                if x in partner:
                    for rx in _primary_transfer._RING_SITES[x]:
                        yield (partner, ester), rx, ()
        if alcohol:
            if Chem.MolFromSmiles(partner).HasSubstructMatch(_ACYL_CHLORIDE):
                yield (ester, partner), "alcohol acylation with acid chloride", ()
            else:
                yield (ester, partner), "Williamson ether synthesis", ()


_TEMPORARY_ESTERS = (
    (_oxygen517._ALLYL, _oxygen517._RELEASE, Chem.MolFromSmarts("[CH2]=[CH][CH2]Br")),
    (_oxygen517._BENZYL, "benzyl ester deprotection", Chem.MolFromSmarts("c1ccccc1[CH2]Br")),
)
_HYDROGENOLYSIS_COMPETITOR = Chem.MolFromSmarts(
    "[$(C=C),$(C#C),$(c[Br,I]),$(c[CH2][O,N]),$(C(=O)OCc)]")


def _masked_acid_joins(target, stock, prepared):
    """Carry a real allyl or benzyl ester through one competing substitution."""
    for donor in sorted(stock):
        if "Br" not in donor:
            continue
        for mask, release, query in _TEMPORARY_ESTERS:
            if not Chem.MolFromSmiles(donor).HasSubstructMatch(query):
                continue
            if mask == _oxygen517._BENZYL and Chem.MolFromSmiles(target).HasSubstructMatch(
                    _HYDROGENOLYSIS_COMPETITOR):
                continue
            for acid in sorted(stock | prepared.keys()):
                if acid == target or acid.count("O") < 2 or not Chem.MolFromSmiles(acid).HasSubstructMatch(_FREE_ACID):
                    continue
                report = reaction_outcomes(acid, mask, donor)
                for group in report["outcomes"]:
                    ester, = (s for s in group if "C" in s)
                    start = _step((acid, donor), mask, ester, "Mask the competing carboxylate first.")
                    if not start or start["check"] != "exact_match":
                        continue
                    for pair, rx, activation in _masked_partners(ester, stock - {acid, donor}):
                        for products in reaction_outcomes(pair[0], rx, pair[1])["outcomes"]:
                            for product in products:
                                if product.count("O") < 2:
                                    continue
                                end = _step((product,), release, target,
                                            "Remove the temporary ester after substitution. "
                                            "Check aryl dehalogenation and heterocycle reduction.")
                                if not end or end["check"] != "exact_match":
                                    continue
                                middle = _step(pair, rx, product, "Keep the carboxyl group masked.")
                                if middle and middle["check"] == "exact_match":
                                    yield start, *activation, middle, end


def _options(target, cuts, incoming, *, masks, issues, stock, couplings, prepared, fixed_donors,
             acetals=(), ester_goals=None, ammonia_sources=None):
    protection = masks is not None
    mol = Chem.MolFromSmiles(target)
    transient = mol.HasSubstructMatch(_DIAZONIUM)
    # Forward proposals must pass exactly the same restrictions and replay
    # checks as a reverse proposal. Never infer a route from similarity alone.
    for inputs, rx in incoming:
        if transient and rx not in ("aniline diazotization", _EXPLICIT_DIAZO):
            continue
        step = _step(inputs, rx, target, "Stock-side expansion meets this exact intermediate.")
        if step:
            yield (step,)
    if "C#C" in stock and not transient:
        yield from _terminal_extensions(target)
    if not transient:
        if "n" in target and mol.HasSubstructMatch(_PYRIMIDINE_CORE):
            yield from _amidine_annulations(target, stock, prepared)
        if prepared:
            yield from _prepared_reductions(target, stock, prepared)
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2][NH2]")):
            yield from _amide_to_amine(target, cuts, prepared, stock)
        if ester_goals:
            for rx, ester in ester_goals(mol):
                if ((ester,), rx) in incoming:
                    continue
                step = _step((ester,), rx, target,
                             "Retain the supplied ester arm through earlier steps, then verify its removal.")
                if step and step["check"] == "exact_match":
                    if (rx == "ester hydrolysis" and prepared and "s" in target
                            and mol.HasSubstructMatch(_AMINOTHIAZOLE_SITE)):
                        for closure in _prepared_capture(
                                ester, stock, prepared, _ALPHA_HALO_KETONE_FEED, _THIOUREA_FEED,
                                _HANTZSCH[0], "Close the aminothiazole before ester hydrolysis. "
                                "Check oxime geometry and stability through both operations."):
                            # Retain a supplied halogen source as a complete proposal
                            # before searching for a generic radical halogenation.
                            halo = closure["inputs"][0]
                            for feeds, name in prepared.get(halo, ()):
                                if name not in (_assembly470._ALPHA, _partners468._BROMO) or not set(feeds) <= stock:
                                    continue
                                install = _step(feeds, name, halo, "Use the stocked halogen donor before cyclization.")
                                if install and install["check"] == "exact_match":
                                    yield install, closure, step
                            yield closure, step
                    yield (step,)
        if protection:
            if prepared and mol.HasSubstructMatch(_FREE_ACID):
                yield from _masked_acid_joins(target, stock, prepared)
            if prepared:
                yield from _nitrogen_joins(target, cuts, prepared, stock)
                yield from _prepared_haloester(target, mol, stock, prepared)
            yield from _prepared_amine_options(target, mol, stock, prepared)
            yield from _acetate_joins(target, mol, prepared, stock)
            yield from _unmask_alcohol(target, mol, prepared)
            yield from _release_options(target, mol, prepared, acetals)
        yield from _reductive_deamination(mol, target, stock, prepared)
        yield from _prepared_dehalogenation(target, mol, prepared)
        if prepared and ("CON" in stock or "CCON" in stock):
            yield from _prepared_aldoximes(target, cuts, stock, prepared)
        yield from _prepared_alkene_additions(target, prepared)
        if "c" in target and "O" in target:
            yield from _reduced_allyl_phenols(target, mol, stock, prepared)
        yield from _prepared_deoxygenation(target, prepared)
        yield from _prepared_diamides(target, stock, prepared)
        yield from _ring_hydroboration(target)
    for r in cuts:
        rx = r["forward_reaction"]
        if not protection and r["category"] == "Protection":
            continue
        if transient and rx not in ("aniline diazotization", _EXPLICIT_DIAZO):
            issues.add("Form aryl diazonium ions immediately before use.")
            continue
        inputs = r["precursors"]
        if protection and prepared and rx in ("acid chloride aminolysis", "amide formation"):
            yield from _reacylate_aniline(target, inputs, rx, prepared, stock)
        if rx == _nitrogen504._TRITYL and not any(
                feed.count("c") >= 18 and Chem.MolFromSmiles(feed).HasSubstructMatch(_TRITYL_AZOLE)
                for feed in stock | prepared.keys()):
            continue
        if rx in _release502._STEPS and not any(
                feed.count("F") >= 3 and Chem.MolFromSmiles(feed).HasSubstructMatch(_TRIFLUOROACETAMIDE)
                for feed in stock | prepared.keys()):
            # A free amine alone cannot identify the discarded acyl group.
            continue
        if rx in (*_secondary502._STEPS, *_aryl500._STEPS, _aromatic469._LACTAM) and prepared:
            yield from _ester_before_arylation(inputs, rx, target, prepared, stock)
        if rx == _DIAZO_WATER:
            if not any(x in stock and Chem.MolFromSmiles(x).GetNumAtoms() == 1 for x in inputs):
                continue
            yield from _labelled_diazonium_routes(inputs, target, stock | prepared.keys())
        if rx == _partners468._IONIC:
            for pair in _labelled_partners(inputs, stock | prepared.keys(), lost_center=True):
                step = _step(pair, rx, target, "Check the actual alcohol before erasing its configuration.")
                if step and step["check"] == "exact_match":
                    yield (step,)
            if inputs[0] not in stock and inputs[0] not in prepared:
                continue
        if rx == "borane carboxylic acid reduction":
            for pair in _labelled_partners(inputs, stock | prepared.keys()):
                step = _step(pair, rx, target, "Replay the supplied acid before losing oxygen labels.")
                if step and step["check"] == "exact_match":
                    yield (step,)
        # An ethyl terminus alone is weak evidence for a terminal alkene.
        # Require an available feed or a forward preparation for this cut.
        if rx in (_fluoride495._REDUCE, "borane carboxylic acid reduction", _diimide537._REDUCE):
            if inputs[0] not in stock and inputs[0] not in prepared:
                continue
        if rx in (_fluoride495._DAST, _fluoride495._OXAZ, *_fluoride495._DIOLS,
                  *_formyl496._STEPS, *_benzylic479._FORMYL, _ENAMINONE, _transfer480._METHYL,
                  *_methyl513._STEPS,
                  *_transfer480._SECONDARY, *_aryl500._STEPS, _aromatic469._LACTAM, *_capture501._STEPS,
                  _amines494._SECONDARY, *_protection501._STEPS, *_hetero501._STEPS,
                  *_capture503._STEPS, *_release502._STEPS,
                  *_hydrazine503._STEPS,
                  *_nitrogen504._STEPS,
                  *_haloamide502._STEPS, *_secondary502._STEPS, *_dihalide502._STEPS,
                  *_lactam502._STEPS, *_halogen502._STEPS, *_heterohalogen515._STEPS, *_furan533._STEPS,
                  _donors479._IODO, _donors479._BROMO, _donors479._CHLORO):
            for pair in _labelled_partners(inputs, stock | prepared.keys()):
                step = _step(pair, rx, target, "Replay labelled stock before fragment loss.")
                if step and step["check"] == "exact_match":
                    yield (step,)
        if rx in ("malonic acid derivative decarboxylation", _fluoride495._LOSS):
            # A labelled leaving carboxyl can distinguish the arms and
            # make the starting alpha carbon stereogenic.
            for feed in sorted(stock | prepared.keys()):
                if feed in inputs or "[" not in feed or feed.count("O") < 4:
                    continue
                step = _step((feed,), rx, target, "Check both carboxyl arms on the supplied feed.")
                if step and step["check"] == "exact_match":
                    yield (step,)
            # Restore a discarded arm only at an exact inventory meeting.
            # Diester sequences use the separate two-hydrolysis block.
            if inputs[0] not in stock and inputs[0] not in prepared:
                continue
        if rx in (_nitrile493._DECARB, _nitrile493._RING):
            # A methylene cannot recover the lost alpha configuration, nor
            # can the ring identify the isotope of the expelled ammonia.
            # Try the actual feed, never a stereo-stripped stock match.
            partner = tuple(s for s in inputs if "#" not in s)
            for feed in sorted(stock | prepared.keys()):
                if "#" not in feed or feed in inputs:
                    continue
                if rx == _nitrile493._DECARB and feed.count("O") < 2:
                    continue
                step = _step((feed, *partner), rx, target,
                             "Replay the actual nitrile before discarding the leaving fragment.")
                if step and step["check"] == "exact_match":
                    yield (step,)
        if (rx in ("ester hydrolysis", "LiAlH4 ester reduction")
                and inputs[0] not in stock and inputs[0] not in prepared):
            # The one-step display suggests representative esters. Use
            # ester_goals above for deeper cuts with inventory-derived arms.
            continue
        if rx in _AMINE_RELEASES and inputs[0] not in prepared and inputs[0] not in stock:
            # More distant masked precursors require an intact stock anchor
            # and are considered separately by amine_releases().
            continue
        if protection and rx in _METAL_ADDITIONS and len(inputs) == 2:
            yield from _retain_carbonyl_mask(inputs, rx, target, stock, prepared)
        if rx in _PEROXY_TRANSFERS:
            for donor in sorted(stock):
                if donor.count("O") < 3 or not Chem.MolFromSmiles(donor).HasSubstructMatch(_PEROXYACID):
                    continue
                step = _step((*inputs, donor), _PEROXY_TRANSFERS[rx], target,
                             "Use the supplied peroxyacid and retain its acid coproduct.")
                if step and step["check"] == "exact_match":
                    yield (step,)
        if fixed_donors and rx == "Grignard addition" and len(inputs) == 2 and r["forward_status"] == "exact_match":
            yield from _fixed_ketone_addition(inputs, target, stock | prepared.keys())
        if rx == "alcohol dehydration" and (inputs[0] in stock or inputs[0] in prepared):
            yield from _activated_elimination(inputs[0], target)
        if rx == "esterification" and len(inputs) == 2:
            yield from _alcohol_acylation(inputs, stock, protection, target)
        if rx == "amide formation" and len(inputs) == 2 and ammonia_sources:
            for acid, amine in (inputs, inputs[::-1]):
                if amine not in stock or not Chem.MolFromSmiles(amine).HasSubstructMatch(
                        Chem.MolFromSmarts("[NH3;D0;+0]")):
                    continue
                for ester in ammonia_sources.get(acid, ()):
                    direct = _step((ester, amine), _AMMONOLYSIS, target,
                                   "Use supplied ammonia on the ester and check the leaving alcohol.")
                    if direct and direct["check"] == "exact_match":
                        yield (direct,)
        if rx == "amide formation" and len(inputs) == 2 and ester_goals and prepared:
            # A prepared ester may need hydrolysis before coupling. Look up
            # its exact structure rather than reducing and reoxidizing it.
            for acid, amine in (inputs, inputs[::-1]):
                if amine not in stock or acid in stock or acid in prepared or acid.count("O") < 2:
                    continue
                for name, ester in ester_goals(Chem.MolFromSmiles(acid)):
                    if name != "ester hydrolysis" or ester not in prepared:
                        continue
                    hydrolysis = _step((ester,), name, acid, "Hydrolyze the prepared ester before coupling.")
                    coupling = _step((acid, amine), rx, target, "Activate the acid and add the supplied amine.")
                    if all(s and s["check"] == "exact_match" for s in (hydrolysis, coupling)):
                        yield hydrolysis, coupling
        partners = couplings(inputs, rx)
        if rx in (*_HANTZSCH, _AMINOTHIAZOLE, *_thiourea480._CLOSURES.values()):
            for pair in _labelled_partners(inputs, stock | prepared.keys(), lost_center=True):
                step = _step(pair, rx, target, "Verify the original alpha-halo ketone before aromatization.")
                if step and step["check"] == "exact_match":
                    yield (step,)
            if protection and mol.HasSubstructMatch(_ALCOHOL):
                yield from _ester_before_closure(inputs, rx, target, stock | prepared.keys())
        if rx == _primary_transfer._PHENOL and ester_goals and target.count("O") >= 3:
            partners = tuple(partners)
            for pair in concatenate((inputs,), (p for p, name in partners if name == rx)):
                yield from _ether_before_hydrolysis(pair, target, ester_goals, stock, prepared)
        if protection and rx in _ETHERS and mol.HasSubstructMatch(_FREE_AMINE):
            # Reverse cuts write bromides. Replay the actual stock partner,
            # including a chloride or iodide, before committing to the block.
            partners = tuple(partners)
            for pair in concatenate((inputs,), (p for p, _ in partners)):
                if all(s in stock for s in pair):
                    for alcohol, donor in (pair, pair[::-1]):
                        yield from _protected_oxygen(alcohol, donor, rx, target)
        for proposal, reaction in partners:
            if target in proposal or (proposal, reaction) in incoming:
                continue
            reason = ("Replay the exact donor and partner. Enolization removes configuration only "
                      "at the reacting alpha carbon." if reaction in ("aldol addition", "enolate alkylation") else
                      "Transfer the matching acyl arm from the available anhydride and release the other acid."
                      if reaction in ("phenol acylation with anhydride", _AMINE_ANHYDRIDE) else
                      "Reduce the available ester with this acyl fragment. Retain the other alcohol as a coproduct."
                      if reaction == "LiAlH4 ester reduction" else
                      "Use the available ester with the required acyl fragment. Prepare both "
                      "inputs before exchanging the leaving group." if reaction != rx or rx in _ACYLATIONS else
                      "Use the available partner instead of the representative halide "
                      "in the inverse rule. Recheck the full reaction with that partner.")
            step = _step(proposal, reaction, target, reason)
            if step and step["check"] == "exact_match":
                yield (step,)
        status = r["forward_status"]
        if (protection and rx in _METHYLTHIO and _has_aldehyde(target)
                and "CSSC" in inputs and ("CSSC" in stock or "CSSC" in prepared)):
            yield from _protection(inputs, rx, target, masks)
        if rx == "LiAlH4 amide reduction" and status == "exact_match" and prepared:
            yield from _hydroxy_amide(target, prepared, stock, amide=inputs[0])
        if rx == "PCC secondary alcohol oxidation" and status == "exact_match":
            if protection and prepared:
                yield from _hydroxy_amide(inputs[0], prepared, stock, restore=target)
            yield from _ring_hydroboration(inputs[0], oxidize_to=target)
        if r["hit_match_cap"]:
            issues.add("Reverse match cap reached; some precursor sets were omitted.")
        if protection and inputs[0] in stock and (
            (rx == "PCC secondary alcohol oxidation" and status == "blocked")
            or (rx == "Wittig methylenation" and _has_aldehyde(inputs[0]) and _has_aldehyde(target))
        ):
            yield from _protection(inputs, rx, target, masks)
        if status == "blocked" and rx in ("Grignard addition", "Grignard epoxide opening", "organolithium addition"):
            issues.add(f"{target}: direct {rx} blocked by a functional group; check protic sites.")
            if protection:
                if rx != "Grignard epoxide opening":
                    yield from _protection(inputs, rx, target, masks)
                if rx.startswith("Grignard"):
                    yield from _masked_metal_routes(inputs, target, stock, rx, masks)
            continue
        if status not in ("exact_match", "stereochemistry_unspecified"):
            if rx == "Diels-Alder" and status == "connectivity_mismatch":
                issues.update(f"{target}: {warning}" for warning in r["warnings"][1:])
            if status in ("inconclusive", "error", "unavailable"):
                issues.add(f"{target}: {rx} check {status}.")
            continue
        if (rx == "NaBH4 ketone reduction" and _has_aldehyde(inputs[0])) or _bypasses_aldehyde(inputs, rx, target):
            issues.add(
                f"{target}: an aldehyde competes for {rx}; protect it before reacting at the ketone."
            )
            if protection:
                yield from _protection(inputs, rx, target, masks)
            continue
        reason = r["disconnection"] + ". "
        if len(inputs) == 2:
            reason += "Make the linking bond after preparing both fragments independently."
        else:
            reason += "Trace the changed site back to its precursor and check which groups also react."
        step = _step(inputs, rx, target, reason)
        if step:
            # The verified order places the ester first. Do not expand
            # a guessed leaving arm just because the amine was supplied.
            if (rx == "ester aminolysis" and step["inputs"][0] not in stock
                    and step["inputs"][0] not in prepared):
                continue
            yield (step,)
        else:
            issues.add(f"{target}: {rx} lacked a complete compatible forward replay.")


def _target_cuts(chain):
    """Trace each surviving target C–C edge to its last formation, not a bond-order change."""
    last = chain[-1]
    final = Chem.MolFromSmiles(last["forward_product"])
    cuts = []
    for bond in final.GetBonds():
        if any(a.GetAtomicNum() != 6 for a in (bond.GetBeginAtom(), bond.GetEndAtom())):
            continue
        edge = i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        needed = chain[-1]["product"]
        for number in range(len(chain), 0, -1):
            step = chain[number - 1]
            if step["product"] != needed:
                continue
            if step["forward_product"] != needed and not (step is last and step["check"] == "target_variant"):
                break
            if (i, j) in step["new_cc_bonds"] or (j, i) in step["new_cc_bonds"]:
                cuts.append((edge, number, step["reaction"]))
                break
            left, right = (step["carbon_origins"].get(k) for k in (i, j))
            if not left or not right or left[0] != right[0]:
                break
            needed = step["inputs"][left[0]]
            i, j = left[1], right[1]
    return tuple(cuts)


def _branch_depth(chain):
    levels = {}
    for step in chain:
        levels[step["product"]] = 1 + max((levels.get(s, 0) for s in step["inputs"]), default=0)
    return max(levels.values(), default=0)


def _strategy(chain, cuts):
    """Identify the actual preparative equivalents, even before a late FGI."""
    rows = []
    for edge, number, reaction in cuts:
        step = chain[number-1]
        equivalents = []
        for s in step["inputs"]:
            m = Chem.MolFromSmiles(s)
            roles = []
            for label, pattern in _strategic_handles:
                if m.HasSubstructMatch(pattern):
                    roles.append(label)
            equivalents.append((s, tuple(roles)))
        rows.append(dict(target_edge=edge, step=number, reaction=reaction,
                         equivalents=tuple(equivalents), later_steps=len(chain)-number))
    return tuple(rows)


_strategic_handles = [(name, Chem.MolFromSmarts(pattern)) for name, pattern in (
    ("carbon donor", "[#6]~[Mg,Li]"), ("polarized carbon acceptor", "[C]=O"),
    ("alkyl electrophile", "[CX4][Br,I,Cl]"), ("enolate precursor", "[CX4;!H0]C=O"),
    ("conjugated acceptor", "C=CC=O"), ("acetylide precursor", "[CH]#C"),
    ("carbon anion", "[C-]"), ("organoboron coupling partner", "[#6]B"),
    ("nitrile acceptor", "C#N"), ("aryl coupling handle", "c[Br,I,Cl]"),
)]


def _without_stereo_detours(routes):
    """Drop a linear excursion only when a shorter accepted plan already covers it."""
    def signature(chain):
        return tuple((s["reaction"], s["inputs"], s["product"]) for s in chain)

    if len(routes) < 2:
        return routes
    # Only compare plans that passed all constraints, including waypoints.
    direct = {(signature(chain), summary["outside_stock"]): chain for summary, chain in routes
              if not summary["unresolved"] and not summary["target_variants"]}

    def redundant(summary, chain):
        key = signature(chain)
        for i in range(len(chain) - 1):
            if not any(mark in chain[i]["product"] for mark in ("@", "/", "\\")):
                continue
            for j in range(i + 1, len(chain)):
                if chain[j]["inputs"] != (chain[j-1]["product"],):
                    break
                shortcut = (*key[i][:2], chain[j]["product"])
                shorter = direct.get((key[:i] + (shortcut,) + key[j+1:], summary["outside_stock"]))
                if shorter and chain[i]["product"] in _final_stereoisomers(shorter[i]):
                    return True
        return False

    return [pair for pair in routes if not redundant(*pair)]


def _explain_routes(routes, priority):
    """Describe the actual first ranking difference rather than a predicted yield."""
    if not routes:
        return
    best = routes[0][0]
    labels = {"longest_branch": "sequential stages", "unresolved": "unresolved steps", "target_variants": "target variants", "missing_count": "missing materials",
              "penalty": "penalty points", "steps": "steps", "caution_count": "cautions",
              "minor_steps": "disfavored steps", "competing_steps": "steps with competing outcomes",
              "mask_steps": "protection or removal steps", "outside_stock": "target carbons not traced to stock"}
    for index, (summary, chain) in enumerate(routes):
        made, levels = {}, {}
        uses = Counter(s for step in chain for s in step["inputs"])
        for i, step in enumerate(chain, 1):
            parents = tuple(sorted({made[s] for s in step["inputs"] if s in made}))
            levels[i] = 1 + max((levels[p] for p in parents), default=0)
            made[step["product"]] = i
            step.update(depends_on=parents, stage=levels[i], uses=uses[step["product"]])
        summary["longest_branch"] = max(levels.values())
        summary["target_cuts"] = _target_cuts(chain)
        summary["strategic_disconnections"] = _strategy(chain, summary["target_cuts"])
        summary["shared_intermediates"] = tuple(s for s in made if uses[s] > 1)
        summary["joins"] = tuple(i for i, step in enumerate(chain, 1) if len(step["depends_on"]) > 1)
        if not index:
            reason = "First by the selected ranking." if len(routes) > 1 else "Only route shown."
        else:
            difference = next((k for k in priority if summary[k] != best[k]), None)
            reason = (f"{summary[difference]} {labels[difference]} versus {best[difference]} in route 1."
                      if difference else "Tied with route 1 on all ranking criteria.")
        flags = []
        for i, step in enumerate(chain, 1):
            if step["selectivity"] in ("minor", "alternative"):
                flags.append(f"Step {i}: the model favors another outcome.")
            if step["alternatives"]:
                flags.append(f"Step {i}: {step['alternatives']} competing product set(s).")
            flags.extend(f"Step {i}: {note}" for note in step["cautions"])
        summary["comparison"] = reason
        summary["review"] = tuple(flags)


def _draw_routes(routes):
    panels = []
    for number, (summary, steps) in enumerate(routes, 1):
        body = [f"<p>{escape(summary['comparison'])}</p>"]
        for i, step in enumerate(steps, 1):
            structures = (*step["inputs"], step["forward_product"])
            mols = [Chem.MolFromSmiles(s) for s in structures]
            palette = [(0.55, 0.83, 1.0), (1.0, 0.75, 0.45)]
            colors = [{} for mol in mols]
            for idx, source in step["carbon_origins"].items():
                if source is None:
                    colors[-1][idx] = (0.8, 0.8, 0.8)
                else:
                    slot, atom = source
                    colors[slot][atom] = colors[-1][idx] = palette[slot]
            picture = Draw.MolsToGridImage(
                mols,
                highlightAtomLists=[list(c) for c in colors],
                highlightAtomColors=colors,
                highlightBondLists=[[] for mol in mols],
                legends=[f"Input {j + 1}" for j in range(len(structures) - 1)] + ["Forward product"],
                molsPerRow=len(structures),
                subImgSize=(225, 145),
                useSVG=True,
            )
            svg = getattr(picture, "data", picture)
            body.append(
                f"<p><b>{i}. {escape(step['reaction'])}</b> · {escape(step['conditions'])}<br>"
                + (f"Requires step(s) {', '.join(map(str, step['depends_on']))}. " if step["depends_on"] else "")
                + (f"Reserve portions for {step['uses']} uses. " if step["uses"] > 1 else "")
                + f"{escape(step['rationale'])} · {escape(step['check'])}</p>"
                + (f"<p>{escape(step['site_reason'])}</p>" if step.get("site_reason") else "")
                + (f"<p>Formed in the same outcome: {escape(' + '.join(step['coproducts']))}</p>"
                   if step.get("coproducts") else "")
                + (f"<p>Model: {escape(step['selectivity'])} · {step['alternatives']} competing product set(s).</p>"
                   if step["alternatives"] else "")
                + ("<details><summary>Other template outcomes</summary>"
                   + "".join(f"<p>{escape(' + '.join(group))}</p>" for group in step["other_products"])
                   + "</details>" if step["other_products"] else "")
                + "".join(f"<p><i>{escape(note)}</i></p>" for note in step["cautions"])
                + ("<p>Carbon sources: blue = input 1, orange = input 2, grey = template. "
                   f"New C–C connections between traced atoms: {len(step['new_cc_bonds'])}.</p>"
                   if step["carbon_origins"] else "")
                + svg[svg.index("<svg") :]
            )
        panels.append(
            f"<details {'open' if number == 1 else ''}><summary>Route {number} · "
            f"{summary['steps']} steps · {summary['missing_count']} missing · {summary['unresolved']} unresolved"
            + (" · extra final stereochemistry" if summary["target_variants"] else "")
            + "</summary>"
            + "".join(body)
            + "</details>"
        )
    if panels:
        display(HTML("".join(panels)))


# Optional local experiment. Keep retrieval state scoped to the caller;
# the offline default does not import or initialize a database or model.
_local_proposals = ContextVar("octk_local_proposals", default=None)


def plan_retrosynthesis(
    target,
    inventory=(),
    max_steps=3,
    max_nodes=50,
    top=5,
    *,
    strict_stereo=True,
    protection=True,
    stock_only=False,
    search="guided",
    forward_depth=1,
    carbon_stock=False,
    ai_assist=False,
    allow_target_variants=False,
    exclude=(),
    reagents=(),
    required_start=None,
    final_reaction=None,
    via=None,
    diverse_cuts=False,
    avoid_minor=False,
    prioritize_selectivity=False,
    route_priority="balanced",
    review_competition=False,
    first_match=False,
    show=True,
):
    """Compare forward-checked routes to a target. Give inventory as a list of SMILES.

    For C alkylation followed by enolate O capture, list each halide and
    each alkoxide portion separately, including repeats. In these routes,
    stock_slots uses zero-based inventory positions (None for an intermediate);
    carbon_portions pairs each carbon's stock position with its atom index
    in the canonical stock SMILES. Other templates generally check membership.

    Supply reagent_reference() profile names in reagents to require a matching
    prediction at every step. An empty list leaves profiles unrestricted.
    required_start must be an inventory structure consumed by the route.
    final_reaction fixes the last forward template. via requires an exact
    intermediate made and consumed, not a purchased input. diverse_cuts
    displays distinct final template/precursor combinations before repeats
    within each stereo and missing-material tier.

    first_match=True stops at the first complete exact route from inventory.
    It requires strict stereo without target variants and skips comparing routes.
    max_steps counts all branches together; max_nodes limits structures expanded.
    Use stock_only to require all structural inputs. Disable strict_stereo only to
    review unresolved proposals. Inspect skeletons and disconnections for first-step
    ideas; carbon graph similarity never counts as a stock match. Step route_origins
    trace carbons back through exact intermediates (zero-based forward_product
    atom indices, including for an explicitly allowed final stereo variant).
    search: 'guided' prioritizes stock, skeleton and local bonding matches, 'astar' uses a
    remaining-step lower bound, 'breadth' explores by steps. Experimental
    'learned' adds an offline stock-distance hint to guided search. 'hybrid'
    prioritizes mapped product bonds with a local graph model. 'bidirectional'
    matches ranked target cuts against stock-side attachment sites, requires
    exact stereo and a separate stock entry for each structural portion.
    Its mapped_edits describe the main product only, not balanced mechanisms.
    forward_depth (0–2)
    expands a bounded stock frontier within max_nodes. carbon_stock requires
    stock-only routes and a traced stock source for every final carbon.
    carbon_pruned counts partial routes skipped when this becomes impossible.
    ai_assist uses optional local AiZynthFinder proposals. Only exact forward
    replays enter search. ZINC entries are never added to your inventory.
    allow_target_variants permits extra stereochemistry only in the final
    product, preserving every specified configuration. These are not exact hits.
    For those steps target_stereoisomers lists the compatible final products.
    exclude lists forbidden template names. Excluding "alkene hydrogenation"
    also excludes the diimide route to the same net reduction.
    avoid_minor rejects steps where the
    model prefers another outcome; unranked candidates remain possible.
    prioritize_selectivity ranks fewer disfavored and competing steps ahead
    of length after stereo and inventory. review_competition replays the
    displayed routes and adds a competition table of modeled outcomes.
    route_priority orders discovered routes by balanced penalty, shortest
    length, minimal protection, traced stock carbons (stock carbon), or shortest
    dependency depth (convergent).
    """
    if route_priority not in ("balanced", "shortest", "minimal protection", "stock carbon", "convergent"):
        raise ValueError("Choose balanced, shortest, minimal protection, convergent or stock carbon for route_priority.")
    if route_priority == "stock carbon" and not inventory:
        raise ValueError("Supply inventory to prioritize stock carbon.")
    if not isinstance(inventory, (tuple, list, set)):
        raise ValueError("Supply inventory as a list of structures.")
    if not all(type(v) == bool for v in (strict_stereo, protection, stock_only, carbon_stock, ai_assist,
                                         allow_target_variants, avoid_minor, prioritize_selectivity,
                                          review_competition, diverse_cuts, first_match, show)):
        raise ValueError("Use True or False for planner switches.")
    if isinstance(exclude, str):
        exclude = [exclude]
    if not isinstance(exclude, (list, tuple, set)) or any(
            not isinstance(rx, str) or rx not in reaction_registry for rx in exclude):
        raise ValueError("Use exact reaction template names for exclude. See list_reactions().")
    excluded = set(exclude)
    # The broad transformation exclusion also covers transfer of the two
    # hydrogens by diimide. Excluding only diimide leaves catalytic H2 available.
    if "alkene hydrogenation" in excluded:
        excluded.add(_diimide537._REDUCE)
    if final_reaction is not None and (not isinstance(final_reaction, str)
                                       or final_reaction not in reaction_registry):
        raise ValueError("Use an exact template name for final_reaction.")
    if isinstance(reagents, str):
        reagents = [reagents]
    from ._route_reagents import _profiles, _restrict
    if not isinstance(reagents, (tuple, list)) or any(
            not isinstance(r, str) or r not in _profiles for r in reagents):
        raise ValueError("Choose exact reagent names from reagent_reference().")
    if reagents:
        allowed = {rx for r in reagents for rx in _profiles[r].templates}
        excluded.update(set(reaction_registry) - allowed)
    if not protection:
        excluded.update(rx for rx, data in reaction_registry.items() if data["category"] == "protection")
    if search not in ("guided", "astar", "breadth", "learned", "hybrid", "bidirectional"):
        raise ValueError("Choose guided, astar, breadth, learned, hybrid or bidirectional.")
    if search == "bidirectional":
        if not inventory or not strict_stereo or allow_target_variants:
            raise ValueError("Bidirectional search requires stock and strict stereo without target variants.")
        stock_only = True
    forward_depth = _syn_size(forward_depth, "forward_depth", 0)
    if forward_depth > 2:
        raise ValueError("Use 0, 1 or 2 forward levels.")
    if first_match and (not strict_stereo or allow_target_variants):
        raise ValueError("First match requires strict stereo without target variants.")
    if carbon_stock or first_match:
        stock_only = True
    max_steps = _syn_size(max_steps, "max_steps", 1)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    top = _syn_size(top, "top", 1)
    if max_steps > 20 or max_nodes > 500 or top > 30:
        raise ValueError("Use ≤20 steps, ≤500 nodes and ≤30 displayed routes.")
    root = _syn_key(molecule(target))
    portions = tuple(_syn_key(molecule(s)) for s in inventory)
    if isinstance(inventory, set):
        portions = tuple(sorted(portions))
    stock = set(portions)
    if first_match and not stock:
        raise ValueError("Supply inventory for a first match.")
    waypoint = None if via is None else _syn_key(molecule(via))
    if waypoint is not None and (waypoint in stock or waypoint == root):
        raise ValueError("Choose an intermediate distinct from the target and remove it from stock.")
    mandatory = None if required_start is None else _syn_key(molecule(required_start))
    if mandatory is not None and (mandatory not in stock or root in stock):
        raise ValueError("Include the required starting material in stock and remove the target from stock.")
    stock_elements = {a.GetSymbol() for s in stock for a in Chem.MolFromSmiles(s).GetAtoms()}
    issues = set()
    if search in ("hybrid", "bidirectional"):
        issues.add("Experimental graph model ranks mapped bond changes. Scores do not establish feasibility.")
    if search == "learned":
        if stock:
            issues.add("Experimental offline ranking uses synthetic path lengths, not yields or feasibility.")
        else:
            issues.add("No inventory for learned ranking; using guided order.")
    if waypoint:
        issues.add(f"Require synthesis and consumption of {waypoint} within the search budget.")
    if final_reaction:
        issues.add(f"Last forward operation restricted to {final_reaction}.")
    if reagents:
        issues.add("Required reagent profiles: " + "; ".join(reagents)
                   + ". Checks predicted product inclusion, not supplies for solvents or workup.")
    if mandatory:
        issues.add("Required starting material: " + mandatory)
    ai_review = pd.DataFrame()
    suggestions = {}
    if ai_assist and root not in stock:
        from ._retro_extras import _ai_routes, _audit_inventory
        from subprocess import TimeoutExpired

        try:
            ai_review = _audit_inventory(_ai_routes(root, 10), stock)
        except (OSError, ValueError, RuntimeError, TimeoutExpired) as exc:
            issues.add(f"AI assistance unavailable; used toolkit search alone. {exc}")
        for row in ai_review.itertuples():
            for rx in row.matching_templates:
                if rx in excluded:
                    continue
                suggestions.setdefault(row.product, set()).add((row.inputs, rx))
        if not ai_review.empty:
            issues.add("AI suggestions use ZINC. Only independently reproduced steps can enter the plan; inventory checks use your list.")
    expanded = set()
    # Reuse the root cuts in reverse search. The forward queue may use
    # them as priorities, never as edges or as additional stock.
    ketones = _ketone_index(stock)
    root_cuts = _retrosynthesis(root, return_details=True, ketone_index=ketones) if root not in stock else ()
    viable = [r["precursors"] for r in root_cuts if r["forward_status"] == "exact_match"
              and r["forward_reaction"] not in excluded
              and (not final_reaction or r["forward_reaction"] == final_reaction)]
    incoming, forward, limited = _forward_index(
        stock, 0 if root in stock else min(max_steps, forward_depth),
        min(24, max_nodes // 4), issues, excluded, _frontier_priority(root, mandatory, waypoint, viable),
    )
    # Both indexes suggest exact inputs. Only stock can terminate a branch.
    available_inputs = stock | incoming.keys()
    if incoming and max_steps > 1:
        added = _ketone_index(incoming.keys() - stock)
        for key, values in added.items():
            ketones.setdefault(key, []).extend(values)
        if root not in stock and added:
            root_cuts = _retrosynthesis(root, return_details=True, ketone_index=ketones)
    has_vinyl_ether = any("=" in s and "O" in s and Chem.MolFromSmiles(s).HasSubstructMatch(_VINYL_MASK)
                          for s in available_inputs)
    sulfonyl_chlorides = tuple(s for s in sorted(stock) if "S" in s and "Cl" in s
                               and Chem.MolFromSmiles(s).HasSubstructMatch(_SULFONYL_CHLORIDE))
    ammonia_sources = {}
    nitrile_sources = {}
    donors, reductions = _ester_sources(available_inputs, ammonia_sources=ammonia_sources,
                                        nitrile_sources=nitrile_sources, unmask=(
        max_steps >= 2 and "aryl methyl ether cleavage" not in excluded
        and Chem.MolFromSmiles(root).HasSubstructMatch(_PHENOL)))
    couplings = partial(_stock_couplings, nitrile_sources=nitrile_sources, handles=_stock_handles(
                            available_inputs, sulfonyl_chlorides if _O_SULFONYL not in excluded else ()),
                        donors=donors, reductions=reductions, available=available_inputs,
                        sulfonyl_chlorides=sulfonyl_chlorides)
    # The exact forward index stays unchanged: a more specific product can
    # satisfy the final request only, never an intermediate or a stock leaf.
    variant_edges = set()
    if allow_target_variants:
        requested = Chem.MolFromSmiles(root)
        for actual, edges in incoming.items():
            if actual == root:
                continue
            mol = Chem.MolFromSmiles(actual)
            if (mol.GetNumAtoms() == requested.GetNumAtoms()
                    and mol.GetNumBonds() == requested.GetNumBonds()
                    and mol.HasSubstructMatch(requested, useChirality=True)
                    and _stereo_check(actual, root) == "stereochemistry_unspecified"):
                variant_edges.update(edges)
    protected = {}
    masks = _mask_pairs(excluded)
    feeds = sorted(stock & forward)
    retained_masks = []
    if protection and max_steps >= 2:
        feed_mols = [Chem.MolFromSmiles(s) for s in feeds]
        retained_masks = [(mask, release) for mask, pattern, release in _STOCK_AMINE_MASKS
                          if release not in excluded and any(m.HasSubstructMatch(pattern) for m in feed_mols)]

    mask_anchors = {}
    for mask, pattern, release in _STOCK_AMINE_MASKS:
        if (mask, release) not in retained_masks:
            continue
        anchors = mask_anchors[mask] = []
        for feed in feed_mols:
            for match in feed.GetSubstructMatches(pattern):
                # Keep the mask plus two bonds of each arm on nitrogen.
                # Remote carbonyls or leaving groups may have changed.
                atoms = set(match)
                for bond in Chem.FindAtomEnvironmentOfRadiusN(feed, 2, match[0]):
                    edge = feed.GetBondWithIdx(bond)
                    atoms.update((edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()))
                # Use whole aromatic rings rather than broken aromatic fragments.
                if any(feed.GetAtomWithIdx(i).GetIsAromatic() for i in atoms):
                    anchors.append(feed)
                else:
                    anchors.append(Chem.MolFromSmiles(Chem.MolFragmentToSmiles(feed, sorted(atoms))))

    def amine_releases(goal):
        if not retained_masks or not Chem.MolFromSmiles(goal).HasSubstructMatch(_FREE_AMINE):
            return
        for mask, release in retained_masks:
            for masked in _products((goal,), f"{mask} amine protection"):
                # A masked stock molecule can have been modified more than
                # once. Preserve an intact protected substructure across
                # those steps without promoting it to an available input.
                if goal != root and masked not in available_inputs:
                    if max_steps < 4:
                        continue
                    candidate = Chem.MolFromSmiles(masked)
                    if not any(anchor and candidate.HasSubstructMatch(anchor, useChirality=True)
                               for anchor in mask_anchors[mask]):
                        continue
                step = _step((masked,), release, goal,
                             f"Remove the {mask} group to expose the free amine.")
                if step and step["check"] == "exact_match":
                    yield (step,)

    supported_joins = set()
    if max_steps >= 2:
        if stock_only and root not in stock:
            if not excluded.intersection({"Sonogashira coupling", "alkyne complete hydrogenation"}):
                for block in _aryl_alkyne_releases(root, stock, incoming, max_steps):
                    protected.setdefault(root, []).append(block)
                    supported_joins.add(block[0]["inputs"][0])
            if "O" in root and any("#" in s for s in stock):
                for block in _alkynyl_alcohols(root, stock, incoming, protection):
                    protected.setdefault(root, []).append(block)
            for block in _stock_displacements(feeds, root, max_steps):
                protected.setdefault(root, []).append(block)
        partners = [s for s in feeds if "[Mg]" in s]
        for s in feeds:
            if partners:
                for block in _ester_additions(s, partners, protection and max_steps >= 4, masks):
                    protected.setdefault(block[-1]["product"], []).append(block)
            if protection and max_steps >= 3:
                for block in _masked_ester_routes(s, masks):
                    protected.setdefault(block[-1]["product"], []).append(block)
    meet = None
    if search == "bidirectional" and root not in stock:
        from ._meet import _Meet
        meet = _Meet(stock, incoming, excluded, max_nodes * 4)
        if max_steps >= 3 and Chem.MolFromSmiles(root).HasSubstructMatch(Chem.MolFromSmarts("[CX4;H0][OH]")):
            # The normal ester branch only sees purchased partners. Include
            # prepared feeds as needs; the queue must still make each one.
            for ester, metal in meet.ester_pairs(available_inputs, feeds):
                for block in _ester_additions(ester, [metal], False, masks):
                    if block[-1]["product"] == root:
                        protected.setdefault(root, []).append(block)
    priority_key = _priority_function("hybrid" if meet else search, stock, incoming, max_steps=max_steps, excluded=excluded,
                                      supported_joins=supported_joins)
    fixed_donors = (not carbon_stock and "Grignard addition" not in excluded
                    and not any("[Mg]" in s for s in available_inputs))
    acetals = ()
    if protection and max_steps > 1:
        feed_mols = [Chem.MolFromSmiles(s) for s in feeds if s.count("O") >= 2]
        acetals = tuple(kind for kind, pattern in _OPEN_ACETALS
                        if any(m.HasSubstructMatch(pattern) for m in feed_mols))
    # Carry stock-derived leaving groups backwards without seeding new stock.
    # A stock acid and alcohol can also make a temporary ester. Recover
    # only arms of actual forward esterifications, never a free precursor.
    # With no forward layer there are no indexed feeds. Recover the
    # leaving arm directly from stock for reverse-only ester proposals.
    ester_feeds = set(feeds if forward_depth else stock)
    if protection and max_steps >= 3 and "ester hydrolysis" not in excluded:
        ester_feeds.update(s for s, edges in incoming.items()
                           if any(rx == "esterification" for _, rx in edges))
    ester_handles = _ester_handles(sorted(ester_feeds))
    acyl_handles = _phenolic_acyl_handles(feeds)
    alcohol_acyls = _phenolic_acyl_handles(feeds, alkyl=True) if incoming and max_steps >= 2 else ()
    propose = partial(_options, masks=masks if protection else None, issues=issues, stock=stock,
                      ester_goals=partial(_ester_precursors, handles=ester_handles, excluded=excluded,
                                          acyl=acyl_handles, alkyl=alcohol_acyls, prepared=incoming)
                      if ester_handles or acyl_handles or alcohol_acyls else None,
                      acetals=acetals, ammonia_sources=ammonia_sources,
                      couplings=couplings, prepared=incoming, fixed_donors=fixed_donors)
    esters = tuple(_malonate_esters(stock)) if max_steps >= 3 else ()
    if stock_only and protection and max_steps >= 4 and ester_handles and incoming:
        for block in _ester_aminations(root, stock, incoming, excluded):
            protected.setdefault(root, []).append(block)
    endings = set(_DITHIANE_CUTS) - excluded
    if (not protection or max_steps < 2 or "dithiane alkylation" in excluded
            or not any("S" in s or "=O" in s or "O=" in s for s in available_inputs)):
        endings.clear()

    def stocked_activations(blocks):
        """Offer an explicit activation before implicit etherification, retaining both."""
        ordinary = []
        for block in blocks:
            ordinary.append(block)
            if len(block) != 1:
                continue
            if block[0]["reaction"] in (*_cyclic_ethers._STEPS, *_sulfur481._STEPS):
                sulfonate, partner = block[0]["inputs"]
            elif block[0]["reaction"] in _transfer480._DISPLACEMENTS:
                partner, sulfonate = block[0]["inputs"]
            else:
                continue
            if partner not in stock or sulfonate in stock:
                continue
            for inputs, name in incoming.get(sulfonate, ()):
                if name == _O_SULFONYL and set(inputs) <= stock:
                    activation = _step(inputs, name, sulfonate, "Use the stocked sulfonyl chloride before displacement.")
                    if activation and activation["check"] == "exact_match":
                        yield activation, block[0].copy()
        yield from ordinary

    @lru_cache(None)
    def options(s):
        nonlocal limited
        if len(expanded) + len(forward) >= max_nodes:
            limited = True
            return ()
        expanded.add(s)
        proposals = {}
        hints = suggestions.get(s, set())
        edges = (*sorted(hints), *incoming.get(s, ()))
        provider = _local_proposals.get()
        if provider is not None:
            # These are tentative edges only. In particular they do not
            # populate `incoming` (the stock-side reachability index).
            extra = provider(s, stock, incoming.keys())
            edges = tuple(dict.fromkeys((*edges, *extra)))
        if s == root:
            edges += tuple(sorted(variant_edges))
        cuts = root_cuts if s == root else _retrosynthesis(s, return_details=True, ketone_index=ketones)
        direct = propose(s, cuts, edges)
        if meet:
            direct = concatenate(direct, meet.verified(s, edges, final_reaction if s == root else None,
                                                       _step, max_steps))
        if s == root and _enol_ether._NAME not in excluded and "O" in s and "=" in s:
            direct = concatenate(direct, _enol_ether._stock_steps(s, stock, _step))
            if max_steps >= 2 and _enol_ether._CARBON not in excluded and final_reaction in (None, _enol_ether._NAME):
                direct = concatenate(direct, _enol_ether._prepared_steps(s, portions, _step))
        if s == root and sulfonyl_chlorides and max_steps >= 2 and first_match and stock_only:
            direct = stocked_activations(direct)
        for block in concatenate(direct,
                                 amine_releases(s),
                                 protected.get(s, ()),
                                 _malonate_options(s, esters) if esters else (),
                                 _dithiane_options(s, endings, stock, incoming, issues) if endings else ()):
            if s == root and final_reaction and block[-1]["reaction"] != final_reaction:
                continue
            if any(step["reaction"] in excluded for step in block):
                continue
            # A bare net template from a forward index or proposal provider
            # cannot establish that the salt and ordered activation were present.
            if any(step["reaction"] == _enol_ether._NAME and not step.get("enolate_paths") for step in block):
                continue
            if reagents:
                block = tuple(_restrict(step, reagents) for step in block)
                if None in block:
                    continue
            if avoid_minor and any(step["selectivity"] in ("minor", "alternative") for step in block):
                issues.add("Excluded steps for which the model favors another outcome.")
                continue
            if (block[-1]["reaction"] == "TMS deprotection" and stock_only
                    and "Si" not in stock_elements and not hints):
                continue
            if stock_only and block[-1]["reaction"] == _VINYL_ETHER and not has_vinyl_ether and not hints:
                continue
            if (stock_only and block[-1]["reaction"] in ("Cbz alcohol deprotection", "Fmoc alcohol deprotection",
                                                         _THP_RELEASE, _transfer480._THP, _aminoalcohol480._RELEASE)
                    and block[-1]["inputs"][0] not in stock and block[-1]["inputs"][0] not in incoming
                    and not hints):
                # Avoid adding unsupported masks to every alcohol.
                continue
            if not protection and any("protection" in step["reaction"] or step["reaction"] in (
                    _amines494._MIXED,
                    _aminoalcohol480._RELEASE, *_carbamate487._STEPS)
                                      for step in block):
                continue
            for step in block:
                if (allow_target_variants and step["product"] == root
                        and step["stereo_scope"] == "additional product stereo"):
                    step["check"] = "target_variant"
                pair = (tuple(sorted(step["inputs"])), step["reaction"])
                step["ai_supported"] = pair in suggestions.get(step["product"], ()) and step["check"] == "exact_match"
                if step["ai_supported"]:
                    step["rationale"] = "AI proposed these inputs; the toolkit reproduced the product exactly."
            key = tuple((step["reaction"], step["inputs"], step["product"]) for step in block)
            proposals[key] = block
        # The legacy Suzuki rule also accepts pinacol esters. Prefer the
        # specific template for identical inputs and products, once filtered.
        for key in tuple(proposals):
            if len(key) == 1 and key[0][0] in _donor_roles461._FORMYL:
                # The generic ester cut lists the formate first. Compare
                # every mapped product atom in the same input order.
                _, inputs, product = key[0]
                generic = (("ester aminolysis", inputs[::-1], product),)
                specific = proposals[key][0]
                if generic in proposals and specific["check"] == "exact_match":
                    other = proposals[generic][0]
                    maps = tuple(tuple((1 - ref[0], ref[1]) if ref else None for ref in mapping)
                                 for mapping in other["atom_origin_options"])
                    # Prefer the balanced transfer that also reports the
                    # released alcohol, omitted by generic aminolysis.
                    if (maps and maps == specific["atom_origin_options"]
                            and specific["forward_product"] == other["forward_product"]
                            and specific["other_products"] == other["other_products"]
                            and specific["coproducts"] and not other["coproducts"]):
                        del proposals[generic]
            if len(key) == 1 and key[0][0] in _capture501._REDUCTIONS:
                # Retain the established route for identical net reductions.
                # Reagent filters and substrate compatibility were applied above.
                _, inputs, product = key[0]
                default = proposals.get((("LiAlH4 nitrile reduction", inputs, product),))
                if default and default[0]["check"] == "exact_match" and all(
                        default[0][field] == proposals[key][0][field] for field in
                        ("forward_product", "coproducts", "other_products", "carbon_origins",
                         "atom_origin_options")):
                    del proposals[key]
                    continue
            if len(key) == 1 and key[0][0] == "aryl pinacol boronate Suzuki coupling":
                _, inputs, product = key[0]
                proposals.pop((("Suzuki coupling", inputs, product),), None)
            if len(key) == 1 and key[0][0] == _phenoxy488._CAPTURE:
                # The specific capture retains the leaving chlorine as
                # formal HCl. Generic aminolysis takes the donor first.
                _, inputs, product = key[0]
                proposals.pop((("acid chloride aminolysis", inputs[::-1], product),), None)
            # Prefer a stocked, explicitly traced partner after applying filters.
            if len(key) == 1 and (key[0][0] in _IMPLICIT_PARTNER or key[0][0] == _O_SULFONYL):
                reaction, (substrate, partner), product = key[0]
                if partner in stock:
                    implicit = (("alcohol mesylation", "alcohol tosylation") if reaction == _O_SULFONYL
                                else (_IMPLICIT_PARTNER[reaction],))
                    for name in implicit:
                        proposals.pop(((name, (substrate,), product),), None)
                    if reaction == _donors481._ALPHA:
                        proposals.pop((("radical bromination", (substrate,), product),), None)
        # Prefer coupling an already protected amino acid over activating
        # the free amino acid and installing Boc on the finished amide.
        # Only break ties when both proposals survived the user's filters.
        if any(key[-1][0] == _BOC_TRANSFER for key in proposals):
            def protected_coupling(block):
                step = block[-1]
                if step["reaction"] != "amide formation":
                    return False
                acid, amine = step["inputs"]
                return amine in stock and any(
                    rx == _BOC_TRANSFER and all(x in stock for x in inputs)
                    for inputs, rx in incoming.get(acid, ()))

            proposals = dict(sorted(proposals.items(), key=lambda pair: not protected_coupling(pair[1])))
        if meet:
            return meet.order(proposals.values())
        if search == "hybrid":
            from ._bond_ranker import _bonus
            return tuple(sorted(proposals.values(), key=lambda block: -_bonus(block[-1])))
        return tuple(proposals.values())

    # Each state contains every required leaf, including both halves of a coupling.
    # Expand shared intermediates once. Reversing the recorded order gives a
    # topological synthesis sequence; do not reintroduce a downstream product.
    serial = count()
    queue = [((), next(serial), frozenset([root]), ())]
    seen = set()
    routes = []
    discarded = 0
    extra_stereo = set()
    excluded_carbon = 0
    carbon_pruned = 0
    largest_feed = max((_skeleton(s)[1] for s in stock), default=0) if carbon_stock else 0
    while queue:
        _, _, leaves, backward = heappop(queue)
        if len(backward) >= max_steps:
            continue
        made = {s["product"] for s in backward}
        for goal in sorted(leaves - stock):
            for block in options(goal):
                if len(backward) + len(block) > max_steps:
                    continue
                # A methylene cut does not identify a sacrificial CH2OH.
                # Follow this carbon replacement only with a supplied or
                # forward-prepared diol, or an explicitly requested waypoint.
                if (stock_only and block[-1]["reaction"] == _diol509._CLEAVE
                        and any(s["reaction"] == "Wittig methylenation" and goal in s["inputs"]
                                for s in backward)
                        and block[-1]["inputs"][0] not in available_inputs
                        and block[-1]["inputs"][0] != waypoint):
                    continue
                if strict_stereo and any(s["check"] not in ("exact_match", "target_variant") for s in block):
                    discarded += 1
                    if goal == root and block[-1]["stereo_scope"] == "additional product stereo":
                        extra_stereo.add((block[-1]["reaction"], block[-1]["forward_product"]))
                    continue
                products = {s["product"] for s in block}
                required = {x for s in block for x in s["inputs"]} - products
                if made & (required | products) or (products - {goal}) & leaves:
                    continue
                available = set(required)
                for step in block:
                    if not set(step["inputs"]) <= available:
                        break
                    available.add(step["product"])
                if len(products) != len(block) or not required or goal not in available:
                    continue
                next_leaves = (leaves - {goal}) | required
                chain = backward + block[::-1]
                if block[-1]["reaction"] in (_aminomethyl458._FORM, _CN_ACTIVATION, _furan533._METALATE,
                                              "tethered amine displacement",
                                              _EXPLICIT_DIAZO, "aniline diazotization"):
                    # Prepare reactive partners just before capture when
                    # possible. Never move a preparation past another use.
                    consumer = next((i for i in reversed(range(len(backward)))
                                     if block[-1]["product"] in backward[i]["inputs"]), None)
                    if consumer is not None and backward[consumer]["reaction"] in (
                            _aminomethyl458._CAPTURE, _condensations468._MANNICH, _assembly470._MANNICH,
                            _assembly470._AZO, _CN_ALKYL, _CN_ARYL, _CN_SULFONATE, _FLUORIDE_CN,
                            _nitrile493._ION, _AZIRIDINIUM_OPEN, _furan533._BENZYL):
                        chain = backward[:consumer+1] + block[::-1] + backward[consumer+1:]
                if any(step["reaction"] == _nitrile467._ADDITION and
                       (i == 0 or chain[i-1]["reaction"] != _nitrile467._CAPTURE
                        or step["product"] not in chain[i-1]["inputs"])
                       for i, step in enumerate(chain)):
                    # This transient addition is not a route to an isolable
                    # amino alcohol. Keep the two in situ events adjacent.
                    continue
                missing = next_leaves - stock
                # The catalog consumes organotin and organozinc partners but
                # cannot introduce those elements from metal-free stock.
                if stock_only and any(
                    metal not in stock_elements and f"[{metal}" in item
                    for metal in ("Sn", "Zn") for item in missing
                ):
                    continue
                if stock_only and len(chain) + len(missing) > max_steps:
                    continue
                signature = tuple(sorted((s["product"], s["reaction"], s["inputs"]) for s in chain))
                if signature in seen:
                    continue
                if carbon_stock and missing:
                    # Follow only atoms that survive to the target. A temporary
                    # protecting group can introduce carbons and lose them again.
                    if not _can_trace(chain, missing, largest_feed, max_steps):
                        carbon_pruned += 1
                        continue
                seen.add(signature)
                if missing and len(chain) < max_steps:
                    heappush(queue, (priority_key(chain, missing), next(serial), next_leaves, chain))
                # Keep searching for a way to prepare the activated donor,
                # but don't add unrequested acid chlorides to the shopping
                # list for alcohol acylation. The alcohol is input zero.
                if missing and not stock_only and not final_reaction and any(
                        step["reaction"] == "alcohol acylation with acid chloride"
                        and step["inputs"][1] in missing for step in chain):
                    continue
                if ((not missing or not stock_only) and (not mandatory or mandatory in next_leaves)
                        and (not waypoint or (any(s["product"] == waypoint and s["check"] == "exact_match"
                                                  for s in chain)
                                              and any(waypoint in s["inputs"] for s in chain)))):
                    if meet:
                        from ._meet import _allocate
                        allocation = _allocate(chain[::-1], portions)
                        if allocation is None:
                            issues.add("Withheld a route without enough separate stock portions for all preparations.")
                            continue
                    origins = list(_trace_route(chain[::-1]))[-1]["route_origins"]
                    traced = sum(1 for ref in origins.values()
                                 if ref and ref[0] == "starting material" and ref[1] in stock)
                    outside = _skeleton(root)[1] - traced
                    if carbon_stock and (outside or (meet and len(allocation[-1][0][1]) != traced)):
                        excluded_carbon += 1
                        continue
                    unresolved = sum(s["check"] == "stereochemistry_unspecified" for s in chain)
                    minor = sum(s["selectivity"] in ("minor", "alternative") for s in chain)
                    competing = sum(s["alternatives"] > 0 for s in chain)
                    summary = dict(
                        starting_materials=tuple(sorted(next_leaves)),
                        missing=tuple(sorted(missing)),
                        missing_count=len(missing),
                        steps=len(chain),
                        unresolved=unresolved,
                        target_variants=sum(s["check"] == "target_variant" for s in chain),
                        minor_steps=minor,
                        competing_steps=competing,
                        stock_carbons=traced,
                        outside_stock=outside,
                        mask_steps=sum("protection" in s["reaction"] for s in chain),
                        caution_count=sum(len(s["cautions"]) for s in chain),
                        ai_supported_steps=sum(bool(s.get("ai_supported")) for s in chain),
                        penalty=sum(map(_cost, chain)),
                    )
                    routes.append((summary, chain[::-1]))
                    if first_match:
                        break
                if len(seen) >= max_nodes * 20:
                    limited = True
                    break
            if (first_match and routes) or len(seen) >= max_nodes * 20:
                break
        if (first_match and routes) or len(seen) >= max_nodes * 20:
            break
    priority = (
        ("unresolved", "missing_count", "penalty", "steps")
        if stock
        else ("unresolved", "penalty", "steps", "missing_count")
    )
    priority = ("unresolved", "target_variants", *priority[1:], "caution_count")
    if prioritize_selectivity:
        index = priority.index("penalty")
        priority = (*priority[:index], "minor_steps", "competing_steps", *priority[index:])
    if route_priority == "convergent" or (route_priority == "balanced" and not first_match):
        for summary, chain in routes:
            summary["longest_branch"] = _branch_depth(chain)
    if route_priority == "balanced":
        # Prefer independent preparations over a longer linear sequence
        # only after the ordinary scores and caution counts tie.
        if not first_match:
            priority = (*priority, "longest_branch")
    else:
        criterion = {"shortest": "steps", "minimal protection": "mask_steps",
                     "stock carbon": "outside_stock", "convergent": "longest_branch"}[route_priority]
        index = priority.index("penalty")
        priority = tuple(dict.fromkeys((*priority[:index], criterion, *priority[index:])))
    routes = _without_stereo_detours(routes)
    routes.sort(key=lambda pair: tuple(pair[0][k] for k in priority))
    if diverse_cuts and not first_match:
        counts = Counter()
        decorated = []
        for summary, chain in routes:
            tier = (summary["unresolved"], summary["target_variants"], summary["missing_count"] if stock else 0)
            cut = tier, chain[-1]["reaction"], chain[-1]["inputs"]
            decorated.append((tier, counts[cut], (summary, chain)))
            counts[cut] += 1
        routes = [pair for _, _, pair in sorted(decorated, key=lambda item: item[:2])]
        issues.add("Diversified display: one route per final template and precursor tuple before repeats "
                   "within each stereo and inventory tier. Original penalties are retained.")
    # Cached proposal steps can be shared across routes, but step numbers
    # and dependencies are local to a single forward ordering.
    selected = [(summary, tuple(step.copy() for step in chain)) for summary, chain in routes[:top]]
    _explain_routes(selected, priority)
    for _, chain in selected:
        if meet:
            from ._transformations import _step_edit
            for step, batches in zip(chain, _allocate(chain, portions), strict=True):
                slots, trace = batches[0]
                step.update(input_portions=slots, traced_portions=trace, portion_batches=batches,
                            stock_inventory=portions, mapped_edits=_step_edit(step))
        for step in chain:
            step["target_stereoisomers"] = (
                _final_stereoisomers(step) if step["check"] == "target_variant" else ()
            )
    if show:
        _draw_routes(selected)
    if discarded:
        issues.add("Strict stereo excluded proposals with unspecified configurations.")
    if extra_stereo:
        examples = "; ".join(f"{rx}: {s}" for rx, s in sorted(extra_stereo)[:3])
        issues.add("Some final steps add stereochemistry absent from the target. "
                   "These are step proposals, not verified routes. Review with Allow extra final stereo "
                   f"(allow_target_variants=True) or specify the intended target. Examples: {examples}")
    if any(summary["target_variants"] for summary, _ in selected):
        issues.add("Target variants specify additional stereochemistry. Inspect forward_product; these are not exact matches.")
    if excluded_carbon:
        issues.add(f"Excluded {excluded_carbon} routes with untraced or reagent-supplied target carbon.")
    if carbon_pruned:
        issues.add(f"Skipped {carbon_pruned} partial routes that cannot trace all target carbons "
                   "to stock within the remaining steps.")
    if any(summary["unresolved"] for summary, _ in selected):
        issues.add("Unresolved steps are conditional: later steps assume the required configuration can be obtained. Compare product and forward_product.")
    if meet:
        limited = limited or meet.limited
        issues.add(f"Target-cut replay: {meet.matched} exact mapped joins in {meet.attempted} extra proposals.")
        if meet.ester_trials:
            issues.add(f"Prepared ester and Grignard pairs checked: {meet.ester_trials}.")
        if meet.limited:
            issues.add("Attachment-site or extra proposal limit reached; alternatives may be incomplete.")
    limited = limited or _DITHIANE_CAP in issues
    if limited:
        issues.add("Search budget reached; increase max_nodes to explore more alternatives.")
    issues.add(
        ("One entry per structural portion; named reagents and yields are not inventory checks."
         if search == "bidirectional" else
         "Inventory covers structural inputs, not reagents, quantities or availability. A forward match is not a yield or proof of selectivity.")
    )
    issues.add(
        "First exact stock match requested; alternative routes are not compared."
        if first_match else
        "Rank by unresolved steps, then exact targets before variants, then missing materials if inventory supplied, "
        + ("then fewer disfavored steps and fewer steps with modeled alternatives, " if prioritize_selectivity else "")
        + {"balanced": "", "shortest": "then fewest steps, ",
           "minimal protection": "then fewest protection and removal steps, ",
           "convergent": "then fewest sequential stages, ",
           "stock carbon": "then most target carbons traced to inventory, "}[route_priority]
        + "then penalty = steps + 4 per minor step + 1 per step with alternatives. Fewer cautions break otherwise equal ties."
        + (" If still tied, prefer fewer sequential stages." if route_priority == "balanced" else "")
    )
    result = dict(
        target=root,
        ai_review=ai_review,
        skeletons=_compare(root, stock),
        disconnections=_cuts(options(root), stock) if root in expanded else pd.DataFrame(),
        status="already in stock"
        if root in stock
        else "no route within limits"
        if not routes
        else "review stereo"
        if selected[0][0]["unresolved"]
        else "materials needed"
        if selected[0][0]["missing_count"]
        else "target variant"
        if selected[0][0]["target_variants"]
        else "stock matched",
        expanded=len(expanded) + len(forward),
        first_match=first_match,
        search=search,
        route_priority=route_priority,
        forward_expanded=len(forward),
        reverse_expanded=len(expanded),
        carbon_pruned=carbon_pruned,
        meetings=len(expanded.intersection(incoming)),
        limited=limited,
        found=len(routes),
        routes=pd.DataFrame([dict(route=i, **summary) for i, (summary, _) in enumerate(selected, 1)]),
        steps=pd.DataFrame(
            [
                dict(route=i, step=j, **s)
                for i, (_, chain) in enumerate(selected, 1)
                for j, s in enumerate(_trace_route(chain), 1)
            ]
        ),
        notes=sorted(issues),
    )
    # The C and O stages have different provenance fields. Keep missing
    # entries JSON-compatible even when both stages share the same table.
    if "stock_slots" in result["steps"]:
        for field in ("activation_maps", "ether_oxygen_origins", "ether_oxygen_stock",
                      "stock_slots", "carbon_portions", "enolate_paths", "portion_inventory"):
            column = result["steps"][field]
            result["steps"][field] = column.where(column.notna(), None)
    if review_competition:
        from ._route_competition import _competition
        result["competition"] = _competition(result["steps"])
    return result
