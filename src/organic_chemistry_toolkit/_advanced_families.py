"""Protecting groups, heterocycle formation and donor-aware couplings."""

from . import _acyl_partners, _alcohol_donors, _azine_routes, _ester_release, _explicit_transfers
from . import _couplings445, _hydrolysis445
from . import _carboxylate449, _nhs_activation
from . import _anhydride_opening, _iodide_exchange
from . import _acyl_transfer452, _paired_redox, _phenol_arylation
from . import _aryl_thiol453, _aromatic_n453
from . import _aryl_sulfur505
from . import _partners506
from . import _phenol507
from . import _indole507
from . import _acrylate508
from . import _vinyl508
from . import _pyrimidinone508
from . import _azole509
from . import _annulation509
from . import _diol509
from . import _partners510
from . import _partners511
from . import _partners512
from . import _diol513
from . import _methyl513
from . import _carbonyl514
from . import _amic514
from . import _arene515
from . import _heterohalogen515
from . import _capture516
from . import _oxygen517
from . import _ethers518
from . import _hydroxy_acid523
from . import _dealkylation524
from . import _malonyl526
from . import _sulfonylurea529
from . import _aryl531
from . import _furan533
from . import _chalcone535
from . import _pyridone536
from . import _diimide537
from . import _thiolate454, _heteroaryl454
from . import _ordered_transfer455
from . import _sulfinimine456
from . import _mannich456
from . import _phosphoramidate457
from . import _aminomethyl458
from . import _anhydride459
from . import _donor_roles461
from . import _transfer466
from . import _ring466
from . import _nitrile467
from . import _closures467
from . import _heterocycles468, _partners468, _condensations468
from . import _nitrogen469, _snar469, _aromatic469
from . import _assembly470, _closures474
from . import _pyrazoles479, _substitution479, _benzylic479, _donors479
from . import _thiourea480, _aminoalcohol480, _transfer480
from . import _azine481, _sulfur481, _donors481
from . import _oxadiazolone487, _sulfonyl487, _carbamate487, _azole487
from . import _diesters488, _cyclic488, _phenoxy488
from . import _peracid489, _isoxazoline489, _sulfonyl489, _sulfonyl491
from . import _nitrile493, _amines494, _fluoride495, _formyl496, _aryl500, _capture501
from . import _protection501, _hetero501
from . import _hydrazine503
from . import _nitrogen504, _auxiliary504
from . import _capture503, _release502, _haloamide502, _secondary502, _dihalide502, _lactam502, _halogen502
from . import _acyl_discovery, _annulations, _azole_substitution, _diol_masks, _paired_condensation, _site_closures
from . import _amidoxime, _amidoxime_anhydrides, _imide_transfer, _primary_transfer
from . import _pyrrole_benzylation, _reduction_extent, _thiocarbonyl
from . import _cyclic_ethers, _fused_lactam, _pyridone_transfer, _stock_condensations, _triazole_transfer
from . import _dichloride_annulation, _fischer_indole, _nitrogen_donors, _pyrrole_acylation, _urea_arylation
from . import _aldoxime_ethers, _epoxide_transfer, _fluoroacyl, _formyl_transfer
from . import _allyl_phenols, _aminouracil, _benzylic_ketone, _gould_jacobs
from . import _nitrogen_assembly, _oxalate_routes, _quinazoline, _sulfur_donors
from . import _partner_capture, _stock_extensions

_THIAZOLE = "Hantzsch 2-aminothiazole formation"
_THIOAMIDE = "Hantzsch thiazole formation with a thioamide"
_HANTZSCH = (_THIAZOLE, _THIOAMIDE)
_KETONE_ACYL = "methyl ketone enolate acylation with an ester"
_DIKETONE_RING = "pyrazole formation from a 1,3-diketone"
_C4_RING = "C4-substituted pyrazole formation from a 1,3-diketone"
_ALKYNE_RELEASE = "terminal alkyne retro-Favorskii deprotection"
_DINITRILE_RING = "aminopyrazole formation from an alkoxymethylenemalononitrile"
_KETONITRILE_RING = "5-aminopyrazole formation from a beta-ketonitrile and an arylhydrazine"
_PYRAZOLE_CLOSURES = (_DIKETONE_RING, _DINITRILE_RING, _C4_RING, _KETONITRILE_RING)
_BIS_HALIDE = "isoindoline formation by double benzylic substitution"
_PHTHALIC = "phthalic anhydride cyclodehydration"
_FORMAMIDE_IMIDE = "phthalimide formation with formamide"
_IMIDE_REDUCTION = "phthalimide reduction to isoindoline"
_ISOINDOLINE_STEPS = (_BIS_HALIDE, _PHTHALIC, _FORMAMIDE_IMIDE, _IMIDE_REDUCTION)
_PYRIMIDINE = "hydroxypyrimidine formation with an amidine"
_C5_IODINATION = "4-hydroxypyrimidine C5 iodination with iodine"
_THIO_KETONE = "thiophene annulation of an arylthio ketone"
_NBS_RING = "thiophene ring bromination with NBS"
_CHLOROSULFONATION = "thiophene chlorosulfonation with chlorosulfonic acid"
_PROPIOLATE = "zinc-mediated methyl propiolate addition to an aldehyde"
_BENZOXAZOLE = "benzoxazole formation from a carboxylic acid and ortho-aminophenol"
_RING_DONORS = (_PYRIMIDINE, _C5_IODINATION, _THIO_KETONE, _NBS_RING)
_LACTAM = "lactam N-alkylation"
_CN_ACTIVATION = "HCN deprotonation"
_SCN_ACTIVATION = "thiocyanic acid deprotonation"
_BENZOTHIAZOLE = "oxidative aminobenzothiazole formation with thiocyanate"
_SCN_STEPS = (_SCN_ACTIVATION, _BENZOTHIAZOLE)
_ARYL_THIOETHER = "arenethiol alkylation with a primary halide"
_ALKYL_THIOETHER = "alkanethiol alkylation with a primary halide"
_AMINE_ANHYDRIDE = "amine acylation with an anhydride"
_ALCOHOL_SOCL2 = "primary alcohol chlorination with thionyl chloride"
_EXPLICIT_PARTNERS = (_ALKYL_THIOETHER, _AMINE_ANHYDRIDE, _ALCOHOL_SOCL2)
_BENZOTHIOPHENE = "benzothiophene cyclization of an arylthio acetal"
_NBS_METHYL = "benzylic methyl bromination with NBS"
_THIOETHER_STEPS = (_ARYL_THIOETHER, _BENZOTHIOPHENE)
_URACIL_ALKYL = "uracil ring N-alkylation"
_C5_NITROSO = "6-aminouracil C5 nitrosation"
_NITROSO_REDUCTION = "5-nitroso-6-aminouracil reduction"
_URACIL_STEPS = (_URACIL_ALKYL, _C5_NITROSO, _NITROSO_REDUCTION)
_CN_ALKYL = "alkyl halide cyanation with cyanide ion"
_CN_ARYL = "aryl halide cyanation with cyanide ion"
_CN_SULFONATE = "alkyl sulfonate cyanation with cyanide ion"
_CN_COUPLINGS = (_CN_ALKYL, _CN_ARYL, _CN_SULFONATE, _explicit_transfers._FLUORIDE_CN)
_DISCOVERY_STEPS = (*_alcohol_donors._STEPS, *_explicit_transfers._STEPS, *_azine_routes._STEPS,
                    *_couplings445._STEPS, *_hydrolysis445._STEPS,
                    *_carboxylate449._STEPS, *_nhs_activation._STEPS,
                    *_anhydride_opening._STEPS, *_iodide_exchange._STEPS,
                    *_acyl_transfer452._STEPS,
                    *_paired_redox._STEPS,
                    *_phenol_arylation._STEPS,
                    *_aryl_thiol453._STEPS,
                    *_aryl_sulfur505._STEPS,
                    *_partners506._STEPS,
                    *_phenol507._STEPS,
                    *_indole507._STEPS,
                    *_acrylate508._STEPS,
                    *_vinyl508._STEPS,
                    *_pyrimidinone508._STEPS,
                    *_azole509._STEPS,
                    *_annulation509._STEPS,
                    *_diol509._STEPS,
                    *_partners510._STEPS,
                    *_partners511._STEPS,
                    *_partners512._STEPS,
                    *_diol513._STEPS,
                    *_methyl513._STEPS,
                    *_carbonyl514._STEPS,
                    *_amic514._STEPS,
                    *_arene515._STEPS,
                    *_heterohalogen515._STEPS,
                    *_capture516._STEPS,
                    *_oxygen517._STEPS,
                    *_ethers518._STEPS,
                    *_hydroxy_acid523._STEPS,
                    *_dealkylation524._STEPS,
                    *_malonyl526._STEPS,
                    *_sulfonylurea529._STEPS,
                    *_aryl531._STEPS,
                    *_furan533._STEPS,
                    _chalcone535._CONDENSE,
                    *_pyridone536._STEPS,
                    _diimide537._REDUCE,
                    *_aromatic_n453._STEPS,
                    *_thiolate454._STEPS,
                    *_heteroaryl454._STEPS,
                    *_ordered_transfer455._STEPS,
                    *_sulfinimine456._STEPS,
                    *_mannich456._STEPS,
                    *_phosphoramidate457._STEPS,
                    *_aminomethyl458._STEPS,
                    *_anhydride459._STEPS,
                    *_donor_roles461._STEPS,
                    *_transfer466._STEPS,
                    *_ring466._STEPS,
                    *_nitrile467._STEPS,
                    *_closures467._STEPS,
                    *_heterocycles468._STEPS, *_partners468._STEPS, *_condensations468._STEPS,
                    *_nitrogen469._STEPS, *_snar469._STEPS, *_aromatic469._STEPS,
                    *_assembly470._STEPS, *_closures474._STEPS,
                    *_pyrazoles479._STEPS, *_substitution479._STEPS, *_benzylic479._STEPS, *_donors479._STEPS,
                    *_thiourea480._STEPS, *_aminoalcohol480._STEPS, *_transfer480._STEPS,
                    *_azine481._STEPS, *_sulfur481._STEPS, *_donors481._STEPS,
                    *_oxadiazolone487._STEPS, *_sulfonyl487._STEPS, *_carbamate487._STEPS, *_azole487._STEPS,
                    *_diesters488._STEPS, *_cyclic488._STEPS, *_phenoxy488._STEPS,
                    *_peracid489._STEPS, *_isoxazoline489._STEPS, _isoxazoline489._ENONE, *_sulfonyl489._STEPS,
                    *_sulfonyl491._STEPS, *_nitrile493._STEPS, *_amines494._STEPS,
                    *_fluoride495._STEPS, *_formyl496._STEPS, *_aryl500._STEPS, *_capture501._STEPS,
                    *_protection501._STEPS, *_hetero501._STEPS, *_capture503._STEPS, *_release502._STEPS,
                    *_hydrazine503._STEPS,
                    *_nitrogen504._STEPS,
                    *_auxiliary504._STEPS,
                    *_haloamide502._STEPS, *_secondary502._STEPS, *_lactam502._STEPS,
                    *_dihalide502._STEPS, *_halogen502._STEPS,
                    *_acyl_partners._STEPS, *_annulations._STEPS, *_diol_masks._STEPS,
                    *_site_closures._STEPS, *_paired_condensation._STEPS,
                    *_amidoxime._STEPS, *_amidoxime._ESTERS, *_amidoxime_anhydrides._STEPS,
                    *_reduction_extent._STEPS, *_thiocarbonyl._STEPS,
                    *_azole_substitution._STEPS, _acyl_discovery._AMMONOLYSIS, *_ester_release._MEDIA,
                    *_pyrrole_benzylation._STEPS, *_primary_transfer._STEPS, *_imide_transfer._STEPS,
                    *_stock_condensations._STEPS, *_pyridone_transfer._STEPS, *_pyridone_transfer._FOUR,
                    *_cyclic_ethers._STEPS,
                    *_fused_lactam._STEPS, *_triazole_transfer._STEPS, *_nitrogen_donors._STEPS,
                    *_pyrrole_acylation._STEPS, *_fischer_indole._STEPS, *_urea_arylation._STEPS,
                    *_dichloride_annulation._STEPS, *_formyl_transfer._STEPS, *_epoxide_transfer._STEPS,
                    *_aldoxime_ethers._STEPS, *_fluoroacyl._STEPS, *_sulfur_donors._STEPS,
                    *_nitrogen_assembly._STEPS, *_oxalate_routes._STEPS, _benzylic_ketone._OXIDATION,
                    *_quinazoline._STEPS, *_aminouracil._STEPS, _CHLOROSULFONATION, *_allyl_phenols._STEPS,
                    *_gould_jacobs._STEPS, _PROPIOLATE, _BENZOXAZOLE, *_stock_extensions._STEPS,
                    *_partner_capture._STEPS)
_O_SULFONYL = "alcohol activation with sulfonyl chloride"
_SULFAMOYL = "O-sulfamoylation with sulfamoyl chloride"
_SULFAMATE_TRANSFER = "alcohol sulfamoylation with an activated aryl sulfamate"
_DMP_MASK = "2,5-dimethylpyrrole amine protection"
_DMP_RELEASE = "2,5-dimethylpyrrole amine deprotection"
_PYRAZOLE_CHLORINATION = "aminopyrazole C4 chlorination with sulfuryl chloride"
_SULFAMATE_STEPS = (_SULFAMOYL, _SULFAMATE_TRANSFER)
_DMP_STEPS = (_DMP_MASK, _DMP_RELEASE)
_VINYL_ETHER = "vinyl ether hydrolysis"
_OXADIAZOLE = "1,3,4-oxadiazole cyclodehydration"
_NBZ = "N-benzyl amine deprotection"
_NBZ2 = "N,N-dibenzyl amine deprotection"
_NBH = "N-benzhydryl amine deprotection"
_BENZYLIC_HYDROGENOLYSIS = "benzylic chloride hydrogenolysis"
_GASSMAN = "aniline ortho methylthiomethylation"
_DESULFURIZE = "benzyl methyl sulfide desulfurization"
_SULFIDE_ROUTE = (_GASSMAN, _DESULFURIZE)
_AUX_RELEASE = "N-acyl oxazolidinone reductive cleavage"
_ACYL_AUX = "[#6]-[CX3](=O)-!@[N;D3;+0]1C(=O)O[CX4][CX4]1"
_AMMONIA = "reductive amination with ammonia"
_NH_IMINE = "imine formation with ammonia"
_STRECKER = "Strecker addition to an NH imine"
_HCN_ADDITION = "cyanohydrin formation with HCN"
_HCN_STEPS = (_NH_IMINE, _STRECKER, _HCN_ADDITION)
_SULFONYL = "sulfonic acid activation with thionyl chloride"
_SULFONAMIDE = "sulfonyl chloride ammonolysis"
_SULFONYL_PRIMARY = "sulfonamide formation"
_SULFONYL_SECONDARY = "sulfonamide formation with a secondary amine"
_SULFONYL_STEPS = (_SULFONYL, _SULFONAMIDE, _SULFONYL_PRIMARY, _SULFONYL_SECONDARY)
_DOEBNER = "Doebner condensation with malonic acid"
_AZA_AMINE = "chloroazine substitution with a primary amine"
_AZA_SECONDARY = "chloroazine substitution with a secondary amine"
_AZA_HYDRAZINE = "chloroazine substitution with hydrazine"
_ARYL_ALCOHOL = "activated aryl fluoride substitution with an alcohol"
_AZINE_ALCOHOL = "activated chloroazine substitution with an alcohol"
_ARYL_AMMONIA = "activated aryl fluoride substitution with ammonia"
_AZINE_AMMONIA = "activated chloroazine substitution with ammonia"
_OXIME_CAPTURE = "oxime formation with hydroxylamine"
_OXIME_REDUCTION = "oxime reduction to primary amine"
_CAPTURE_STEPS = (_AZINE_ALCOHOL, _ARYL_AMMONIA, _AZINE_AMMONIA, _OXIME_CAPTURE, _OXIME_REDUCTION)
_AZA_STEPS = (_AZA_AMINE, _AZA_SECONDARY, _AZA_HYDRAZINE)
_AZINE_SITES = ("c1[nH0;+0][c,n][c,n][c,n][c,n]1", "c1[c,n][c,n][nH0;+0][c,n][c,n]1")


def _activated_ipso(*patterns):
    """Anchor each alternative to the carbon that bears the leaving group."""
    return "[c;r6;" + ",".join(f"$({pattern})" for pattern in patterns) + ":1]"


# The acceptor must be conjugated directly to this ring, not through CH2.
_ARYL_ACCEPTOR = "[$([N+](=O)[O-]),$(C#N),$(C(=O)O[CX4]),$(C(=O)([#6])[#6]),$(S(=O)(=O)([#6])[#6])]"


def _acceptor_sites(group, *, azine_only=False):
    """An attached acceptor must stabilize attack on this same ring.

    For a meta ring nitrogen, test both ortho positions and the para
    position. A methylene spacer breaks conjugation.
    """
    meta_n = (f"c1cnccc1-{group}", f"c1cccnc1-{group}", f"c1cnc(-{group})cc1")
    return meta_n if azine_only else (*meta_n, f"c1ccccc1-{group}", f"c1ccc(-{group})cc1")


_STRONG_ACCEPTOR = "[$(C#N),$([N+](=O)[O-])]"
_AZINE_ACTIVATION = (*_AZINE_SITES, *_acceptor_sites(_STRONG_ACCEPTOR, azine_only=True))
_AZOLE_SITE = _activated_ipso(*_AZINE_SITES, *_acceptor_sites(_STRONG_ACCEPTOR))
_ALKOXY_SITE = _activated_ipso(*_AZINE_SITES, *_acceptor_sites(_ARYL_ACCEPTOR))
_ARYL_OBZ = "aryl benzyl ether deprotection"
_MITS_N = "Mitsunobu substitution with phthalimide"
_MITS_O = "Mitsunobu substitution with N-hydroxyphthalimide"
_IMIDE_CLEAVAGE = "phthalimide hydrazinolysis"
_IMIDE_STEPS = (_MITS_N, _MITS_O, _IMIDE_CLEAVAGE)
_PHTHAL_RING = "1[C:3](=[O:4])[c:5]2[cH:6][cH:7][cH:8][cH:9][c:10]2[C:11]1=[O:12]"
_PHTHAL_LINK = "[CX4,c,$([O;D2;+0]-[CX4]):1]"
_PHTHAL = _PHTHAL_LINK + "-[N;D3;+0:2]" + _PHTHAL_RING
_PHTHAL_PRODUCTS = "[*:1][NH2:2].[C:3]1(=[O:4])[c:5]2[cH:6][cH:7][cH:8][cH:9][c:10]2[C:11](=[O:12])NN1"
_THIENOIC = "thiophene-2-carboxylic acid protodecarboxylation"
_SULFOXIDE = "sulfide to sulfoxide"
_SULFONE = "sulfide to sulfone"
_FURTHER_OXIDATION = "sulfoxide to sulfone"
_S_OXYGENS = {_SULFOXIDE: 1, _SULFONE: 2, _FURTHER_OXIDATION: 1}


def _oxidation_profile(reaction):
    if reaction == "epoxidation":
        return "mCPBA"
    if reaction.startswith(("PCC ", "Jones ")) and reaction.endswith(" oxidation"):
        return reaction.split()[0]


def _single_anion(mol, size, pattern, counterions):
    """Return the labelled ion only when the entire input is a supported salt or free ion."""
    from rdkit import Chem

    if mol.GetNumAtoms() not in (size, size + 1):
        return None
    parts = Chem.GetMolFrags(mol, asMols=True)
    if len(parts) == 2:
        spectator, ion = sorted(parts, key=lambda m: m.GetNumAtoms())
        if Chem.MolToSmiles(spectator) not in counterions:
            return None
    elif len(parts) == 1:
        ion = mol
    else:
        return None
    if ion.GetNumAtoms() == size and ion.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
        return ion


def _cyanide_fragment(mol):
    return _single_anion(mol, 2, "[C-;H0]#[N;+0;H0]", ("[Na+]", "[K+]"))


def _thiocyanate_fragment(mol):
    return _single_anion(mol, 3, "[S-;H0]-[C;+0]#[N;+0]", ("[Na+]", "[K+]", "[NH4+]"))


def _advanced_families():
    yield from _site_closures._families()
    yield from _paired_condensation._families()
    yield from _azole_substitution._families()
    yield from _pyrrole_benzylation._families()
    yield from _primary_transfer._families()
    yield from _imide_transfer._families()
    yield from _stock_condensations._families()
    yield from _pyridone_transfer._families()
    yield from _pyridone_transfer._four_families()
    yield from _cyclic_ethers._families()
    yield from _fused_lactam._families()
    yield from _triazole_transfer._families()
    yield from _nitrogen_donors._families()
    yield from _pyrrole_acylation._families()
    yield from _fischer_indole._families()
    yield from _urea_arylation._families()
    yield from _dichloride_annulation._families()
    yield from _formyl_transfer._families()
    yield from _epoxide_transfer._families()
    yield from _aldoxime_ethers._families()
    yield from _fluoroacyl._families()
    yield from _sulfur_donors._families()
    yield from _nitrogen_assembly._families()
    yield from _oxalate_routes._families()
    yield from _benzylic_ketone._families()
    yield from _quinazoline._families()
    yield from _aminouracil._families()
    yield from _allyl_phenols._families()
    yield from _gould_jacobs._families()
    yield from _stock_extensions._families()
    yield from _partner_capture._families()
    # Anchor both junctions on the same benzene. The phenolic oxygen
    # survives; neither acid oxygen is part of the fused heterocycle.
    yield (
        _BENZOXAZOLE,
        "[C;D3;+0;$(C-[#6]):1](=[O;D1;+0:2])-[OH;D1;+0:3]."
        "[NH2;D1;+0:4]-[c;R1;$(c1ccccc1):5]:[c;R1:6]-[OH;D1;+0:7]"
        ">>[c:1]1:[n:4]:[c:5]:[c:6]:[o:7]:1.[OH2:2].[OH2:3]",
        "[c;D3;$(c-[#6]):1]1:[n;D2;+0:4]:[c;R2;$(c1ccccc1):5]:[c;R2:6]:[o;D2;+0:7]:1"
        ">>[C:1](=O)O.[NH2:4]-[c:5]:[c:6]-[OH:7]",
        "One-pot Deoxo-Fluor activation of the free acid and cyclization with "
        "ortho-aminophenol. Check O-acylation and incomplete closure. Two waters "
        "represent formal atom balance, not isolated reagent byproducts.",
        ("CC(=O)O", "Nc1ccccc1O"), ("Cc1nc2ccccc2o1", "O", "O"),
    )
    # The aldehyde becomes center 1. Retain the methyl ester explicitly
    # in both directions; the zinc reagent supplies no product carbon.
    tail = "#[C;D2;+0:4]-[C;D3;+0:5](=[O;D1;+0:6])-[O;D2;+0:7]-[CH3;D1;+0:8]"
    yield (
        _PROPIOLATE,
        "[CH;D1;+0:3]" + tail + ".[CH;D2;+0;$(C-[#6]):1]=[O;D1;+0:2]"
        ">>[CH:1](-[OH:2])-[C;H0:3]#[C:4]-[C:5](=[O:6])-[O:7]-[CH3:8]",
        "[CH;D3;+0;$(C(-[#6])-[#6]):1](-[OH;D1;+0:2])-!@[C;D2;+0:3]" + tail +
        ">>[CH:3]#[C:4]-[C:5](=[O:6])-[O:7]-[CH3:8].[CH:1]=[OH0:2]",
        "Premix methyl propiolate with Me2Zn and ProPhenol before adding the aldehyde. "
        "Protonate the alkoxide on workup. Model 1,2-addition; check methyl transfer, "
        "aldol reactions and conjugate addition to enals. "
        "Ligand configuration unspecified; enumerate faces without assigning a preference.",
        ("C#CC(=O)OC", "O=Cc1ccccc1"), ("COC(=O)C#CC(O)c1ccccc1",),
    )
    yield from _acyl_discovery._families()
    yield from _azine_routes._families()
    yield from _couplings445._families()
    yield from _hydrolysis445._families()
    yield from _carboxylate449._families()
    yield from _nhs_activation._families()
    yield from _anhydride_opening._families()
    yield from _iodide_exchange._families()
    yield from _acyl_transfer452._families()
    yield from _paired_redox._families()
    yield from _phenol_arylation._families()
    yield from _aryl_thiol453._families()
    yield from _aryl_sulfur505._families()
    yield from _partners506._families()
    yield from _phenol507._families()
    yield from _indole507._families()
    yield from _acrylate508._families()
    yield from _vinyl508._families()
    yield from _pyrimidinone508._families()
    yield from _azole509._families()
    yield from _annulation509._families()
    yield from _diol509._families()
    yield from _partners510._families()
    yield from _partners511._families()
    yield from _partners512._families()
    yield from _diol513._families()
    yield from _methyl513._families()
    yield from _carbonyl514._families()
    yield from _amic514._families()
    yield from _arene515._families()
    yield from _heterohalogen515._families()
    yield from _capture516._families()
    yield from _oxygen517._families()
    yield from _ethers518._families()
    yield from _hydroxy_acid523._families()
    yield from _dealkylation524._families()
    yield from _malonyl526._families()
    yield from _sulfonylurea529._families()
    yield from _aryl531._families()
    yield from _furan533._families()
    yield from _chalcone535._families()
    yield from _pyridone536._families()
    yield from _diimide537._families()
    yield from _aromatic_n453._families()
    yield from _thiolate454._families()
    yield from _heteroaryl454._families()
    yield from _ordered_transfer455._families()
    yield from _sulfinimine456._families()
    yield from _mannich456._families()
    yield from _phosphoramidate457._families()
    yield from _aminomethyl458._families()
    yield from _anhydride459._families()
    yield from _donor_roles461._families()
    yield from _transfer466._families()
    yield from _ring466._families()
    yield from _nitrile467._families()
    yield from _closures467._families()
    yield from _heterocycles468._families()
    yield from _partners468._families()
    yield from _condensations468._families()
    yield from _nitrogen469._families()
    yield from _snar469._families()
    yield from _aromatic469._families()
    yield from _assembly470._families()
    yield from _closures474._families()
    yield from _pyrazoles479._families()
    yield from _substitution479._families()
    yield from _benzylic479._families()
    yield from _donors479._families()
    yield from _thiourea480._families()
    yield from _aminoalcohol480._families()
    yield from _transfer480._families()
    yield from _azine481._families()
    yield from _sulfur481._families()
    yield from _donors481._families()
    yield from _oxadiazolone487._families()
    yield from _sulfonyl487._families()
    yield from _carbamate487._families()
    yield from _azole487._families()
    yield from _diesters488._families()
    yield from _cyclic488._families()
    yield from _phenoxy488._families()
    yield from _peracid489._families()
    yield from _isoxazoline489._families()
    yield from _isoxazoline489._enone_family()
    yield from _sulfonyl489._families()
    yield from _sulfonyl491._families()
    yield from _nitrile493._families()
    yield from _amines494._families()
    yield from _fluoride495._families()
    yield from _formyl496._families()
    yield from _aryl500._families()
    yield from _capture501._families()
    yield from _protection501._families()
    yield from _hetero501._families()
    yield from _release502._families()
    yield from _capture503._families()
    yield from _hydrazine503._families()
    yield from _nitrogen504._families()
    yield from _auxiliary504._families()
    yield from _haloamide502._families()
    yield from _secondary502._families()
    yield from _lactam502._families()
    yield from _dihalide502._families()
    yield from _halogen502._families()
    yield from _acyl_partners._families()
    yield from _annulations._families()
    yield from _diol_masks._families()
    yield from _alcohol_donors._families()
    yield from _ester_release._families()
    yield from _explicit_transfers._families()
    yield from _amidoxime._families()
    yield from _amidoxime._ester_families()
    yield from _amidoxime_anhydrides._families()
    yield from _thiocarbonyl._families()
    yield from _reduction_extent._families()
    from ._ring_extensions import _families
    from . import _isoxazole_routes, _thp_routes
    yield from _isoxazole_routes._families()
    yield from _thp_routes._families()
    yield from _families()
    # Adjacent benzene sites only. The same two carbons become ring CH2
    # groups by displacement or by reduction of both imide carbonyls.
    adjacent = "[c;$(c1ccccc1):1]:[c:2]"
    yield (
        _BIS_HALIDE,
        "[Cl,Br;D1;+0:3]-[CH2;D2:4]-!@" + adjacent +
        "-!@[CH2;D2:5]-[Cl,Br;D1;+0:6].[NH2;D1;+0:7]-[CX4:8]"
        ">>[CH2:4]1-[c:1]:[c:2]-[CH2:5]-[NH0:7]-1-[C:8].[*H:3].[*H:6]",
        None,
        "Primary alkylamine and an ortho bis(halomethyl)arene with base. "
        "Two substitutions close the five-membered ring. HX denotes acid equivalents "
        "before capture. Intermolecular alkylation and quaternization can compete.",
        ("BrCc1ccccc1CBr", "CCN"), ("CCN1Cc2ccccc2C1", "Br", "Br"),
    )
    diacid = "[OH;D1;+0:3]-[C:4](=[O:5])-" + adjacent + "-[C:6](=[O:7])-[OH;D1;+0:8]"
    anhydride = "[O;D2;+0:3]1-[C:4](=[O:5])-" + adjacent + "-[C:6]-1=[O:7]"
    imide = "[NH;D2;+0:9]1-[C:4](=[O:5])-" + adjacent + "-[C:6]-1=[O:7]"
    yield (
        _PHTHALIC,
        diacid + ">>" + anhydride + ".[OH2:8]",
        anhydride + ">>[OH:3]-[C:4](=[O:5])-[c:1]:[c:2]-[C:6](=[O:7])O",
        "Heat the ortho diacid and remove water. Either hydroxyl oxygen can be "
        "drawn as the bridge; oxygen exchange is not modeled.",
        ("O=C(O)c1ccccc1C(=O)O",), ("O=C1OC(=O)c2ccccc21", "O"),
    )
    yield (
        _FORMAMIDE_IMIDE,
        anhydride + ".[NH2;D1;+0:9]-[CH;D2:10]=[O:11]>>" + imide + ".[OH:3]-[CH:10]=[O:11]",
        None,
        "Heat a phthalic anhydride with formamide as nitrogen source. Formic acid "
        "is a formal balance for the discarded formyl unit, not an isolation claim.",
        ("O=C1OC(=O)c2ccccc21", "NC=O"), ("O=C1NC(=O)c2ccccc21", "O=CO"),
    )
    isoindoline = "[NH;D2;+0:9]1-[CH2:4]-" + adjacent + "-[CH2:6]-1"
    yield (
        _IMIDE_REDUCTION,
        "[NH;D2;+0:9]1-[C:4](=O)-" + adjacent + "-[C:6]-1=O>>" + isoindoline,
        isoindoline + ">>[NH:9]1-[C:4](=O)-[c:1]:[c:2]-[C:6]-1=O",
        "Excess LiAlH4 followed by aqueous workup. Both imide carbonyl carbons "
        "become methylenes; aluminum-bound oxygen residues omitted. Check ring opening.",
        ("O=C1NC(=O)c2ccccc21",), ("c1ccc2c(c1)CNC2",),
    )
    yield (
        _KETONE_ACYL,
        "[CH3;D1;+0:1]-[C:2](=[O:3])-[#6:4]."
        "[#6:5]-[C:6](=[O:7])-!@[O;D2;+0:8]-[CH3,CH2;X4;+0:9]"
        ">>[*:4]-[C:2](=[O:3])-[CH2:1]-[C:6](=[O:7])-[*:5].[OH:8]-[C:9]",
        None,
        "Preform the methyl-side ketone enolate with strong non-nucleophilic base, "
        "then add the ester and acidify. C-acylation candidate only. Compare other "
        "enolate sites, ester enolization and self-condensation. Diketo form shown.",
        ("CC(=O)c1ccccc1", "CCOC(C)=O"), ("CC(=O)CC(=O)c1ccccc1", "CCO"),
    )
    # Both ketone oxygens leave. Ring C4 is the original central methylene.
    # Reversing an unsymmetric chain can give another N-H tautomer.
    yield (
        _DIKETONE_RING,
        "[#6:1]-[C:2](=[O:3])-[CH2;D2:4]-[C:5](=[O:6])-[#6:7]."
        "[NH2;D1;+0:8]-[NH2;D1;+0:9]"
        ">>[*:1]-[c:2]1:[cH:4]:[c:5](-[*:7]):[nH0:8]:[nH:9]:1.[OH2:3].[OH2:6]",
        "[#6:1]-[c:2]1:[cH:4]:[c:5](-[#6:7]):[nH0;D2:8]:[nH:9]:1"
        ">>[*:1]-[C:2](=O)-[CH2:4]-[C:5](=O)-[*:7].[NH2:8]-[NH2:9]",
        "Hydrazine, condensation and cyclization, then dehydration. Two waters shown. "
        "Different N-H positions may describe tautomers rather than isolable regioisomers.",
        ("CC(=O)CC(C)=O", "NN"), ("Cc1cc(C)[nH]n1", "O", "O"),
    )
    # A single carbon substituent stays on C4; a quaternary centre cannot
    # aromatize this way. Do not assign a configuration on ring opening.
    yield (
        _C4_RING,
        "[#6:1]-[C:2](=[O:3])-[CH;D3;R0;+0:4](-[#6:10])-[C:5](=[O:6])-[#6:7]."
        "[NH2;D1;+0:8]-[NH2;D1;+0:9]"
        ">>[*:1]-[c:2]1:[cH0:4](-[*:10]):[c:5](-[*:7]):[nH0:8]:[nH:9]:1.[OH2:3].[OH2:6]",
        "[#6:1]-[c:2]1:[cH0;R1:4](-[#6:10]):[c:5](-[#6:7]):[nH0;D2:8]:[nH:9]:1"
        ">>[*:1]-[C:2](=O)-[CH:4](-[*:10])-[C:5](=O)-[*:7].[NH2:8]-[NH2:9]",
        "Hydrazine condensation and cyclization with loss of two waters. The central CH "
        "becomes planar C4. Compare N-H tautomers; no preferred tautomer assigned.",
        ("CC(=O)C(CC)C(C)=O", "NN"), ("Cc1c(CC)c(C)[nH]n1", "O", "O"),
    )
    yield (
        _ALKYNE_RELEASE,
        "[#6:1]-[C:2]#[C:3]-[C;D4;+0:4](-[OH;D1;+0:5])(-[CH3:6])-[CH3:7]"
        ">>[*:1]-[C:2]#[CH:3].[C:4](=[OH0:5])(-[CH3:6])-[CH3:7]",
        "[#6:1]-[C:2]#[CH;D1;+0:3]>>[*:1]-[C:2]#[CH0:3]-C(O)(C)C",
        "Base and heat, then protonate the acetylide at workup. The dimethylcarbinol "
        "mask leaves as acetone. Check base sensitivity before using this cleavage.",
        ("CC(C)(O)C#Cc1ccccc1",), ("C#Cc1ccccc1", "CC(C)=O"),
    )
    # Terminal NH2 condenses at the ketone; the aryl-bound N closes onto
    # the nitrile. Its nitrogen becomes the exocyclic amino group.
    yield (
        _KETONITRILE_RING,
        "[#6:1]-[C;R0:2](=[O:3])-[CH2;R0:4]-[C:5]#[N:6]."
        "[NH2;D1;+0:7]-[NH;D2;+0:8]-[c:9]"
        ">>[*:1]-[c:2]1:[cH:4]:[c:5](-[NH2:6]):[nH0:8](-[c:9]):[nH0:7]:1.[OH2:3]",
        "[#6:1]-[c;R1:2]1:[cH;R1:4]:[c;R1:5](-[NH2:6]):[nH0;R1:8](-[c:9]):[nH0;D2:7]:1"
        ">>[*:1]-[C:2](=O)-[CH2:4]-[C:5]#[NH0:6].[NH2:7]-[NH:8]-[c:9]",
        "Warm in alcohol. Assumes ketone hydrazone formation with loss of water, then "
        "cyclization onto the nitrile and tautomerization. Check competing Fischer indole "
        "formation under strong acid. No regioisomer ratio assigned.",
        ("CC(=O)CC#N", "NNc1ccccc1"), ("Cc1cc(N)n(-c2ccccc2)n1", "O"),
    )
    # Match either orientation of a monosubstituted hydrazine. Its two
    # nitrogens stay adjacent; the attacked nitrile supplies the exocyclic N.
    nitrogen = "N;+0;$(N([#6])[NH2]),$([NH2][NH][#6]);!$(N[C,S,P]=[O,S]);H1,H2"
    yield (
        _DINITRILE_RING,
        "[CH3,CH2;X4;+0:1]-[O;D2;+0:2]-!@[CH;D2:3]=[C:4](-[C:5]#[N:6])-[C:7]#[N:8]."
        f"[{nitrogen}:9]-[{nitrogen}:10]"
        ">>[cH:3]1:[c:4](-[C:5]#[N:6]):[c:7](-[NH2:8]):[nH0:9]:[nH0:10]:1.[C:1]-[OH:2]",
        None,
        "Monosubstituted hydrazine, alkoxy displacement and cyclization onto a nitrile. "
        "Alcohol shown. Compare both nitrogen orientations before assigning a regioisomer.",
        ("COC=C(C#N)C#N", "CNN"), ("Cn1ncc(C#N)c1N", "CO"),
    )
    # Amidine proton transfer can interchange the two N roles. The ester
    # oxygen pair goes to ring OH and ROH, the ketone oxygen to water.
    amidine_n = "N;D1;H1,H2;+0"
    yield (
        _PYRIMIDINE,
        f"[{amidine_n}:1]~[C;$(C(=[NH])[NH2]);$(C-[#6]),$([CH]):2]~[{amidine_n}:3]."
        "[#6:4]-[C:5](=[O:6])-[CH2:7]-[C:8](=[O:9])-!@[O;D2;+0:10]-[CX4:11]"
        ">>[nH0:1]1:[c:2]:[nH0:3]:[c:8](-[OH:9]):[cH:7]:[c:5]:1-[*:4].[OH2:6].[OH:10]-[C:11]",
        None,
        "Neutral amidine and beta-keto ester, base and heat, neutral workup. "
        "Hydroxy tautomer drawn; pyrimidinone tautomerism and oxygen exchange are not ranked.",
        ("NC=N", "COC(=O)CC(C)=O"), ("Cc1cc(O)ncn1", "CO", "O"),
    )
    c5_oh = "$(c1c(-[OH;D1;+0])ncnc1)"
    yield (
        _C5_IODINATION,
        f"[cH;{c5_oh}:1].[I;D1;+0:2]-[I;D1;+0:3]>>[c:1]-[I:2].[IH:3]",
        f"[c;{c5_oh}:1]-[I:2]>>[cH:1].[I:2]I",
        "Iodine under electrophilic iodination conditions with oxidant. C5 candidate "
        "for the 4-hydroxy drawing; HI denotes a formal equivalent before reoxidation.",
        ("Cc1cc(O)ncn1", "II"), ("Cc1ncnc(O)c1I", "I"),
    )
    yield (
        _THIO_KETONE,
        "[cH;R1:1]:[c;R1;$(c1sccc1),$(c1ccccc1):2]-[S;X2;+0:3]-[CH2;D2:4]-[C;D3:5](=[O:6])-[#6:7]"
        ">>[c:1]1:[c:2]:[s:3]:[cH:4]:[c:5]:1-[*:7].[OH2:6]",
        "[c;R2:1]1:[c;R2;$(c2sccc2),$(c2ccccc2):2]:[s;D2;R1:3]:"
        "[cH;R1:4]:[c;R1:5]:1-!@[#6:7]"
        ">>[cH:1]:[c:2]-[S:3]-[CH2:4]-[C:5](=O)-[*:7]",
        "Acid-promoted intramolecular attack on the ketone and dehydration. "
        "Compare available adjacent sites, acid stability and polymerization.",
        ("CC(=O)CSc1ccccc1",), ("Cc1csc2ccccc12", "O"),
    )
    # Primary SN2 only. An aryl-bound halogen is not an alkyl donor.
    alkyl = "[CX4;H2,H3;+0;!$(C[C]([#6])([#6])[#6]);!$(C([!#6])[!#6]):3]"
    halide = alkyl + "-[Cl,Br,I;D1;+0:4]"
    yield (
        _ALCOHOL_SOCL2,
        "[#6:1]-[CH2;D2;!$(C[CX4;H0]):2]-[OH;D1;+0:3].[Cl:4][S;D3;+0:5](=[O:6])[Cl:7]"
        ">>[*:1]-[CH2:2]-[Cl:4].[OH0:3]=[S:5]=[O:6].[ClH:7]",
        "[#6:1]-[CH2;D2;!$(C[CX4;H0]):2]-[Cl:4]>>[*:1]-[CH2:2]O.[Cl:4]S(=O)Cl",
        "Thionyl chloride and pyridine, dry conditions. The alcohol oxygen goes to SO2. "
        "HCl represents acid capture by the base.",
        ("CCO", "O=S(Cl)Cl"), ("CCCl", "O=S=O", "Cl"),
    )
    yield (
        _AMINE_ANHYDRIDE,
        "[NX3;H1,H2;+0;!$(N[!#6]);!$(N[C,S,P]=[O,S,N]):1]-[CX4,c:2]."
        "[#6:3][C:4](=[O:5])!@[O:6][C:7](=[O:8])[#6:9]"
        ">>[N:1](-[*:2])-[C:4](=[O:5])[*:3].[OH:6][C:7](=[O:8])[*:9]",
        None,
        "Primary or secondary amine and an acyclic carboxylic anhydride. Neutral workup. "
        "Either acyl group of a mixed anhydride can transfer; acid coproduct shown.",
        ("CCN", "CC(=O)OC(C)=O"), ("CCNC(C)=O", "CC(=O)O"),
    )
    # Either ring NH can be alkylated. Do not infer which monoalkylated
    # isomer can be isolated from the dialkylated or O-alkylated material.
    uracil_n = "$(n1c(=O)nc(=O)cc1),$(n1c(=O)nccc1=O)"
    yield (
        _URACIL_ALKYL,
        f"[nH;+0;{uracil_n}:1]." + halide + ">>[nH0:1]-[C:3].[*H:4]",
        f"[nH0;+0;{uracil_n}:1]-!@" + alkyl + ">>[nH:1].[C:3]I",
        "Base and a methyl or primary alkyl halide. Single N-alkylation candidates only; "
        "compare ring nitrogens, O-alkylation, exocyclic amines and further alkylation. "
        "HX denotes the acid equivalent before base capture.",
        ("O=c1cc[nH]c(=O)n1C", "CI"), ("Cn1ccc(=O)n(C)c1=O", "I"),
    )
    c5 = "$(c1c(-[NH2;D1;+0])nc(=O)nc1=O)"
    nitroso = f"[c;{c5}:1]-[N;D2;+0:2]=[O;D1;+0:3]"
    yield (
        _C5_NITROSO,
        f"[cH;{c5}:1].[OH;D1;+0:4][N;D2;+0:2]=[O;D1;+0:3]"
        ">>[c:1]-[N:2]=[O:3].[OH2:4]",
        nitroso + ">>[cH:1].O[N:2]=[O:3]",
        "Nitrous acid (nitrite in weak acid). Net C5 nitrosation of the 6-amino diketo form; "
        "water shown. Oxygen exchange and oxime tautomerism are not modeled.",
        ("Cn1c(=O)cc(N)n(C)c1=O", "O=NO"), ("Cn1c(=O)c(N=O)c(N)n(C)c1=O", "O"),
    )
    yield (
        _NITROSO_REDUCTION,
        nitroso + ">>[c:1]-[NH2:2].[OH2:3]",
        f"[c;{c5}:1]-[NH2;D1;+0:2]>>[c:1]-[NH0:2]=O",
        "Aqueous dithionite and workup. Net reduction of C5 nitroso to amino; "
        "water shown, reductant-derived salts omitted.",
        ("Cn1c(=O)c(N=O)c(N)n(C)c1=O",), ("Cn1c(=O)c(N)c(N)n(C)c1=O", "O"),
    )
    for name, carbon, thiol, product in (
        (_ARYL_THIOETHER, "c", "Sc1ccccc1", "CCSc1ccccc1"),
        (_ALKYL_THIOETHER, "CX4", "CS", "CCSC"),
    ):
        yield (
            name,
            f"[{carbon}:1]-[SH;D1;+0:2]." + halide + ">>[*:1]-[SH0:2]-[C:3].[*H:4]",
            f"[{carbon}:1]-[S;X2;+0:2]-!@" + alkyl + ">>[*:1]-[SH:2].[C:3]Br",
            "Base forms the thiolate before substitution at a primary or methyl halide. "
            "HX represents the acid equivalent before capture. Check disulfide formation.",
            (thiol, "CCBr"), (product, "Br"),
        )
    alcohol = "[O;D2;+0:{o}]-[CH2,CH3;X4;+0:{c}]"
    yield (
        _BENZOTHIOPHENE,
        "[cH;R1:1]:[c;R1;$(c1ccccc1):2]-[S;X2;+0:3]-[CH2;D2:4]-[CH;D3:5]"
        "(-!@" + alcohol.format(o=6, c=7) + ")-!@" + alcohol.format(o=8, c=9)
        + ">>[c:1]1:[c:2]:[s:3]:[cH:4]:[cH:5]:1.[OH:6]-[C:7].[OH:8]-[C:9]",
        None,
        "Acid-promoted cyclization of Ar-S-CH2-CH(OR)2, then workup. Both alcohols "
        "shown. Compare available ortho positions and acid-sensitive groups.",
        ("COC(CSc1ccccc1)OC",), ("c1ccc2sccc2c1", "CO", "CO"),
    )
    nbs = "[N;+0;$(N1C(=O)[CH2][CH2]C1=O):3]-[Br;D1;+0:4]"
    thiophene = "$(c1sccc1),$(c1cscc1)"
    # The two recursive patterns cover alpha and beta C-H sites. Map
    # the entire sulfonyl chloride unit separately from ring sulfur.
    sulfonyl = "[S;D4;+0:2](=[O;D1;+0:3])(=[O;D1;+0:4])-[Cl;D1;+0:5]"
    yield (
        _CHLOROSULFONATION,
        f"[cH;R1;+0;{thiophene}:1].[OH;D1;+0:6]-{sulfonyl}"
        ">>[cH0:1]-[S:2](=[O:3])(=[O:4])-[Cl:5].[OH2:6]",
        f"[cH0;R1;+0;{thiophene}:1]-{sulfonyl}"
        ">>[cH:1].O-[S:2](=[O:3])(=[O:4])-[Cl:5]",
        "Excess chlorosulfonic acid, then isolate the sulfonyl chloride before hydrolysis. "
        "Net single ring substitution. Water is a formal balance for one structural donor, "
        "not a workup instruction. Check other ring sites, acid stability and further substitution.",
        ("Cc1cccs1", "O=S(=O)(O)Cl"), ("Cc1ccc(S(=O)(=O)Cl)s1", "O"),
    )
    yield (
        _NBS_RING,
        f"[cH;{thiophene}:1].{nbs}>>[c:1]-[Br:4].[NH:3]",
        f"[c;{thiophene}:1]-[Br:4]>>[cH:1].[Br:4]N1C(=O)CCC1=O",
        "N-bromosuccinimide under electrophilic conditions without radical initiation. "
        "Compare ring sites and further bromination; no side-chain radical step assumed.",
        ("Cc1cccs1", "O=C1CCC(=O)N1Br"), ("Cc1ccc(Br)s1", "O=C1CCC(=O)N1"),
    )
    yield (
        _NBS_METHYL,
        "[c:1]-[CH3;D1;+0:2]." + nbs +
        ">>[c:1]-[CH2:2]-[Br:4].[NH:3]",
        "[c:1]-[CH2;D2;+0:2]-[Br:4]>>[c:1]-[CH3:2].[Br:4]N1C(=O)CCC1=O",
        "N-bromosuccinimide under radical initiation. Net benzylic monobromination; "
        "compare ring bromination and further substitution. Succinimide shown.",
        ("Cc1ccccc1", "O=C1CCC(=O)N1Br"), ("BrCc1ccccc1", "O=C1CCC(=O)N1"),
    )
    thiocyanate = "[S-;D1;H0:3]-[C;D2;+0:4]#[N;D1;+0:5]"
    yield (
        _SCN_ACTIVATION,
        "[SH;D1;+0:3]-[C;D2;+0:4]#[N;D1;+0:5]>>[S-;H0:3]-[C:4]#[N:5]",
        thiocyanate + ">>[SH;+0:3]-[C:4]#[N:5]",
        "External base forms thiocyanate from HSCN. Conjugate acid and counterion omitted.",
        ("N#CS",), ("N#C[S-]",),
    )
    # The aniline N stays on the ring. The nitrile nitrogen becomes NH2.
    # A free para position permits competing noncyclizing thiocyanation.
    ipso = "[c;R1;$(c1ccc(-[!#1])cc1):1]"
    yield (
        _BENZOTHIAZOLE,
        "[NH2;D1;+0:6]-" + ipso + ":[cH;R1:2]." + thiocyanate
        + ">>[c:1]1:[c:2]:[s;+0:3]:[c:4](-[NH2:5]):[nH0:6]:1",
        "[c;$(c1ccc(-[!#1])cc1):1]1:[c:2]:[s:3]:[c:4](-[NH2;D1;+0:5]):[nH0:6]:1"
        ">>[NH2:6]-[c:1]:[cH:2].[S-:3]-[C:4]#[N;H0:5]",
        "Thiocyanate and bromine in acetic acid, neutral workup. Net oxidative ortho "
        "thiocyanation and cyclization of a para-blocked aniline. Oxidant byproducts omitted. "
        "Check competing bromination and both ortho positions.",
        ("Cc1ccc(N)cc1", "N#C[S-]"), ("Cc1ccc2nc(N)sc2c1",),
    )
    # C4 lies between the two pyrazole carbons, not adjacent to nitrogen.
    # Either chlorine can transfer; labels can distinguish the atom sources.
    pyrazole = "$(c1c(-[NH2;D1;+0])[n;+0][n;+0]c1)"
    yield (
        _PYRAZOLE_CHLORINATION,
        f"[cH;{pyrazole}:1].[Cl;D1;+0:2][S;D4;+0:3](=[O:4])(=[O:5])[Cl;D1;+0:6]"
        ">>[c:1]-[Cl:2].[O:4]=[S:3]=[O:5].[ClH:6]",
        f"[c;{pyrazole}:1]-[Cl:2]>>[cH:1].[Cl:2]S(=O)(=O)Cl",
        "Sulfuryl chloride, electrophilic conditions without radical initiation. "
        "C4 substitution candidate; compare N-chlorination and further chlorination. "
        "SO2 and HCl shown as formal coproducts.",
        ("Cn1nc(N)cc1", "O=S(=O)(Cl)Cl"), ("Cn1nc(N)c(Cl)c1", "O=S=O", "Cl"),
    )
    # Paal-Knorr condensation with explicit hexane-2,5-dione. The original
    # primary-amine nitrogen becomes the pyrrole nitrogen and survives release.
    primary = "[CX4,c:1]-[NH2;D1;+0:2]"
    dione = "[CH3:3][C:4](=[O:5])[CH2:6][CH2:7][C:8](=[O:9])[CH3:10]"
    pyrrole = "[*:1]-[n:2]1[c:4]([CH3:3])[cH:6][cH:7][c:8]1[CH3:10]"
    yield (
        _DMP_MASK,
        primary + "." + dione + ">>" + pyrrole + ".[OH2:5].[OH2:9]",
        None,
        "Hexane-2,5-dione, acid catalysis and heat. Net Paal-Knorr condensation; "
        "both carbonyl oxygens leave in water, neglecting exchange.",
        ("CCN", "CC(=O)CCC(C)=O"), ("CCn1c(C)ccc1C", "O", "O"),
    )
    yield (
        _DMP_RELEASE,
        "[CX4,c:1]-!@[n;+0:2]1c([CH3])[cH][cH]c1[CH3]>>[*:1]-[NH2:2]",
        None,
        "Hydroxylamine hydrochloride, base and heat, then neutral workup. "
        "Net amine release; dione-derived trapping products omitted.",
        ("Cc1ccc(C)n1-c1ccccc1",), ("Nc1ccccc1",),
    )
    # Distinguish H2N-SO2-X from carbon-bound R-SO2-Cl. Both routes keep
    # the acceptor's C-O bond; the donor oxygen leaves with the phenol.
    sulfamoyl = "[S;D4;+0:2](=[O;D1;+0:3])(=[O;D1;+0:4])[NH2;D1;+0:1]"
    acceptor = "[CX4,c;!$(C([O])-[O,N,S]):6]-[OH;D1;+0:7]"
    ester = "[*:6]-[OH0:7]-" + sulfamoyl
    yield (
        _SULFAMOYL,
        acceptor + ".[Cl;D1;+0:5]-" + sulfamoyl + ">>" + ester + ".[ClH:5]",
        "[CX4,c:6]-[O;D2;+0:7]-!@" + sulfamoyl + ">>[*:6]-[OH:7].Cl-" + sulfamoyl,
        "Sulfamoyl chloride, dry conditions and base. Net O-sulfamoylation of an alcohol "
        "or phenol; HCl represents the acid equivalent before base capture.",
        ("CCO", "NS(=O)(=O)Cl"), ("CCOS(N)(=O)=O", "Cl"),
    )
    activated = "[$(c1c(F)c(F)c(F)c(F)c1F),$(c1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl):8]"
    yield (
        _SULFAMATE_TRANSFER,
        "[CX4;!H0;!$(C([O])-[O,N,S]):6]-[OH;D1;+0:7]." + activated + "-[O;D2;+0:5]-" + sulfamoyl
        + ">>" + ester + ".[c:8]-[OH:5]",
        None,
        "Pentafluorophenyl or pentachlorophenyl sulfamate, N-methylimidazole, neutral workup. "
        "Net group transfer to a primary or secondary alcohol.",
        ("CCO", "NS(=O)(=O)Oc1c(F)c(F)c(F)c(F)c1F"), ("CCOS(N)(=O)=O", "Oc1c(F)c(F)c(F)c(F)c1F"),
    )
    # No general inverse: a methyl group alone is not evidence for a chloride.
    yield (
        _BENZYLIC_HYDROGENOLYSIS,
        "[c:1]-[CX4;+0;H2,$(C(F)(F)Cl):2]-[Cl;D1;+0:3]>>[c:1]-[C:2].[ClH:3]",
        None,
        "Catalytic hydrogenolysis of Ar-CH2Cl or Ar-CF2Cl, then neutral workup. "
        "HCl shown as a formal equivalent. Check catalyst compatibility and ring reduction.",
        ("FC(F)(Cl)c1ccccc1",), ("FC(F)c1ccccc1", "Cl"),
    )
    # Gassman and Gruetzmacher, Org. Synth. 56, 15. Either methyl can
    # become the benzylic carbon; isotope labels distinguish the two paths.
    ortho = "$(c1c(-[NH2;D1;+0])cccc1)"
    sulfur = "S;D2;X2;+0"
    sulfide = f"[{sulfur}:3]-[CH3;D1;+0:4]"
    donor = "[CH3;D1;+0:2]-" + sulfide
    side = "[CH2;D2;+0:2]-" + sulfide
    yield (
        _GASSMAN,
        f"[cH;{ortho}:1].{donor}>>[c:1]-{side}",
        f"[c;{ortho}:1]-{side}>>[cH:1].{donor}",
        "Low-temperature N-chlorination with tert-butyl hypochlorite, dimethyl sulfide, "
        "then base and workup. Net rearrangement; activation byproducts omitted. "
        "Both open ortho positions are candidates, without a site preference.",
        ("Nc1ccccc1", "CSC"), ("CSCc1ccccc1N",),
    )
    yield (
        _DESULFURIZE,
        f"[c;$(c1ccccc1):1]-[CH2;D2;+0:2]-[{sulfur}]-[CH3;D1;+0:4]"
        ">>[c:1]-[CH3:2].[CH4:4]",
        None,
        "Raney nickel, net C-S hydrogenolysis. Methane shown for formal carbon accounting; "
        "surface sulfur and hydrogen sources omitted. Check competing reductions.",
        ("CSCc1ccccc1",), ("Cc1ccccc1", "C"),
    )
    # Keep the ring intact: only the exocyclic imide acyl group is reduced.
    yield (
        _AUX_RELEASE,
        "[#6:1]-[CX3:2](=[O:3])-!@[N;D3;+0:4]1[C:5](=[O:6])[O:7][CX4:8][CX4:9]1"
        ">>[*:1][CH2:2][OH:3].[NH:4]1[C:5](=[O:6])[O:7][C:8][C:9]1",
        None,
        "LiBH4 then aqueous workup. Reduce the external acyl group to a primary alcohol "
        "and release the oxazolidinone. No epimerization assumed.",
        ("CCC(=O)N1C(=O)OC[C@H]1C",), ("CCCO", "N1C(=O)OC[C@H]1C"),
    )
    sulfonyl = "[#6:1]-[S;D4;+0:2](=[O;D1;+0:3])(=[O;D1;+0:4])"
    chloride = sulfonyl + "-[Cl;D1;+0:5]"
    yield (
        _O_SULFONYL,
        "[CX4;!H0;+0:6][OH;D1;+0:7]." + chloride
        + ">>[C:6][OH0:7][S:2](=[O:3])(=[O:4])[*:1].[ClH:5]",
        "[CX4;!H0;+0:6][O;D2;+0:7]-!@[S;D4;+0:2](=[O:3])(=[O:4])[#6:1]"
        ">>[C:6][OH:7].[*:1][S:2](=[O:3])(=[O:4])Cl",
        "Sulfonyl chloride and base. Activation at oxygen retains the C–O bond. "
        "HCl denotes the acid equivalent before capture by base.",
        ("CCO", "CS(=O)(=O)Cl"), ("CCOS(C)(=O)=O", "Cl"),
    )
    yield (
        _VINYL_ETHER,
        "[CH2;D1:1]=[CH;D2:2]-[O;D2;+0:3]-[CX4;!H0;!$(C([O])-[O,N,S]):4]"
        ">>[CH3:1][CH:2]=O.[OH:3][C:4]",
        "[CX4;!H0:4]-[OH;D1;+0:3]>>[C:4][OH0:3]C=C",
        "Mild aqueous acid. Terminal vinyl ether gives acetaldehyde and an alcohol. "
        "Water supplies the carbonyl oxygen in the net map; exchange not modeled.",
        ("C=COCCC",), ("CCCO", "CC=O"),
    )
    yield (
        _SULFONYL,
        sulfonyl + "-[OH;D1;+0:6].[Cl:5][S;D3;+0:7](=[O:8])[Cl:9]"
        ">>[*:1][S:2](=[O:3])(=[O:4])[Cl:5].[OH0:6]=[S:7]=[O:8].[ClH:9]",
        chloride + ">>[*:1][S:2](=[O:3])(=[O:4])O.[Cl:5]S(=O)Cl",
        "Dry sulfonic acid and thionyl chloride. Net substitution with SO2 and HCl. "
        "Formal oxygen map without exchange; remove excess reagent before adding a nucleophile.",
        ("CCS(=O)(=O)O", "O=S(Cl)Cl"), ("CCS(=O)(=O)Cl", "O=S=O", "Cl"),
    )
    yield (
        _SULFONAMIDE,
        chloride + ".[NH3;D0;+0:6]>>[*:1][S:2](=[O:3])(=[O:4])[NH2:6].[ClH:5]",
        sulfonyl + "-[NH2;D1;+0:6]>>[*:1][S:2](=[O:3])(=[O:4])Cl.[NH3:6]",
        "Excess ammonia supplies the nitrogen and traps acid. HCl represents the formal "
        "acid equivalent before neutralization. Hydrolysis can compete.",
        ("CS(=O)(=O)Cl", "N"), ("CS(N)(=O)=O", "Cl"),
    )
    for name, source, linked, environment, partner, product in (
        (_SULFONYL_PRIMARY, "NH2", "NH", "$(N-[CX4,c])", "CCN", "CCNS(C)(=O)=O"),
        (_SULFONYL_SECONDARY, "NH", "NH0", "$(N([CX4,c])[CX4,c])", "CNC", "CN(C)S(C)(=O)=O"),
    ):
        yield (
            name,
            sulfonyl + f"Cl.[{source};+0;{environment}:5]>>[*:1][S:2](=[O:3])(=[O:4])[{linked}:5]",
            sulfonyl + f"!@[{linked};+0;{environment}:5]>>[*:1][S:2](=[O:3])(=[O:4])Cl.[{source}:5]",
            "Sulfonyl chloride, free amine and base. Acid equivalent trapped by base omitted. "
            "With an amino acid, control pH to maintain free amine and check competing "
            "carboxylate activation and hydrolysis before acidifying the product.",
            ("CS(=O)(=O)Cl", partner), (product,),
        )
    carbonyl = "[CX3;+0;!$(C(=O)[!#6]):1]=[O;D1;+0:2]"
    imine = "[CX3;+0;!$(C(=N)[!#6]):1]=[NH;D1;+0:2]"
    yield (
        _NH_IMINE,
        carbonyl + ".[NH3;D0;+0:3]>>[C:1]=[NH:3].[OH2:2]",
        imine + ">>[C:1]=O.[NH3:2]",
        "Reversible ammonia condensation. NH imine shown as an in situ intermediate "
        "with water, not a claim of isolation.",
        ("CCC=O", "N"), ("CCC=N", "O"),
    )
    # The net C and N donor is HCN; the attacking species is cyanide.
    for name, source, group, bond, example, product in (
        (_HCN_ADDITION, carbonyl, "OH", "O", "CCC=O", "CCC(O)C#N"),
        (_STRECKER, imine, "NH2", "NH", "CCC=N", "CCC(N)C#N"),
    ):
        yield (
            name,
            source + ".[CH;D1;+0:3]#[N;D1;+0:4]>>[C:1]([" + group + ":2])[CH0:3]#[N:4]",
            f"[CX4;+0;!$(C([{group}])[!#6]):1]([{group};D1;+0:2])[C:3]#[N:4]"
            f">>[C:1]=[{bond}:2].[CH:3]#[N:4]",
            "Formal HCN addition via cyanide attack and proton transfer. Reversible; "
            "no stereochemical preference or conversion assumed.",
            (example, "C#N"), (product,),
        )
    # Both orientations of the diacid matter if just one terminus is labelled.
    aldehyde = "[CH;D2;+0;$(C-[#6]):1]=[O:2]"
    acid = "[C:4](=[O:5])[OH;D1;+0:6]"
    yield (
        _DOEBNER,
        aldehyde + ".[CH2;D2:3](" + acid + ")[C:7](=[O:8])[OH;D1;+0:9]"
        ">>[CH:1]=[CH:3][C:4](=[O:5])[OH:6].[O:8]=[C:7]=[OH0:9].[OH2:2]",
        "[CH;D2;$(C-[#6]):1]=[CH;D2:3]" + acid +
        ">>[CH:1]=O.[CH2:3]([C:4](=[O:5])[OH:6])C(=O)O",
        "Malonic acid, amine base and heat; neutral workup. Net condensation and "
        "decarboxylation. Water and CO2 shown; oxygen exchange not modelled.",
        ("CCC=O", "O=C(O)CC(=O)O"), ("CCC=CC(=O)O", "O=C=O", "O"),
    )
    # Test the actual ipso carbon against the activating groups.
    azine = _activated_ipso(*_AZINE_ACTIVATION)
    # An azine may also have an ortho/para ester or nitrile even when
    # the ring nitrogen is meta. Require both tests on the same ring.
    acceptor = "[$(C#N),$(C(=O)O[CX4])]"
    activated_azine = _activated_ipso(*_AZINE_SITES, *_acceptor_sites(acceptor, azine_only=True))
    yield (
        _AZINE_ALCOHOL,
        activated_azine + "-Cl.[OH;D1;+0:2]-[CX4;!H0;+0:3]>>[c:1]-[OH0:2]-[C:3]",
        activated_azine + "-!@[O;D2;+0:2]-[CX4;!H0;+0:3]>>[c:1]Cl.[OH:2]-[C:3]",
        "Alcohol and base; alkoxide displacement on an activated azine. Chloride salt omitted. "
        "Check competing sites, further substitution and ester exchange.",
        ("Clc1ccncc1", "CCO"), ("CCOc1ccncc1",),
    )
    fluoro = _activated_ipso(*_AZINE_SITES, *_acceptor_sites(_STRONG_ACCEPTOR))
    yield (
        _AZINE_AMMONIA,
        azine + "-[Cl;D1;+0:3].[NH3;D0;+0:2]>>[c:1]-[NH2:2].[ClH:3]",
        azine + "-[NH2;D1;+0:2]>>[c:1]Cl.[NH3:2]",
        "Excess free ammonia in aqueous medium. Ring N, nitro or cyano activates "
        "the ortho or para chloride. A free carboxylic acid forms an ammonium "
        "salt; use excess ammonia and acidify at workup. Avoid dehydrating "
        "conditions. HCl before acid capture. Check further substitution and "
        "hydrolysis of any tertiary amide under forcing conditions.",
        ("Clc1ccncc1", "N"), ("Nc1ccncc1", "Cl"),
    )
    yield (
        _ARYL_AMMONIA,
        fluoro + "-F.[NH3;D0;+0:2]>>[c:1]-[NH2:2]",
        fluoro + "-[NH2;D1;+0:2]>>[c:1]F.[NH3:2]",
        "Excess ammonia, heat as needed. Activated fluoride displacement; fluoride salt omitted. "
        "Multiple substitutions can compete; no site preference assigned.",
        ("N#Cc1ccc(F)cc1", "N"), ("N#Cc1ccc(N)cc1",),
    )
    sulfonamide = "S(=O)(=O)[N;X3;H0,H1;+0;$(N-[#6])]"
    alcohol_site = _activated_ipso(*_AZINE_SITES, *_acceptor_sites(_ARYL_ACCEPTOR),
                                   *_acceptor_sites("[CH]=O"),
                                   f"c1ccccc1-{sulfonamide}", f"c1ccc(-{sulfonamide})cc1")
    yield (
        _ARYL_ALCOHOL,
        alcohol_site + "-F.[OH;D1;+0:2]-[CX4;!H0;+0:3]>>[c:1]-[OH0:2]-[C:3]",
        alcohol_site + "-!@[O;D2;+0:2]-[CX4;!H0;+0:3]>>[c:1]F.[OH:2]-[C:3]",
        "Alcohol and base; alkoxide displaces fluoride on an activated ring. "
        "Fluoride salt omitted. Check reversible aldehyde addition, ester exchange and competing sites. "
        "A sulfonamide N-H can consume base, reduce ring activation and compete for arylation; "
        "allow for proton transfer and neutral workup. No site ranking.",
        ("N#Cc1ccc(F)cc1", "CCO"), ("CCOc1ccc(C#N)cc1",),
    )
    yield (
        _AZA_HYDRAZINE,
        azine + "-Cl.[NH2;D1;+0:2]-[NH2;D1;+0:3]>>[c:1]-[NH:2]-[NH2:3]",
        azine + "-[NH;D2;+0:2]-[NH2;D1;+0:3]>>[c:1]Cl.[NH2:2]-[NH2:3]",
        "Hydrazine, neutral workup. Net replacement of an activated chloride. "
        "HCl equivalent omitted. Further arylation and competing sites remain possible.",
        ("Clc1ccncc1", "NN"), ("NNc1ccncc1",),
    )
    yield (
        _AZA_AMINE,
        azine + "-Cl.[NH2;D1;+0:2]-[CX4:3]>>[c:1]-[NH:2]-[C:3]",
        azine + "-[NH;D2;+0:2]-[CX4:3]>>[c:1]Cl.[NH2:2]-[C:3]",
        "Primary alkylamine, base if needed, neutral workup. Nucleophilic aromatic "
        "substitution at a chloride activated by ring N, cyano or nitro. HCl equivalent omitted.",
        ("Clc1ccncc1", "CCN"), ("CCNc1ccncc1",),
    )
    secondary = "[NH;D2;+0;$(N([CX4])[CX4]):2]"
    yield (
        _AZA_SECONDARY,
        azine + "-Cl." + secondary + ">>[c:1]-[NH0:2]",
        azine + "-!@[N;D3;+0;$(N([CX4])[CX4]):2]>>[c:1]Cl.[NH:2]",
        "Secondary dialkylamine and base. Neutral product after substitution at an "
        "activated chloride; HCl equivalent omitted. Check competing sites.",
        ("Clc1ccccn1", "N1CCOCC1"), ("c1ccc(N2CCOCC2)nc1",),
    )
    phenyl = "[c:4]1[cH:5][cH:6][cH:7][cH:8][cH:9]1"
    yield (
        _ARYL_OBZ,
        f"[c:1]-[O;D2;+0:2]-!@[CH2:3]{phenyl}>>[c:1]-[OH:2].[CH3:3]{phenyl}",
        "[c:1]-[OH;D1;+0:2]>>[c:1]-[OH0:2]Cc1ccccc1",
        "Hydrogenolysis with H2 and Pd/C. Check reduction of other sites and catalyst "
        "compatibility. Phenolic form shown without tautomer ranking.",
        ("COc1ccc(OCc2ccccc2)cc1",), ("COc1ccc(O)cc1", "Cc1ccccc1"),
    )
    # The alcohol oxygen leaves with the phosphine; the incoming atom
    # belongs to the acidic partner in both substitutions.
    primary = "[CH2;D2;+0;$(C-[#6]);!$(C-[CX4;H0;D4]([#6])([#6])[#6]):1]"
    for name, donor, linked, example in (
        (_MITS_N, "[NH;D2;+0:2]", "[NH0:2]", "N"),
        (_MITS_O, "[OH;D1;+0:13]-[N;D3;+0:2]", "[OH0:13]-[N:2]", "ON"),
    ):
        start = primary + "-[OH;D1;+0]." + donor + _PHTHAL_RING
        product = primary + "-" + linked + _PHTHAL_RING
        reverse = primary + "-O." + donor + _PHTHAL_RING
        imide = example + "1C(=O)c2ccccc2C1=O"
        yield (
            name, start + ">>" + product, product + ">>" + reverse,
            "PPh3 and azodicarboxylate, dry THF. Backside displacement at an unhindered primary "
            "alcohol. Net substitution; phosphine oxide and reduced auxiliary omitted.",
            ("CCCO", imide), ("CCC" + imide,),
        )
    yield (
        _IMIDE_CLEAVAGE, _PHTHAL + ">>" + _PHTHAL_PRODUCTS,
        _PHTHAL_LINK + "-[NH2;D1;+0:2]>>[*:1]-[NH0:2]1C(=O)c2ccccc2C1=O",
        "Hydrazine in ethanol then neutral workup. Cleave both imide acyl–N bonds, "
         "retaining the alkyl–N or alkoxy–N bond; phthalhydrazide forms alongside. "
         "For a tert-butyl ester, limit hydrazine exposure and check for hydrazide formation.",
        ("CCCON1C(=O)c2ccccc2C1=O",), ("CCCON", "O=C1NNC(=O)c2ccccc21"),
    )
    yield (
        _THIENOIC,
        "[c;r5;$(c1sccc1):1]-[C;+0:2](=[O:3])[OH;D1;+0:4]>>[cH:1].[O:3]=[C:2]=[OH0:4]",
        "[cH;r5;$(c1sccc1):1]>>[cH0:1]C(=O)O",
        "Thermal protodecarboxylation of a thiophene acid alpha to sulfur. "
        "Check catalyst and heat compatibility; CO2 is a coproduct.",
        ("O=C(O)c1cccs1",), ("c1ccsc1", "O=C=O"),
    )
    yield (
        _AMMONIA,
        "[CX3;+0;!$(C(=O)[!#6]):1]=O.[NH3;D0;+0:2]>>[C:1]-[NH2:2]",
        "[CX4;H1,H2,H3;+0;!$(C([NH2])[!#6]):1]-[NH2;D1;+0:2]>>[C:1]=O.[NH3:2]",
        "Ammonia in excess, imine formation and reduction. Further alkylation and direct "
        "carbonyl reduction can compete. No face preference assigned.",
        ("CCC=O", "N"), ("CCCN",),
    )
    oxime = "[CX3;+0;!$(C(=N)[!#6]):1]=[N;D2;+0:2]-[OH;D1;+0:3]"
    yield (
        _OXIME_CAPTURE,
        "[CX3;+0;!$(C(=O)[!#6]):1]=[O:4].[NH2;D1;+0:2]-[OH;D1;+0:3]"
        ">>[C:1]=[NH0:2]-[OH:3].[OH2:4]",
        oxime + ">>[C:1]=O.[NH2:2]-[OH:3]",
        "Hydroxylamine, mildly acidic buffer. Net condensation; water shown, E/Z unresolved. "
        "With an aldehyde and an ordinary methyl or ethyl ester, limit hydroxylamine and "
        "check ester survival; basic or prolonged exposure can form a hydroxamic acid. "
        "For a remote free acid, buffer to maintain available hydroxylamine.",
        ("CCC=O", "NO"), ("CCC=NO", "O"),
    )
    yield (
        _OXIME_REDUCTION,
        oxime + ">>[C:1]-[NH2:2].[OH2:3]",
        "[CX4;H1,H2,H3;+0;!$(C([NH2])[!#6]):1]-[NH2;D1;+0:2]>>[C:1]=[NH0:2]O",
        "LiAlH4 then aqueous workup. Net C=N reduction and N–O cleavage. "
        "Water represents the oxygen after workup; no face preference.",
        ("CCC=NO",), ("CCCN", "O"),
    )
    # Neutral carbon-bound sulfur only. Exclude thioesters and aromatic
    # sulfur, but allow a nonaromatic sulfide attached to an aromatic ring.
    sulfide = "[S;X2;H0;+0;$(S(-[#6])-[#6]);!$(SC=[O,S]):1]"
    sulfoxide = "[S;X3;H0;+0;$(S(-[#6])-[#6]);!$(SC=[O,S]):1]"
    sulfone = "[S;X4;H0;+0;$(S(-[#6])-[#6]);!$(SC=[O,S]):1]"
    yield (
        _SULFOXIDE, sulfide + ">>[S:1]=O", sulfoxide + "=O>>[S:1]",
        "One oxygen transfer to a thioether. Further oxidation can compete; sulfur configuration unresolved.",
        ("CCSC",), ("CCS(C)=O",),
    )
    yield (
        _SULFONE, sulfide + ">>[S:1](=O)=O", sulfone + "(=O)=O>>[S:1]",
        "Net two oxygen transfers with sufficient oxidant via a sulfoxide. Check other oxidizable groups.",
        ("CCSC",), ("CCS(C)(=O)=O",),
    )
    yield (
        _FURTHER_OXIDATION, sulfoxide + "=[O:2]>>[S:1](=[O:2])=O", sulfone + "(=[O:2])=O>>[S:1]=[O:2]",
        "Further oxygen transfer to a sulfoxide. Ordinary sulfone oxygens are equivalent.",
        ("CCS(C)=O",), ("CCS(C)(=O)=O",),
    )
    # Both orientations are intentional: either oxygen can survive the net
    # dehydration. An isotope can make the two outcomes distinguishable.
    yield (
        _OXADIAZOLE,
        "[#6:1]-[CX3;!R:2](=[O:3])-[NH;D2;+0:4]-[NH;D2;+0:5]-[CX3;!R:6](=O)-[#6:7]"
        ">>[#6:1]-[c:2]1:[nH0:4]:[nH0:5]:[c:6](-[#6:7]):[o:3]:1",
        "[#6:1]-!@[c:2]1:[n;D2;+0:4]:[n;D2;+0:5]:[c:6](-!@[#6:7]):[o:3]:1"
        ">>[#6:1]-[C:2](=[O:3])-[NH:4]-[NH:5]-[C:6](=O)-[#6:7]",
        "Cyclodehydration of an open 1,2-diacylhydrazine; net loss of water. "
        "Check compatibility with the dehydrating reagent; oxygen retention is unranked.",
        ("CC(=O)NNC(=O)CC",), ("Cc1nnc(CC)o1",),
    )
    benzyl = "[CH2]c1[cH][cH][cH][cH][cH]1"
    amine = "[NX3;+0;!$(N[!#6]);!$(N[C,S,P]=[O,S]):1]"
    # Only unsubstituted diphenylmethyl; the two rings travel with the methine.
    phenyl = "c1[cH][cH][cH][cH][cH]1"
    yield (
        _NBH,
        f"[CX4:2]-{amine}-!@[CH;D3;+0;$([CH]({phenyl}){phenyl}):3]"
        ">>[C:2][N:1].[CH2:3]",
        "[CX4:2]-[NX3;H1,H2;+0;!$(N[!#6]);!$(N[C,S,P]=[O,S]):1]"
        ">>[C:2][N:1]C(c1ccccc1)c1ccccc1",
        "Hydrogenolysis with H2 and Pd/C. Neutral amine and diphenylmethane shown. "
        "Check other reducible groups and catalyst compatibility.",
        ("CCN(C)C(c1ccccc1)c1ccccc1",), ("CCNC", "c1ccc(Cc2ccccc2)cc1"),
    )
    yield (
        _NBZ,
        f"[CX4:2]-{amine}-!@{benzyl}>>[C:2]-[N:1]",
        "[CX4:2]-[NX3;H1,H2;+0;!$(N[!#6]);!$(N[C,S,P]=[O,S]):1]>>[C:2]-[N:1]Cc1ccccc1",
        "Hydrogenolysis of one exocyclic N-benzyl group; neutral amine shown, toluene omitted. "
        "Benzylic C–N bonds within a ring may also cleave.",
        ("CCNCc1ccccc1",), ("CCN",),
    )
    yield (
        _NBZ2,
        f"[CX4:2]-{amine}(-!@{benzyl})-!@{benzyl}>>[C:2]-[NH2:1]",
        "[CX4:2]-[NH2;D1;+0:1]>>[C:2]-[NH0:1](Cc1ccccc1)Cc1ccccc1",
        "Complete hydrogenolysis of two benzyl groups on one nitrogen. "
        "Two toluene molecules omitted; partial cleavage may occur.",
        ("CCN(Cc1ccccc1)Cc1ccccc1",), ("CCN",),
    )
    # Explicit H and charge changes also apply to bracketed isotope labels.
    acid = "[CH;D1;+0:2]#[N;D1;+0:3]"
    ion = "[C-;D1;H0:2]#[N;D1;+0:3]"
    yield (
        _CN_ACTIVATION, acid + ">>[C-;H0:2]#[N:3]", ion + ">>[CH;+0:2]#[N:3]",
        "Formal acid-base step with an external base; conjugate acid and counterion omitted.",
        ("C#N",), ("[C-]#N",),
    )
    # A rigid bridge or a second heteroatom on the leaving-group carbon
    # is outside the ordinary alkyl SN2 model. Keep remote sites eligible.
    backside = "[C@;X4;!H0;+0;R0,R1;!$(C([!#6;!#1])[!#6;!#1]);!$([C][CX4]([#6])([#6])[#6]):1]"
    yield (
        _CN_SULFONATE,
        backside + "-!@[O;D2;+0:4][S;D4;+0:5](=[O:6])(=[O:7])[#6:8]." + ion
        + ">>[C@@:1][C;+0;H0:2]#[N:3].[O-:4][S:5](=[O:6])(=[O:7])[*:8]",
        backside + "-[C;D2;+0:2]#[N;D1;+0:3]>>[C@@:1]OS(=O)(=O)C.[C-;H0:2]#[N:3]",
        "Cyanide displaces an alkyl sulfonate from behind; elimination can compete. "
        "Sulfonate ion shown, Na/K spectator omitted. Reverse proposal uses a mesylate.",
        ("CCOS(C)(=O)=O", "[C-]#N"), ("CCC#N", "CS(=O)(=O)[O-]"),
    )
    for name, center, leaving, scope, substrate, target in (
        (_CN_ALKYL, backside, "[Cl,Br,I]",
         "Carbon attack by cyanide at an accessible alkyl halide; SN2 inversion. Elimination may compete.",
         "CCBr", "CCC#N"),
        (_CN_ARYL, "[c:1]", "[Br,I]",
         "Metal-mediated aryl cyanation with a cyanide donor; catalyst compatibility requires review.",
         "Brc1ccccc1", "N#Cc1ccccc1"),
    ):
        attached = "[C@@:1]" if name == _CN_ALKYL else "[c:1]"
        nitrile = "[C;D2;+0:2]#[N;D1;+0:3]"
        yield (
            name, f"{center}{leaving}.{ion}>>{attached}-[C;+0;H0:2]#[N:3]",
            f"{center}-{nitrile}>>{attached}Br.[C-;H0:2]#[N:3]",
            scope + " Halide and any Na/K spectator ion omitted.", (substrate, "[C-]#N"), (target,),
        )
    # An endocyclic amide, not an imide, carbamate or exocyclic amide.
    backbone = "[CX3;R1;$([C](=O)[#6]):2]"
    nitrogen = "R1;r5,r6,r7;+0:1"
    alkyl = "[CX4;H2,H3;+0;!$([CH2][CX4;H0]);!$([CH2]([!#6])([!#6])):4]"
    yield (
        _LACTAM,
        f"{backbone}@[NH;{nitrogen}]@[CX4,c:3].{alkyl}[Cl,Br,I]"
        ">>[C:2]-[NH0:1](-[C:4])-[*:3]",
        f"{backbone}@[N;H0;{nitrogen}](-!@{alkyl})@[CX4,c:3]"
        ">>[C:2]-[NH:1]-[*:3].[C:4]Br",
        "Deprotonate the N-H lactam, then add methyl or unhindered primary alkyl halide. "
        "N-alkylation candidate only; O-alkylation and enolate chemistry can compete.",
        ("O=C1CCCN1", "CCBr"), ("CCN1CCCC1=O",),
    )
    # S1, C2 and N3 come from thiourea. The ketone carbonyl carbon
    # becomes C4, the halogen-bearing carbon C5 (map numbers 2 and 1).
    halo_ketone = (
        "[C;X4;H1,H2;+0;!R,r5,r6,r7;!$([CH]([!#6])([!#6])):1]([Cl,Br])"
        "-[CX3;+0;$([C](=O)([#6])[#6]):2]=O."
    )
    yield (
        _THIOAMIDE,
        halo_ketone + "[S;X1;+0:3]=[C;X3;+0:4]([NH2;D1;+0:5])-[#6:6]"
        ">>[s:3]1:[c:4](-[*:6]):[nH0:5]:[c:2]:[c:1]:1",
        "[s;D2:3]1:[c:4](-[#6:6]):[n;D2;+0:5]:[c;D3;$([c]-[#6]):2]:[c:1]:1"
        ">>[C:1](Br)-[C:2]=O.[S:3]=[C:4]([NH2:5])-[*:6]",
        "Primary thioamide and alpha-bromo or alpha-chloro ketone; neutral workup. "
        "The thioamide substituent goes to C2. Water and HX omitted.",
        ("CC(=O)CBr", "CC(N)=S"), ("Cc1csc(C)n1",),
    )
    yield (
        _THIAZOLE,
        halo_ketone + "[S;X1;+0:3]=[C;X3;+0:4]([NH2;D1;+0:5])[NH2;D1;+0:6]"
        ">>[s:3]1:[c:4](-[NH2:6]):[nH0:5]:[c:2]:[c:1]:1",
        "[s;D2:3]1:[c:4](-[NH2;D1;+0:6]):[n;D2;+0:5]:[c;D3;$([c]-[#6]):2]:[c:1]:1"
        ">>[C:1](Br)-[C:2]=O.[S:3]=[C:4]([NH2:5])[NH2:6]",
        "Thiourea and an alpha-bromo or alpha-chloro ketone; neutral product after basic workup. "
        "Net sulfur substitution, nitrogen cyclization and dehydration; water and HX omitted.",
        ("CC(=O)CBr", "NC(N)=S"), ("Cc1csc(N)n1",),
    )
    # Keep the alcohol oxygen. Require the whole unsubstituted auxiliary on
    # removal so a substituent on its aromatic ring cannot silently disappear.
    alcohol = "[$([CH2;X4;+0]-[CX4;+0]):1]-[OH;D1;+0:2]"
    carbonate = "[$([CH2;X4;+0]-[CX4;+0]):1]-[O;X2;+0:2]-C(=O)O"
    for group, tail, query, removal in (
        ("Cbz", "Cc1ccccc1", "[CH2]c1[cH][cH][cH][cH][cH]1",
         "Hydrogenolysis over Pd/C; check competing reductions"),
        ("Fmoc", "CC1c2ccccc2-c2ccccc21",
         "[CH2][CH]1c2[cH][cH][cH][cH]c2-c2[cH][cH][cH][cH]c21",
         "Piperidine-promoted elimination; check base sensitivity"),
    ):
        install = alcohol + ">>[C:1][O:2]C(=O)O" + tail
        remove = carbonate + query + ">>[C:1][OH:2]"
        protected = ("CCOC(=O)O" + tail,)
        yield (
            group + " alcohol protection", install, remove,
            group + " chloride and base; primary alcohol with saturated adjacent carbon. "
            "Chloroformate treated as a reagent.",
            ("CCO",), protected,
        )
        yield (
            group + " alcohol deprotection", remove, install,
            removal + ". Primary alkyl carbonate only; decarboxylation releases the alcohol.",
            protected, ("CCO",),
        )

    # Amine addition to the central carbon, then proton transfer. The aryl
    # versus alkyl constraint fixes which nitrogen came from which partner.
    for product, donor, atom in (("urea", "isocyanate", "O"), ("thiourea", "isothiocyanate", "S")):
        end = f"[{atom};X1;+0:3]"
        yield (
            "aryl alkyl " + product + " formation",
            f"[N;X2;+0;$(N-c):1]=[C;X2;+0:2]={end}.[NH2;D1;+0;$(N-[CX4]):4]"
            f">>[NH:1][C:2](=[{atom}:3])[NH:4]",
            f"[NH;D2;+0;$(N-c):1]-!@[C;X3;+0:2](={end})-!@[NH;D2;+0;$(N-[CX4]):4]"
            f">>[N:1]=[C:2]=[{atom}:3].[NH2:4]",
            f"Aryl {donor} plus primary alkylamine under dry conditions; check competing nucleophiles.",
            (atom + "=C=Nc1ccccc1", "CCN"),
            (f"CCNC(={atom})Nc1ccccc1",),
        )

    yield (
        "diaryl sulfide coupling",
        "[c;+0:1]-[Br;X1;+0].[SH;D1;+0;$(S-c):2]>>[c:1]-[S:2]",
        "[c;+0:1]-!@[S;X2;+0:2]-[c;+0:3]>>[c:1]Br.[SH:2]-[c:3]",
        "Copper catalyst, ligand and base; aryl bromide and arenethiol. "
        "Disulfide formation can compete; either disconnection is a proposal.",
        ("Brc1ccccc1", "Sc1ccccc1"), ("c1ccc(Sc2ccccc2)cc1",),
    )


def _advanced_restrictions():
    amine = "[NX3;!H0;+0;!$(N[C,S,P]=[O,S])]"
    nonester = "[C;!$(C(-[#6])(=O)-!@O[CH3]);!$(C(-[#6])(=O)-!@O[CH2][CH3]);!$(C(=O)[OH])]=O"
    competitors = {
        "free amine": amine, "free thiol": "[SH]", "multiple hydroxyls": "[OH].[OH]",
        "acyl chloride": "C(=O)Cl",
    }
    addition = {
        "competing hydroxy group": "[OH]", "free thiol": "[SH]",
        "multiple amines": f"{amine}.{amine}",
        "multiple heterocumulenes": "N=C=[O,S].N=C=[O,S]",
        "amine on electrophile": f"N=C=[O,S].{amine}",
        "acyl chloride": "C(=O)Cl",
    }
    fmoc = "C(=O)OCC1c2ccccc2-c2ccccc21"
    hydrogenolysis = {
        "unsaturation": "[$(C=C),$(C#C)]", "nitro group": "[N+](=O)[O-]",
        "aryl bromide or iodide": "c[Br,I]",
    }
    debenzylation = {
        **hydrogenolysis, "benzyl oxygen group": "O[CH2]c",
        "multiple benzylated nitrogens": "N[CH2]c.N[CH2]c",
        "nitrile": "C#N", "aldehyde or ketone": "[CX3;H1,$([C]([#6])[#6])]=O",
    }
    hydrogenolysis["benzyl ether or N-benzyl group"] = "[C;X4][O,N][CH2]c"
    alkyl_halides = "[CX4][Cl,Br,I].[CX4][Cl,Br,I]"
    from ._ring_extensions import _restrictions
    from . import _isoxazole_routes, _thp_routes
    sulfonyl_competitors = {"free amine": "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]",
                            "free thiol": "[SH]", "acyl halide": "C(=O)[Cl,Br]",
                            "multiple sulfonyl sites": "[#6]S(=O)(=O)[OH,Cl].[#6]S(=O)(=O)[OH,Cl]"}
    return {
        **_restrictions(),
        **_isoxazole_routes._restrictions(),
        **_alcohol_donors._restrictions(),
        **_ester_release._restrictions(),
        **_azine_routes._restrictions(),
        **_couplings445._restrictions(),
        **_hydrolysis445._restrictions(),
        **_carboxylate449._restrictions(),
        **_nhs_activation._restrictions(),
        **_anhydride_opening._restrictions(),
        **_iodide_exchange._restrictions(),
        **_acyl_transfer452._restrictions(),
        **_paired_redox._restrictions(),
        **_phenol_arylation._restrictions(),
        **_aryl_thiol453._restrictions(),
        **_aryl_sulfur505._restrictions(),
        **_partners506._restrictions(),
        **_phenol507._restrictions(),
        **_indole507._restrictions(),
        **_acrylate508._restrictions(),
        **_vinyl508._restrictions(),
        **_pyrimidinone508._restrictions(),
        **_azole509._restrictions(),
        **_annulation509._restrictions(),
        **_diol509._restrictions(),
        **_partners510._restrictions(),
        **_partners511._restrictions(),
        **_partners512._restrictions(),
        **_diol513._restrictions(),
        **_methyl513._restrictions(),
        **_carbonyl514._restrictions(),
        **_amic514._restrictions(),
        **_arene515._restrictions(),
        **_heterohalogen515._restrictions(),
        **_capture516._restrictions(),
        **_oxygen517._restrictions(),
        **_ethers518._restrictions(),
        **_hydroxy_acid523._restrictions(),
        **_dealkylation524._restrictions(),
        **_malonyl526._restrictions(),
        **_sulfonylurea529._restrictions(),
        **_aryl531._restrictions(),
        **_furan533._restrictions(),
        **_chalcone535._restrictions(),
        **_pyridone536._restrictions(),
        **_diimide537._restrictions(),
        **_aromatic_n453._restrictions(),
        **_thiolate454._restrictions(),
        **_heteroaryl454._restrictions(),
        **_ordered_transfer455._restrictions(),
        **_sulfinimine456._restrictions(),
        **_mannich456._restrictions(),
        **_phosphoramidate457._restrictions(),
        **_aminomethyl458._restrictions(),
        **_anhydride459._restrictions(),
        **_donor_roles461._restrictions(),
        **_transfer466._restrictions(),
        **_ring466._restrictions(),
        **_nitrile467._restrictions(),
        **_closures467._restrictions(),
        **_heterocycles468._restrictions(),
        **_partners468._restrictions(),
        **_condensations468._restrictions(),
        **_nitrogen469._restrictions(),
        **_snar469._restrictions(),
        **_aromatic469._restrictions(),
        **_assembly470._restrictions(),
        **_closures474._restrictions(),
        **_pyrazoles479._restrictions(),
        **_substitution479._restrictions(),
        **_benzylic479._restrictions(),
        **_donors479._restrictions(),
        **_thiourea480._restrictions(),
        **_aminoalcohol480._restrictions(),
        **_transfer480._restrictions(),
        **_azine481._restrictions(),
        **_sulfur481._restrictions(),
        **_donors481._restrictions(),
        **_oxadiazolone487._restrictions(),
        **_sulfonyl487._restrictions(),
        **_carbamate487._restrictions(),
        **_azole487._restrictions(),
        **_diesters488._restrictions(),
        **_cyclic488._restrictions(),
        **_phenoxy488._restrictions(),
        **_peracid489._restrictions(),
        **_isoxazoline489._restrictions(),
        **_sulfonyl489._restrictions(),
        **_sulfonyl491._restrictions(),
        **_nitrile493._restrictions(),
        **_amines494._restrictions(),
        **_fluoride495._restrictions(),
        **_formyl496._restrictions(),
        **_aryl500._restrictions(),
        **_capture501._restrictions(),
        **_capture501._reduction_blocks(),
        **_protection501._restrictions(),
        **_hetero501._restrictions(),
        **_release502._restrictions(),
        **_capture503._restrictions(),
        **_hydrazine503._restrictions(),
        **_nitrogen504._restrictions(),
        **_auxiliary504._restrictions(),
        **_haloamide502._restrictions(),
        **_secondary502._restrictions(),
        **_lactam502._restrictions(),
        **_dihalide502._restrictions(),
        **_halogen502._restrictions(),
        **_acyl_partners._restrictions(),
        **_annulations._restrictions(),
        **_diol_masks._restrictions(),
        **_site_closures._restrictions(),
        **_paired_condensation._restrictions(),
        **_azole_substitution._restrictions(),
        **_pyrrole_benzylation._restrictions(),
        **_primary_transfer._restrictions(),
        **_imide_transfer._restrictions(),
        **_stock_condensations._restrictions(),
        **_pyridone_transfer._restrictions(),
        **_cyclic_ethers._restrictions(),
        **_fused_lactam._restrictions(),
        **_triazole_transfer._restrictions(),
        **_nitrogen_donors._restrictions(),
        **_pyrrole_acylation._restrictions(),
        **_fischer_indole._restrictions(),
        **_urea_arylation._restrictions(),
        **_dichloride_annulation._restrictions(),
        **_formyl_transfer._restrictions(),
        **_epoxide_transfer._restrictions(),
        **_aldoxime_ethers._restrictions(),
        **_fluoroacyl._restrictions(),
        **_sulfur_donors._restrictions(),
        **_nitrogen_assembly._restrictions(),
        **_oxalate_routes._restrictions(),
        **_benzylic_ketone._restrictions(),
        **_quinazoline._restrictions(),
        **_aminouracil._restrictions(),
        **_allyl_phenols._restrictions(),
        **_gould_jacobs._restrictions(),
        **_stock_extensions._restrictions(),
        **_partner_capture._restrictions(),
        _BENZOXAZOLE: {
            "charged species": "[!+0]", "multiple OH sites": "[OH].[OH]",
            "multiple amino sites": "[NH2].[NH2]", "additional NH or SH": "[NH,nH,SH]",
            "amino acid": "[NH2].C(=O)[OH]", "free tertiary amine": "[NX3;!$(NC=O);H0]",
            "other amide": "C(=O)([#6])N", "anhydride": "C(=O)OC(=O)",
            "reactive carbonyl": "[$([CH]=O),$([#6]C(=O)[#6]),$(C(=O)[Cl,Br,I])]",
            "epoxide or alkyl halide": "[$([O;r3]),$([CX4][Cl,Br,I])]",
        },
        _PROPIOLATE: {
            "charged group": "[!+0]", "free hydroxyl": "[OH]",
            "second carbonyl": "C=O.C=O", "other alkyne on aldehyde": "[CH]=O.C#C",
            "peroxide": "OO", "epoxide": "[O;r3]",
            "nitrogen functionality": "[N,n]", "sulfur functionality": "[S,s]",
        },
        **_acyl_discovery._restrictions(),
        "aryl methyl ether cleavage": {
            "acid-sensitive enamine": "[NX3;!$(NC=O)]-C=C",
        },
        **_explicit_transfers._restrictions(),
        **_amidoxime._restrictions(),
        **_amidoxime_anhydrides._restrictions(),
        **_thiocarbonyl._restrictions(),
        **_reduction_extent._restrictions(),
        **_thp_routes._restrictions(),
        _BIS_HALIDE: {"multiple amines": f"{amine}.{amine}", "free hydroxyl": "[OH]",
                      "thiol": "[SH]", "acyl halide": "C(=O)[Cl,Br]", "aldehyde": "[CH]=O",
                      "additional halide": alkyl_halides + ".[CX4][Cl,Br,I]"},
        _PHTHALIC: {"additional acid": "C(=O)[OH].C(=O)[OH].C(=O)[OH]", "free amine": amine,
                    "alcohol": "[CX4][OH]", "phenol": "c[OH]"},
        _FORMAMIDE_IMIDE: {"free amine": amine, "hydroxyl": "[OH]", "acyl halide": "C(=O)[Cl,Br]",
                           "additional carbonyl": "C=O.C=O.C=O"},
        _IMIDE_REDUCTION: {"additional carbonyl": "C=O.C=O.C=O", "nitrile": "C#N",
                           "nitro": "[N+](=O)[O-]", "alkyl halide": "[CX4][Cl,Br,I]",
                           "epoxide": "[O;r3]", "sulfur oxide": "S=O"},
        _KETONE_ACYL: {
            "protic site": "[OH,SH,NH,NH2,nH]", "aldehyde": "[CH]=O",
            "multiple carbonyls": "C=O.C=O", "alkyl halide": "[CX4][Cl,Br,I]",
            "acyl halide": "C(=O)[Cl,Br]", "competing nitrile": "C#N",
        },
        **{name: {
            "acyl halide": "C(=O)[Cl,Br]", "aldehyde": "[CH]=O",
            "ester or acid": "C(=O)O", "alkyl halide": "[CX4][Cl,Br,I]",
            "additional carbonyl": "C=O.C=O.C=O" if name in (_DIKETONE_RING, _C4_RING) else "C=O",
        } for name in (_DIKETONE_RING, _C4_RING, _DINITRILE_RING)},
        _KETONITRILE_RING: {
            "additional carbonyl": "C=O.C=O", "additional nitrile": "C#N.C#N",
            "alkyl halide": "[CX4][Cl,Br,I]", "competing hydrazine": "NN.NN",
            "conjugated enone": "C=CC=O", "acyl hydrazide": "C(=O)NN",
        },
        _ALKYNE_RELEASE: {
            "base-sensitive carbonyl": "C=O", "alkyl halide": "[CX4][Cl,Br,I]",
            "epoxide": "[O;r3]", "sulfonyl halide": "S(=O)(=O)[Cl,Br]",
        },
        _BENZYLIC_HYDROGENOLYSIS: {**debenzylation, "aryl chloride": "cCl",
                                   "multiple nonfluorine halides": "[Cl,Br,I].[Cl,Br,I]",
                                   "sulfur": "[#16]", "N-benzyl group": "N[CH2]c",
                                   "benzhydryl amine": "N[CH](c)c"},
        _GASSMAN: {"multiple amines": f"{amine}.{amine}", "free hydroxyl": "[OH]",
                   "competing sulfur": "[#16;!$([S]([CH3])[CH3])]", "alkene": "C=C",
                   "other amine": "[NX3;H0,H1;+0;!$(N[C,S,P]=[O,S])]",
                   "ortho or para alkoxy": "[$(Nc1ccccc1O[#6]),$(Nc1ccc(O[#6])cc1)]"},
        _DESULFURIZE: {**debenzylation, "additional sulfur": "[#16].[#16]",
                       "aryl chloride": "cCl", "alkyl halide": "[CX4][Cl,Br,I]"},
        _NBH: {**debenzylation, "competing N-benzyl group": "N[CH2]c",
               "multiple benzhydryl groups": "N[CH](c)c.N[CH](c)c",
               "two benzhydryl groups on one nitrogen": "c[CH](c)N[CH](c)c"},
        _AUX_RELEASE: {"competing aldehyde or ketone": "[CX3;H1,$(C([#6])[#6])]=O",
                       "ester or acid": "[#6]C(=O)O", "acyl halide": "C(=O)[Cl,Br]",
                       "another acyl auxiliary": f"{_ACYL_AUX}.{_ACYL_AUX}"},
        **{name: {"free acid": "[C,S](=O)[OH]", "acyl halide": "C(=O)[Cl,Br]",
                  "alkyl halide": "[CX4][Cl,Br,I]", "multiple hydroxyls": "[OH].[OH]",
                  "free amine": amine, "free thiol": "[SH]",
                  **({"sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
                      "other activated halide on aryl sulfonamide":
                          _activated_ipso("c1ccccc1-S(=O)(=O)N", "c1ccc(-S(=O)(=O)N)cc1") + "-[Cl,Br,I]"}
                     if name == _ARYL_ALCOHOL else {})}
           for name in (_ARYL_ALCOHOL, _AZINE_ALCOHOL, "SNAr methoxylation")},
        **{name: {"competing carbonyl": (
                      "[C;!$(C(=O)([OH])[#6]);!$(C(=O)([#6])-[NH0;D3](-[CX4])-[CX4])]=O"
                      if name == _AZINE_AMMONIA else "C=O"),
                  "alkyl halide": "[CX4][Cl,Br,I]",
                  "sulfonyl chloride": "S(=O)(=O)Cl", "epoxide": "[O;r3]"}
           for name in (_ARYL_AMMONIA, _AZINE_AMMONIA, "SNAr amination")},
        _OXIME_CAPTURE: {"acyl halide": "C(=O)[Cl,Br]", "alkyl halide": "[CX4][Cl,Br,I]",
                         "competing carbonyls": f"{nonester}.{nonester}",
                         "potential cyclic oxime ester": "[CH](=O)~*~C(=O)O",
                         "potential six-membered closure": "[CH](=O)~*~*~C(=O)O",
                         "ketone with another carbonyl": "[#6]C(=O)[#6].[C;!$(C(=O)[OH])]=O",
                         "nearby keto acid": "[$(O=C-C(=O)[OH]),$(O=C-C-C(=O)[OH]),$(O=C-C-C-C(=O)[OH])]",
                         "additional carbonyl": "C=O.C=O.C=O", "nitrile": "C#N"},
        _OXIME_REDUCTION: {"carbonyl": "C=O", "nitrile": "C#N", "nitro": "[N+](=O)[O-]",
                           "alkyl halide": "[CX4][Cl,Br,I]", "multiple imines": "C=N.C=N",
                           "epoxide": "[O;r3]"},
        _AZA_HYDRAZINE: {"competing carbonyl": "C=O", "alkyl halide": "[CX4][Cl,Br,I]",
                         "sulfonyl chloride": "S(=O)(=O)Cl", "nitrile": "C#N"},
        **{name: {"multiple hydroxyls": "[OH].[OH]", "free amine": amine,
                  "free thiol": "[SH]", "acyl halide": "C(=O)[Cl,Br]",
                  "multiple sulfonyl chlorides": "S(=O)(=O)Cl.S(=O)(=O)Cl"}
           for name in (_O_SULFONYL, *_SULFAMATE_STEPS)},
        _PYRAZOLE_CHLORINATION: {"alkene": "C=C", "alkyne": "C#C", "thioether": "[S;X2]",
                                 "free thiol": "[SH]", "multiple amines": f"{amine}.{amine}"},
        _BENZOTHIAZOLE: {"multiple amines": f"{amine}.{amine}", "alkene": "C=C", "alkyne": "C#C",
                         "oxidizable sulfur": "[#16;+0]", "phenol": "c[OH]", "hydrazine": "NN"},
        **{name: {"multiple thiols": "[SH].[SH]", "free amine": amine,
                  "competing sulfonyl halide": "S(=O)(=O)[Cl,Br,I]",
                  "acyl halide": "C(=O)[Cl,Br]", "multiple alkyl halides": alkyl_halides,
                  "free acid": "[C,S](=O)[OH]", "epoxide": "[O;r3]"}
           for name in (_ARYL_THIOETHER, _ALKYL_THIOETHER)},
        _AMINE_ANHYDRIDE: {"multiple free amines": f"{amine}.{amine}", "free thiol": "[SH]",
                           "acyl halide": "C(=O)[Cl,Br]", "free hydroxyl": "[OH]"},
        _ALCOHOL_SOCL2: {**competitors, "primary amide": "C(=O)[NH2]", "free acid": "[C,S](=O)[OH]"},
        _URACIL_ALKYL: {"multiple alkyl halides": alkyl_halides, "free acid": "[C,S](=O)[OH]",
                        "acyl halide": "C(=O)[Cl,Br]", "thiol": "[SH]", "phenol": "c[OH]",
                        "multiple free amines": f"{amine}.{amine}", "nitroso or oxime": "[$(N=O),$(C=N[OH])]"},
        _C5_NITROSO: {"multiple amines": f"{amine}.{amine}", "thiol": "[SH]", "alkene": "C=C"},
        _NITROSO_REDUCTION: {"nitro group": "[N+](=O)[O-]", "azo group": "N=N",
                             "multiple nitroso groups": "N=O.N=O"},
        _BENZOTHIOPHENE: {"multiple acetals": "[CH](O)O.[CH](O)O", "free amine": amine,
                          "nitro group": "[N+](=O)[O-]", "sulfoxide or sulfone": "S=O"},
        _NBS_METHYL: {"alkene": "C=C", "alkyne": "C#C", "free amine": amine,
                      "phenol": "c[OH]", "sulfide or thiol": "[S;X2]", "aldehyde": "[CH]=O",
                      "other benzylic C-H": "c[CH,CH2;X4]"},
        _DMP_MASK: {"multiple amines": f"{amine}.{amine}", "aldehyde": "[CH]=O",
                    "acid-sensitive acetal": "[CX4]([O;D2])[O;D2]", "acyl halide": "C(=O)[Cl,Br]"},
        _DMP_RELEASE: {"competing carbonyl": "[CX3;H1,$(C([#6])[#6])]=O",
                       "nitrile": "C#N", "acyl halide": "C(=O)[Cl,Br]",
                       "multiple masks": "n1c([CH3])ccc1[CH3].n1c([CH3])ccc1[CH3]"},
        _VINYL_ETHER: {"multiple vinyl ethers": "[CH2]=[CH]O.[CH2]=[CH]O",
                       "acid-sensitive acetal": "[CX4]([O;D2])[O;D2]",
                       "acyl or sulfonyl chloride": "[C,S](=O)Cl", "epoxide": "[O;r3]"},
        **{name: {"free acid": ("S(=O)[OH]" if name == "halide to nitrile" else "[C,S](=O)[OH]"),
                  "acyl halide": "C(=O)[Cl,Br]",
                  "aldehyde susceptible to cyanohydrin formation": "[CH]=O"}
           for name in (_CN_ALKYL, _CN_SULFONATE, "halide to nitrile", "sulfonate to nitrile")},
        _SULFONYL: {**sulfonyl_competitors, "competing hydroxyl": "[OH]~[#6]",
                    "primary amide": "C(=O)[NH2]"},
        _SULFONAMIDE: {**sulfonyl_competitors, "alkyl halide": "[CX4][Cl,Br,I]",
                       "epoxide": "[O;r3]"},
        **{name: {"multiple free amines": f"{amine}.{amine}", "acyl halide": "C(=O)[Cl,Br]",
                  "competing thioamide": "C(=S)N",
                  "multiple sulfonyl chlorides": "S(=O)(=O)Cl.S(=O)(=O)Cl"}
           for name in (_SULFONYL_PRIMARY, _SULFONYL_SECONDARY)},
        **{name: {"an acyl cyanide susceptible to acyl substitution": "C(=O)C#N"}
           for name in (_AMMONIA, _NH_IMINE, _HCN_ADDITION)},
        _DOEBNER: {"multiple aldehydes": "[CH]=O.[CH]=O", "free amine": amine},
        # Exocyclic alkylamino groups conjugated to an electron-poor azine
        # can remain on the electrophile. A second free alkylamine on the
        # nucleophile still precludes site-specific coupling.
        **{name: {"multiple free amines":
                  f"[NX3;!H0;+0;!$(N[C,S,P]=[O,S]);!$([NH](-[CX4])-c1n[c,n][c,n][c,n][c,n]1)].{amine}",
                  "acyl halide": "C(=O)[Cl,Br]", "sulfonyl halide": "S(=O)(=O)[Cl,Br]",
                  "alkyl halide": "[CX4][Cl,Br,I]"} for name in (_AZA_AMINE, _AZA_SECONDARY)},
        _ARYL_OBZ: {**hydrogenolysis, "aryl chloride": "cCl",
                    "multiple benzyl ethers": "O[CX4]c.O[CX4]c", "nitrile": "C#N",
                    "aldehyde or ketone": "[CX3;H1,$([C]([#6])[#6])]=O"},
        **{name: {"multiple hydroxyls": "[OH].[OH]", "free amine": amine,
                  "free thiol": "[SH]"} for name in (_MITS_N, _MITS_O)},
        _IMIDE_CLEAVAGE: {"aldehyde or ketone": "[CX3;H1,$([C]([#6])[#6])]=O",
                          "nitrile susceptible to hydrazine": "C#N",
                          "activated azine halide": _activated_ipso(*_AZINE_ACTIVATION) + "-[F,Cl,Br]",
                          "ester or acyl halide": "[C;!$(C(-[#6])(=O)OC([CH3])([CH3])[CH3])](=O)[O,Cl,Br]",
                          "epoxide": "[O;r3]",
                          "alkyl bromide or iodide": "[CX4][Br,I]",
                          "multiple imides": "N1C(=O)c2ccccc2C1=O.N1C(=O)c2ccccc2C1=O"},
        _THIENOIC: {"multiple carboxylic acids": "C(=O)[OH].C(=O)[OH]"},
        _NBZ: {**debenzylation, "multiple benzyl groups": "c[CH2]-!@N-!@[CH2]c",
               "benzylic halide": "c[CX4][Cl,Br,I]"},
        _NBZ2: {**debenzylation, "three benzyl groups": "c[CH2]N([CH2]c)[CH2]c"},
        _LACTAM: {
            "protic group": "[OH,SH]",
            "free amine": amine,
            "multiple amide NH groups": "[NH]C(=O).[NH]C(=O)",
            "unprotected ketone or aldehyde": "[CX3;H1,$([C]([#6])[#6])]=O",
            "multiple alkyl halides": alkyl_halides,
            "acyl halide": "C(=O)[Cl,Br,I]",
        },
        _PYRIMIDINE: {"free acid": "[C,S](=O)[OH]", "acyl halide": "C(=O)[Cl,Br]",
                      "competing alkyl halide": "[CX4][Cl,Br,I]",
                      "aldehyde": "[CH]=O", "multiple esters": "C(=O)O[#6].C(=O)O[#6]"},
        _C5_IODINATION: {"free amine": amine, "alkene": "C=C", "thiol or sulfide": "[S;X2]"},
        _THIO_KETONE: {"free amine": amine, "nitro group": "[N+](=O)[O-]",
                       "acid-sensitive acetal": "[CX4]([O;D2])[O;D2]", "aldehyde": "[CH]=O"},
        _CHLOROSULFONATION: {
            "charged species": "[!+0]", "fused or bridged ring": "[R2,R3]",
            "additional aromatic system": "s1cccc1.a",
            "multiple thiophenes": "s.s", "non-amide nitrogen": "[N;!$(N-C(=O))]",
            "non-amide oxygen on substrate": "s.[O;!$(O=C-N)]",
            "other sulfur functionality": "s.S", "unsaturated side chain": "C=,#C",
        },
        _NBS_RING: {"free amine": amine, "alkene": "C=C", "alkyne": "C#C", "sulfide or thiol": "[S;X2]",
                    "phenol": "c[OH]", "aldehyde": "[CH]=O"},
        **{name: {
            "free acid": "[C,S](=O)[OH]",
            "competing alkyl halides": alkyl_halides,
            "multiple ketones": "[CX3](=O)([#6])[#6].[CX3](=O)([#6])[#6]",
            "alpha halide flanked by carbonyls": "C(=O)[CH]([Cl,Br])C(=O)",
            "acyl halide": "C(=O)[Cl,Br,I]",
            "free thiol": "[SH]",
            "free alkylamine": "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])][CX4]",
        } for name in _HANTZSCH},
        "Cbz alcohol protection": competitors.copy(),
        "Fmoc alcohol protection": competitors.copy(),
        "Cbz alcohol deprotection": {
            **hydrogenolysis,
            "benzyl ester or carbamate": "[#6,N]C(=O)O[CH2]c",
            "multiple benzyl carbonates": "OC(=O)OCc.OC(=O)OCc",
        },
        "Cbz amine deprotection": {
            **hydrogenolysis,
            "aldehyde reduction or reductive amination": "[#6][CH]=O",
            "benzyl ester or carbonate": "[#6,O]C(=O)O[CH2]c",
            "multiple Cbz groups": "NC(=O)OCc.NC(=O)OCc",
        },
        "Fmoc alcohol deprotection": {
            "multiple fluorenylmethyl masks": f"{fmoc}.{fmoc}",
            "Michael acceptor": "C=CC(=O)", "acyl chloride": "C(=O)Cl",
        },
        "aryl alkyl urea formation": addition.copy(),
        "aryl alkyl thiourea formation": addition.copy(),
        "diaryl sulfide coupling": {
            "free amine": amine, "multiple thiols": "[SH].[SH]",
            "competing aryl iodide": "cI", "multiple aryl bromides": "cBr.cBr",
            "bromothiophenol": "cBr.[SH]", "alkylating agent": "[CX4][Br,I]",
        },
    }
