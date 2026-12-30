"""Conservative route checks, separate from enumerating single-event products."""

from rdkit import Chem

from ._site_reasoning import _analyze, _displacement_site
from ._ester_release import _mixed_acetate
from . import _diesters488
from ._advanced_families import _AZINE_ACTIVATION, _activated_ipso
from ._primary_transfer import _BY_SITE
from ._acyl_discovery import _AMMONOLYSIS
from ._explicit_transfers import _BOC_ALKYL
from ._nitrogen_donors import _DIAZO
from ._reduction_extent import _DIESTER, _JOINT


_SULFONYL_HALIDE = Chem.MolFromSmarts("S(=O)(=O)[Cl,Br]")
_FREE_OH = Chem.MolFromSmarts("[O;+0;H1]")
_NITRILE = Chem.MolFromSmarts("[CX2]#[NX1]")
_OXO = Chem.MolFromSmarts("[CX3;+0;!$(C(=O)[!#6;!#1])]=O")
_ACYL_TRAP = Chem.MolFromSmarts("[CX3](=O)[O,S,F,Cl,Br,I]")
_AMINE = Chem.MolFromSmarts("[NX3;+0;!$(N[C,S,P]=[O,S])]")
_FREE_AMINE = Chem.MolFromSmarts("[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]")
_UNMASKED_AMINO = Chem.MolFromSmarts(
    "[NH2;$(Nc1:*:*:*:*:1);!$(Nc1:c(-[$(C#N),$([N+](=O)[O-]),$(C(=O)O[CX4])]):*:*:*:1)]")
_ALKYL_X = Chem.MolFromSmarts("[CX4;H1,H2][Cl,Br,I]")
_ALKYL_NH = Chem.MolFromSmarts("[NX3;H1,H2;+0;$(N-[CX4]);!$(N-[C,S,P]=[O,S]);!$(N-c)]")
_SECONDARY_NH = Chem.MolFromSmarts("[NH;D2;+0;$(N(-[#6])-[#6]);!$(N-C=[O,S])]")
_PRIMARY_SULFONATE = Chem.MolFromSmarts("[CX4;H2,H3]-O-S(=O)(=O)-[#6]")
_ACTIVE_METHYLENE = Chem.MolFromSmarts("[#6]-C(=O)-[CH2]-C(=O)-[O,N,#6]")
_QUINONE_METHIDE_PRECURSOR = Chem.MolFromSmarts(
    "[OH]-[$(c1c([CH2][Cl,Br,I])cccc1),$(c1ccc([CH2][Cl,Br,I])cc1)]")
_ACYL_X = Chem.MolFromSmarts("C(=O)[Cl,Br,I]")
_ALPHA_X = Chem.MolFromSmarts("[Cl,Br,I][CH2]C(=O)O[#6]")
_AZINE_X = Chem.MolFromSmarts(_activated_ipso(*_AZINE_ACTIVATION) + "-Cl")
_THIOETHER = Chem.MolFromSmarts("[#6]-[S;X2;+0;!$(SC=[O,S])]-[#6]")
_SULFUR_NUCLEOPHILE = Chem.MolFromSmarts("[$([SH]),$([S-]),$(S=C-N)]")
_ANILIDE = Chem.MolFromSmarts("c[NH;+0]-!@C(=O)[#6]")
_COMPETING_HYDROLYSIS = Chem.MolFromSmarts("[$(C(=O)[OH0,S,Cl,Br]),$([O;r3])]")
_AMIDE_SITE = Chem.MolFromSmarts("C(=O)N")
_ETHERS = ("Williamson ether synthesis", "phenol Williamson synthesis")
_LACTONE_PRECURSORS = tuple(
    Chem.MolFromSmarts("[OH,O-]-C(=O)" + "-[CX4;!R]" * length + "-[CH2;!R]-[Cl,Br,I]")
    for length in (2, 3)
)
_ALKYLATIONS = (*_ETHERS, "amine alkylation", _BOC_ALKYL)
_HALIDE = Chem.MolFromSmarts("[#6]-[Cl,Br,I;D1]")
_ARYL_HALIDE = Chem.MolFromSmarts("c-[Cl,Br,I;D1]")
_HYDROGENOLYSIS_RISK = Chem.MolFromSmarts(
    "[$(C=,#[#6]),$([N+](=O)[O-]),$(c[CH2][O,N,n,S]),$([CX4][Cl,Br,I])]")
_MAGNESIUM = Chem.MolFromSmarts("[#6]-[Mg]-[Cl,Br,I]")
_STRONG = {"ester reduction", "nitrile reduction", "carboxylic acid reduction",
           "epoxide reduction", "oxime reduction to primary amine"}
_REDUCIBLE = {"ketone", "aldehyde", "acyl halide", "ester", "amide",
              "anhydride", "carboxylic acid", "thioester"}


def _carbonyl_conflict(inputs, acetylide):
    # Count sites across both feeds, including formaldehyde and symmetric
    # dialdehydes. A masked carbonyl cannot compete in this step.
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    if acetylide and any(m.HasSubstructMatch(_ACYL_TRAP) or m.HasSubstructMatch(_NITRILE)
                         for m in mols):
        return True
    return sum(len(m.GetSubstructMatches(_OXO)) for m in mols) > 1


def _haloamine(mol):
    """Short tethers permit internal substitution, including aziridinium formation."""
    for n, in mol.GetSubstructMatches(_AMINE):
        for c, _ in mol.GetSubstructMatches(_ALKYL_X):
            path = Chem.GetShortestPath(mol, n, c)
            if 3 <= len(path) <= 6 and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6
                                          for i in path[1:]):
                return True
    return False


def _metal_conflict(mol, target):
    """Do not assume that a specified C–X bond alone undergoes Mg insertion."""
    bonds = mol.GetSubstructMatches(_HALIDE)
    if len(bonds) <= 1:
        return False
    # Aryl bromide or iodide alongside aryl chloride is a useful distinction.
    # Mixed alkyl/aryl sites need substrate-specific evidence.
    halogens = [mol.GetAtomWithIdx(x).GetAtomicNum() for _, x in bonds]
    if (not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i, _ in bonds)
            or halogens.count(17) != len(bonds) - 1):
        return True
    product = Chem.MolFromSmiles(target)
    match = product.GetSubstructMatch(_MAGNESIUM)
    return not match or product.GetAtomWithIdx(match[-1]).GetAtomicNum() != max(halogens)


def _alkylation_conflict(inputs, changes, reaction):
    """Check the carbon actually attacked, even on a polyhalide."""
    slot, index = changes["template_sites"][2 if reaction == "amine alkylation" else 3]
    donor = Chem.MolFromSmiles(inputs[slot])
    if donor.HasSubstructMatch(_PRIMARY_SULFONATE):
        # Halide-only SN2 does not compare displacement at the other end.
        return True
    center = donor.GetAtomWithIdx(index)
    _, _, crowded, _ = _displacement_site(center)
    if crowded:
        return True
    # A fully substituted beta carbon with two further carbon branches
    # and a protected nitrogen is also a poor backside approach. A formal
    # substitution alone is insufficient evidence for this stock route.
    if center.GetTotalNumHs() == 2 and any(
            b.GetAtomicNum() == 6 and b.GetDegree() == 4
            and sum(a.GetAtomicNum() == 6 for a in b.GetNeighbors()) == 3
            and any(a.GetAtomicNum() == 7 for a in b.GetNeighbors())
            for b in center.GetNeighbors()):
        return True
    # Sulfide methylation gives a sulfonium salt. Do not assume exclusive
    # N capture of MeI/MeBr just because only the amine template was run.
    return (reaction == "amine alkylation" and center.GetTotalNumHs() == 3
            and any(a.GetAtomicNum() in (35, 53) for a in center.GetNeighbors())
            and any(Chem.MolFromSmiles(s).HasSubstructMatch(_THIOETHER) for s in inputs))


_HYDROXYAMIDINE = Chem.MolFromSmarts("[$([OH]-N=C-N),$([OH]-N-C=N)]")


_LACTOL_PRECURSORS = tuple(Chem.MolFromSmarts(f"[OH]{'[CX4]' * n}[CH]=O") for n in (3, 4))


def _conflict(mol, reaction, target):
    from ._advanced_families import _NBS_METHYL
    from ._thp_routes import _PROTECT as _DHP

    if reaction in ("aniline diazotization", _DIAZO) and mol.HasSubstructMatch(_SECONDARY_NH):
        # Nitrous acid can also nitrosate the unprotected secondary amine.
        return True
    if reaction in ("aromatic bromination", "PCC secondary alcohol oxidation",
                    "secondary alcohol to ketone", "hypochlorite secondary alcohol oxidation",
                    "Jones secondary alcohol oxidation", "permanganate secondary alcohol oxidation"
                    ) and mol.HasSubstructMatch(_ALKYL_NH):
        # Require protection or acylation before relying on selective
        # oxidation or ring bromination alongside a free alkylamine.
        return True
    if reaction == "radical bromination" and mol.HasSubstructMatch(_ACTIVE_METHYLENE):
        # The radical-only comparison omits enol bromination.
        return True

    if reaction in (_DHP, "THP alcohol protection") and any(
            mol.HasSubstructMatch(pattern) for pattern in _LACTOL_PRECURSORS):
        # Under acid the free alcohol can close onto the aldehyde to give
        # a five- or six-membered lactol. Prefer masking before oxidation.
        return True

    if (reaction in (_NBS_METHYL, "benzylic bromination", "radical bromination")
            and mol.HasSubstructMatch(Chem.MolFromSmarts("[nH]1cccc1"))):
        # Ring and N bromination compete strongly on free pyrroles/indoles.
        # Require a separate protection step before planning side-chain capture.
        return True
    if reaction in ("alcohol tosylation", "alcohol mesylation",
                    "alcohol activation with sulfonyl chloride"):
        # Base exposes carboxylate, which can consume the sulfonyl chloride
        # as a mixed anhydride. Do not bypass this by omitting the donor.
        if mol.HasSubstructMatch(_FREE_AMINE) or mol.HasSubstructMatch(
                Chem.MolFromSmarts("[#6]C(=O)[OH,O-]")):
            return True
    from .planning import _AMINATIONS
    from ._transfer466 import _CARBAMATE

    if reaction == _CARBAMATE:
        # The free secondary amine is a competing trap. A net O addition
        # is a candidate for comparison, not a selective stock plan.
        return True
    if reaction in _AMINATIONS and mol.HasSubstructMatch(_ACYL_X):
        # Free amine capture and water from imine formation both threaten
        # the acid halide. Plan activation after the reductive amination.
        return True
    if reaction == "esterification" and mol.HasSubstructMatch(_HYDROXYAMIDINE):
        # Do not assume that the open amidoxime survives hot acidic alcohol
        # or that its N-OH group is inert during carboxyl activation.
        return True
    if reaction in _BY_SITE and mol.HasSubstructMatch(_UNMASKED_AMINO):
        # Keep free amino attack in single-event comparisons. Require a
        # mask for ring N synthesis unless a directly conjugated acceptor
        # next to each amino site can attenuate its nucleophilicity.
        return True
    if reaction == "aromatic dehalogenation":
        # One product drawing from equivalent handles does not demonstrate
        # a controlled stop after removal of exactly one of them.
        sites = mol.GetSubstructMatches(_ARYL_HALIDE)
        return (len({mol.GetAtomWithIdx(i).GetAtomicNum() for _, i in sites}) < len(sites)
                or mol.HasSubstructMatch(_HYDROGENOLYSIS_RISK))
    if reaction in ("phenol acylation with anhydride", "phenol acetylation"):
        # Do not carry a reactive acid chloride through the phenol step
        # or assume O-acylation in the presence of a free amine or thiol.
        if any(mol.HasSubstructMatch(p) for p in (_ACYL_X, _FREE_AMINE, _SULFUR_NUCLEOPHILE)):
            return True
    if reaction == "aryl halide amination" and len(mol.GetSubstructMatches(_FREE_AMINE)) > 1:
        # The two NH sites of unsubstituted piperazine are identical. Keep
        # substituted and isotope-asymmetric diamines behind the usual gate.
        return Chem.MolToSmiles(mol) != "C1CNCCN1"
    if reaction in ("phenol Williamson synthesis", "phenol methylation") and (
            mol.HasSubstructMatch(_QUINONE_METHIDE_PRECURSOR)):
        # Ortho/para hydroxybenzyl halides can eliminate on forming
        # phenoxide. Do not rely on retaining that handle through base.
        return True
    if reaction in ("PCC primary alcohol oxidation", "primary alcohol to aldehyde",
                    "hypochlorite primary alcohol oxidation", "Rosenmund reduction",
                    "DIBAL-H acid chloride reduction") and mol.HasSubstructMatch(_FREE_AMINE):
        # Generic oxidation and acyl chloride reduction do not establish
        # selective formation and isolation of an unprotected aminoaldehyde.
        return True
    if (reaction != "acid chloride hydrolysis" and
            ("hydrolysis" in reaction or reaction in ("acetyl alcohol deprotection", "benzoyl alcohol deprotection"))
            and (mol.HasSubstructMatch(_ACYL_X) or mol.HasSubstructMatch(_SULFONYL_HALIDE))):
        # Aqueous cleavage elsewhere cannot leave a reactive acyl halide intact.
        return True
    if reaction in (*_ALKYLATIONS, "phenol methylation"):
        # Under Williamson conditions a free gamma/delta haloacid becomes
        # a carboxylate with a five- or six-membered internal SN2 path.
        # Do not rely on external displacement without masking that acid.
        if reaction in _ETHERS and any(mol.HasSubstructMatch(q) for q in _LACTONE_PRECURSORS):
            return True
        if any(mol.HasSubstructMatch(p) for p in (_ACYL_X, _SULFONYL_HALIDE, _SULFUR_NUCLEOPHILE)):
            return True
        if reaction in _ALKYLATIONS and _haloamine(mol):
            return True
    if reaction in ("ester aminolysis", "ester ammonolysis", _AMMONOLYSIS):
        # A haloacetate also offers a primary SN2 site. The same ring-N
        # activation used by the chloroazine templates enables SNAr.
        return any(mol.HasSubstructMatch(p) for p in (_ACYL_X, _ALPHA_X, _AZINE_X))
    if reaction in ("ester hydrolysis", *_diesters488._STEPS) and mol.HasSubstructMatch(_AZINE_X):
        # The heated aqueous protocol does not ensure survival of an
        # activated chloride towards displacement by water or hydroxide.
        return True
    if reaction in ("amide hydrolysis", "acetanilide hydrolysis") and mol.HasSubstructMatch(_ANILIDE):
        return (len(mol.GetSubstructMatches(_AMIDE_SITE)) > 1
                or mol.HasSubstructMatch(_COMPETING_HYDROLYSIS))
    if reaction in ("ester hydrolysis", "acetyl alcohol deprotection") and _mixed_acetate(mol):
        # Aqueous cleavage cannot assume the second ester is untouched.
        return True
    if reaction == "Grignard formation":
        return _metal_conflict(mol, target)
    if reaction in ("Grignard addition", "organolithium addition", "ketone methyl addition",
                    "ketone ethyl addition", "ketone phenyl addition"):
        # A single aldehyde may be attacked before a ketone. Two sites
        # of the more reactive kind still need a way to stop at one.
        sites = mol.GetSubstructMatches(_OXO)
        aldehydes = sum(bool(mol.GetAtomWithIdx(c).GetTotalNumHs()) for c, _ in sites)
        return len(sites) > 1 and aldehydes != 1
    strong = reaction in _STRONG or reaction.startswith(("LiAlH4 ", "DIBAL-H "))
    mild = reaction in ("NaBH4 aldehyde reduction", "NaBH4 ketone reduction")
    if not strong and not mild:
        return False
    if mol.HasSubstructMatch(_SULFONYL_HALIDE):
        return True
    # No extra hydride for protic sites or adjusted workup for aminoaldehydes.
    if reaction in ("DIBAL-H ester reduction", "DIBAL-H nitrile reduction") and (
            mol.HasSubstructMatch(_FREE_OH) or mol.HasSubstructMatch(_FREE_AMINE)
            or mol.HasSubstructMatch(Chem.MolFromSmarts("[nH]"))):
        return True
    # Count atoms rather than unique products: equivalent carbonyls can
    # yield one mono-product without a way to stop at one reduction.
    kinds = [s["kind"] for s in _analyze(mol) if s["role"] == "electrophile" and "oxygen" in s]
    if mild:
        if "acyl halide" in kinds or "anhydride" in kinds:
            return True
        if reaction == "NaBH4 aldehyde reduction":
            return kinds.count("aldehyde") > 1
        return "aldehyde" in kinds or kinds.count("ketone") > 1
    sites = sum(k in _REDUCIBLE for k in kinds) + len(mol.GetSubstructMatches(_NITRILE))
    if reaction in ("LiAlH4 diacid reduction", _JOINT, _DIESTER):
        return sites > 2
    if reaction in ("epoxide reduction", "oxime reduction to primary amine"):
        return sites > 0
    return sites > 1
