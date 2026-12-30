"""Replay electron-pair and radical moves using stable RDKit atom indices."""

from collections import Counter
from itertools import product
from numbers import Integral

import pandas as pd
from rdkit import Chem

from .core import molecule
from . import _carbonate_alkylation, _diol_migration, _onium_elimination, _williamson
from . import _aryne, _carbon_substitution, _cope_elimination, _internal_capture, _ionic_carbon, _proton_sites
from ._exam_transformations import _CYCLIC_HCL
from ._polar_flow import _polar_keys, _polar_path
from .mechanisms import draw_mechanism
from .planning import _bond_geometries, _diaryl_elimination, _hydride_face, _stereospecific_alkene_addition
from .prediction import _aqueous_ring_capture, _normalize, predict_reaction

_carbonyl_keys = {"Grignard", "ethylene glycol/H+", "TsOH (cat)", "secondary amine/H+"}
_surface_keys = ("H2/Pd-C", "H2/Pt-C")
_ACYL_REDUCTIONS = {"LiAlH4 ester reduction", "LiAlH4 lactone reduction", "LiAlH4 acid chloride reduction"}
_exchange_donors = {"NaI": "[I-]", "KI": "[I-]", "NaBr": "[Br-]"}
_donors = {
    "tetrahydridoaluminate": None, "ethynyl anion": None,
    "LiAlH4 (first addition)": None,
    "hydroxide (first addition)": None,
    "bromide ion": None,
    "MeOH/heat": None, "H2O/heat": None, "NaI/acetone/heat": None,
    "NaOMe/MeOH then neutralize": None,
    "2 RLi then aqueous workup (lactone)": None,
    "alkyl metal then aqueous workup": None,
    "drawn ylide olefination": None,
    "PPh3 then n-BuLi then aldehyde": None,
    "primary alcohol/H+": None,
    "amine, heat (lactone)": None,
    "imidic acid tautomerization": None,
    "enol tautomerization": None,
    "carbocation rearrangement": None,
    "acetylide then aqueous workup": None,
    "malonate anion addition": None,
    "HCN": None,
    "aluminate collapse": None,
    "aqueous HCl, heat (amide)": None,
    "LDA (1 equiv)": None,
    "LDA then alkyl halide then water then NaBH4": None,
    "Excess H2O, catalytic H+": None,
    "H3O+ (first protonation)": None,
    "enol protonation (first step)": None,
    **dict.fromkeys(_carbon_substitution._KEYS),
    **dict.fromkeys(_proton_sites._KEYS),
    **dict.fromkeys(_internal_capture._KEYS),
    **dict.fromkeys(_aryne._KEYS),
    **dict.fromkeys(_ionic_carbon._KEYS),
    _carbonate_alkylation._KEY: None,
    _onium_elimination._KEY: None,
    _williamson._KEY: None,
    _diol_migration._KEY: None,
    _cope_elimination._KEY: None,
    "Na2CO3": None,
    "I2/NaOH": None,
    "I2/NaOH then H3O+": None,
    "AgNO3": "[O-][N+](=O)[O-]",
    "Beckmann": "[OH3+].O",
    "Curtius": None,
    "Baeyer-Villiger": "OOC(=O)c1cccc(Cl)c1",
    "BH3": None,
    "BH3 then alkaline peroxide (terminal alkyne)": None,
    "BD3": None,
    "Hg(OAc)2/H2O": None,
    "HgSO4/H2SO4/H2O": None,
    "Mg then water": None,
    "MeOH/H+": None,
    "EtOH/H+": None,
    "P2O5": None,
    **dict.fromkeys(sorted(_carbonyl_keys)),
    **dict.fromkeys(sorted(_polar_keys)),
    "OsO4": "O=[Os](=O)(=O)=O.O.O",
    "OsO4 then H+": "O=[Os](=O)(=O)=O.O.O",
    "primary amine/H+": None,
    "Furan [4+2]": None,
    "Diels-Alder": None,
    "nitrile oxide [3+2]": None,
    "nitrone [3+2]": None,
    "cyclic imine (catalytic acid)": None,
    "thermal pentadienyl anion closure": None,
    "DMSO/heat": None,
    "H2SO4 (site-selective dehydration)": None,
    "H2SO4/heat": None,
    "H2SO4 (catalytic dehydration)": None,
    "H3PO4/heat": None,
    "mCPBA then aqueous hydroxide": None,
    "thermal cyclohexadiene opening": None,
    "thermal pentadienyl cation closure": None,
    "aqueous retro-aldol, heat": "[OH-]",
    "MsCl/base": "CS(=O)(=O)Cl.n1ccccc1",
    "PBr3": "P(Br)(Br)Br",
    "Br2/FeBr3": "BrBr",
    "ICH2ZnI/ether": "I[CH2][Zn]I",
    "alkoxide/OTs": None,  # the incoming oxygen belongs to the supplied partner
    "NaBH4": "[B-]([H])([H])([H])[H].O",
    "NaBH4 (excess)": None,
    "NaBH4/CeCl3": None,
    "LiAlH4": "[Al-]([H])([H])([H])[H].O",
    "NaOH": "[OH-]",
    "NaOH/H2O (excess)": None,
    "NaOH/H2O then H3O+": None,
    "RLi": None,
    "NaH": None,
    "KH": None,
    "KF": None,
    "DCl": None,
    "HOAc": None,
    "intramolecular aldol": None,
    "intramolecular aldol addition": None,
    "intramolecular aldol condensation": None,
    "self-aldol addition": "[OH-]",
    "self-aldol condensation": "[OH-]",
    "NaNH2": "[NH2-]",
    "NaNH2 then H3O+": "[NH2-].[OH3+]",
    "2 equiv NaNH2 then H3O+": "[NH2-].[NH2-].[OH3+]",
    "D2O": "[2H]O[2H]",
    "NaOMe": "[O-]C",
    "NaOEt": "[O-]CC",
    "NaOPr": "[O-]CCC",
    "NaCl": "[Cl-]",
    "alkoxide or thiolate": None,
    "KOtBu": "[O-]C(C)(C)C",
    "NaOtBu": "[O-]C(C)(C)C",
    "NaN3": "[N-]=[N+]=[N-]",
    "NaCN": "[C-]#N",
    "Me2Cu(CN)Li2": "C[Cu-]C.[C-]#N",
    "dimethylamine": "N(C)C",
    "NaSH": "[SH-]",
    "NaSMe": "[S-]C",
    "NaCCH": "[C-]#C",
    "NaSPh": "[S-]c1ccccc1",
    "NaOAc": "[O-]C(=O)C",
    "acyl chloride + nucleophile": None,
    "Ac2O (excess)/pyridine": None,
    "Gilman then H3O+": None,
    "aza-Michael": None,
    "H2O": "O.O",
    "HBr": "[H]Br",
    "HI": "[H]I",
    "TFA": "OC(=O)C(F)(F)F",
    "HBr/ROOR": "[Br].[H]Br",
    "NBS/hv": None,
    "Br2/hv": None,
    "AlCl3": None,
    "HCl": "[H]Cl",
    **{key: "[H]Cl" for key in sorted(_CYCLIC_HCL)},
    "HCl (thermodynamic)": "[H]Cl",
    "HBr (thermodynamic)": "[H]Br",
    "MeOH": "OC.OC",
    "EtOH": "OCC.OCC",
    "Br2": "BrBr",
    "Cl2": "ClCl",
    "H2O/H+": "[OH3+].O.O",
}


def _point(site):
    return f"bond {site[0]}–{site[1]}" if isinstance(site, tuple) else f"atom {site}"


def _inventory(m):
    full = Chem.AddHs(m)
    charge = Chem.GetFormalCharge(full)
    atoms = Counter((a.GetAtomicNum(), a.GetIsotope()) for a in full.GetAtoms())
    return atoms, charge, sum(z * n for (z, _), n in atoms.items()) - charge


def _transfer(m, moves):
    # An atom owns two electrons in a lone pair, one in a bond. Take all
    # sources before adding destinations so concerted moves stay simultaneous.
    out = Chem.RWMol(m)
    orders = [None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE]
    for side, delta in [(0, -1), (1, 1)]:
        for move in moves:
            point = move[side]
            if isinstance(point, tuple):
                bond = out.GetBondBetweenAtoms(*point)
                order = int(bond.GetBondTypeAsDouble()) if bond else 0
                if not 0 <= order + delta <= 3:
                    raise ValueError("Invalid bond-order change.")
                if not order:
                    out.AddBond(*point, orders[1])
                elif order + delta == 0:
                    out.RemoveBond(*point)
                else:
                    bond.SetBondType(orders[order + delta])
            else:
                point = (point, point)
            for i in point:
                atom = out.GetAtomWithIdx(i)
                atom.SetFormalCharge(atom.GetFormalCharge() - delta)
    Chem.SanitizeMol(out)
    if _inventory(m) != _inventory(out) or any(a.GetNumRadicalElectrons() for a in out.GetAtoms()):
        raise ValueError("Unbalanced or open-shell intermediate.")
    return out.GetMol()


def _propagate(m, moves):
    """Replay three fishhooks: one radical and one bonding pair redistribute."""
    out = Chem.RWMol(m)
    changes = Counter()
    for source, target, _ in moves:
        changes[source] -= 1
        changes[target] += 1
    # In propagation an atom point is one unpaired electron. A bond must
    # gain or lose a whole pair, supplied by two independent fishhooks.
    if sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) != 1:
        raise ValueError("Propagation requires exactly one radical.")
    for point, delta in changes.items():
        if isinstance(point, tuple):
            bond = out.GetBondBetweenAtoms(*point)
            if delta == 2 and bond is None:
                out.AddBond(*point, Chem.BondType.SINGLE)
            elif delta == -2 and bond and bond.GetBondType() == Chem.BondType.DOUBLE:
                bond.SetBondType(Chem.BondType.SINGLE)
                bond.SetStereo(Chem.BondStereo.STEREONONE)
            elif delta == -2 and bond and bond.GetBondType() == Chem.BondType.SINGLE:
                out.RemoveBond(*point)
            else:
                raise ValueError("Unpaired bond transfer.")
        else:
            atom = out.GetAtomWithIdx(point)
            count = atom.GetNumRadicalElectrons() + delta
            if count not in (0, 1):
                raise ValueError("Invalid radical transfer.")
            atom.SetNumRadicalElectrons(count)
    Chem.SanitizeMol(out)
    radicals = [(a.GetIdx(), a.GetNumRadicalElectrons()) for a in out.GetAtoms()
                if a.GetNumRadicalElectrons()]
    expected = [(i, 1) for i, delta in changes.items() if isinstance(i, int) and delta == 1]
    if len(expected) != 1 or radicals != expected or _inventory(m) != _inventory(out):
        raise ValueError("Propagation did not conserve the radical chain.")
    return out.GetMol()


def _path(m, key, row, face=0, partner=None, aqueous_hx=False):
    from . import _alkylate_reduce
    if key == _alkylate_reduce._KEY:
        return _alkylate_reduce._path(m, partner, row)
    if "terminal_opening" in row.changes:
        from ._acid_epoxide import _terminal_path
        return _terminal_path(m, key, row)
    if key == "carbocation rearrangement":
        from ._polar_prediction import _shift_path
        return _shift_path(m, row)
    if key == "Br2/hv":
        from ._radical_capture import _cycle
        if (row.template != "radical bromination" or row.changes.get("net_inputs") != "[Br].BrBr"
                or row.changes.get("coproducts") != ("Br", "[Br]")):
            raise ValueError("Direct bromination replay requires a hydrocarbon and one propagation cycle.")
        carbon = row.sites[1][1]
        for tag in (0, 1, 2):
            steps = _cycle(m, (carbon,), tag)
            fragments = Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")
            if sorted(fragments) == sorted(row.products + row.changes["coproducts"]):
                return steps
        raise ValueError("Radical propagation does not reproduce the proposed configuration.")
    if key == "NaOMe/MeOH then neutralize":
        from ._diene_exchange import _path as exchange_path
        return exchange_path(m, row)
    if "solvent_substitution" in row.changes:
        from ._substitution_sites import _path as substitution_path
        return substitution_path(m, row, key)
    if key == "AlCl3":
        from ._tethered_acylation import _path as acylation_path
        return acylation_path(m, row)
    if key == "NBS/hv":
        from ._radical_capture import _path as radical_path
        return radical_path(m, row)
    if "ionic_event" in row.changes:
        from ._ionic_event import _path as ionic_path
        return ionic_path(m, row, key)
    if key == "mCPBA then aqueous hydroxide":
        from ._epoxy_sequence import _path as epoxy_path
        return epoxy_path(m, row)
    if key in {"H2SO4 (site-selective dehydration)", "H2SO4/heat", "H3PO4/heat"}:
        from ._dehydration_sites import _path as dehydration_path
        return dehydration_path(m, row)
    if key == "thermal pentadienyl anion closure":
        from ._anion_closure import _path as anion_path
        return anion_path(m, row)
    if key == "cyclic imine (catalytic acid)":
        from ._imine_ring import _path as imine_path
        return imine_path(m, row)
    if "thermal_roles" in row.changes:
        from ._thermal_roles import _path as thermal_path
        return thermal_path(m, row, key)
    if "role_plan" in row.changes or row.mechanism == "alcohol homologation via cyanide":
        from ._role_flow import _path as staged_path
        return staged_path(m, key, row)
    if ((row.template == "complete ester saponification" and key in {"NaOH", "NaOH/H2O (excess)"})
            or (row.template == "acidified ester saponification" and key == "NaOH/H2O then H3O+")):
        from ._ester_hydrolysis import _path as saponify
        return saponify(m, row)
    if key == "LDA (1 equiv)":
        from ._ester_enolate import _path as enolate
        return enolate(m, row)
    if key == "Excess H2O, catalytic H+":
        from ._ketal_cleavage import _path as cleavage
        return cleavage(m, row)
    if key == "aluminate collapse":
        from ._aluminate_event import _path as collapse
        return collapse(m, row)
    if key in {"acetylide then aqueous workup", "HCN", "malonate anion addition"}:
        from ._carbonyl_donors import _path as carbonyl_addition
        return carbonyl_addition(m, partner, row, key)
    if key in {"imidic acid tautomerization", "enol tautomerization"}:
        from ._carbonyl_tautomer import _path as tautomerize
        return tautomerize(m, row, key)
    if key in {"drawn ylide olefination", "PPh3 then n-BuLi then aldehyde"}:
        from ._ylide_transfer import _path as olefination
        return olefination(m, partner, row, key)
    if key == "alkyl metal then aqueous workup":
        from ._carbon_transfer import _path as carbon_transfer
        return carbon_transfer(m, partner, row)
    if key == "2 RLi then aqueous workup (lactone)":
        from ._organometal_stages import _path as double_addition
        return double_addition(m, partner, row)
    if key == "aqueous retro-aldol, heat":
        from ._base_equilibria import _path as retro_aldol
        return retro_aldol(m, row)
    if key == "nitrile oxide [3+2]":
        from ._dipolar_capture import _path as capture_dipole
        return capture_dipole(m, partner, row)
    if key == "nitrone [3+2]":
        from ._nitrone import _path as capture_nitrone
        return capture_nitrone(m, partner, row)
    if "alcohol_shift" in row.changes:
        from ._alcohol_shift import _path as alcohol_shift
        return alcohol_shift(m, key, row)
    if row.changes.get("opening_replay"):
        from ._acid_epoxide import _path as alcoholysis
        return alcoholysis(m, key, row)
    if "ether_capture" in row.changes:
        from ._polar_prediction import _ether_path
        return _ether_path(m, key, row)
    if key in {"MeOH/H+", "EtOH/H+"} and "acyl_exchange" not in row.changes:
        from ._carbonyl_flow import _acetal_path
        return _acetal_path(m, row, key)
    if "tertiary_capture" in row.changes:
        from ._tertiary_capture import _path as solvolysis
        return solvolysis(m, key, row)
    if row.template in {"conjugated diene 1,4 bromination", "allylic halide ionization and elimination"}:
        from ._conjugated_capture import _path as capture
        return capture(m, key, row)
    if "vinyl_bromide" in row.changes:
        from ._alkyne_addition import _hbr_path
        return _hbr_path(m, row)
    if "alkyne_path" in row.changes:
        from ._alkyne_addition import _path as alkyne
        return alkyne(m, key, row)
    if "grignard_scope" in row.changes:
        from ._grignard_scope import _path as grignard
        return grignard(m, partner, row)
    if "ether_site" in row.changes:
        from ._ether_cleavage import _path as cleavage
        return cleavage(m, key, row)
    if "enone_site" in row.changes:
        from ._enone_addition import _path as conjugate
        return conjugate(m, partner, key, row)
    if "vinyl_elimination" in row.changes:
        from ._base_paths import _vinyl_path
        return _vinyl_path(m, key, row)
    if key == "Na2CO3":
        from ._halohydrin import _path as closure
        return closure(m, row)
    if key == _carbonate_alkylation._KEY:
        return _carbonate_alkylation._path(m, row)
    if key == _onium_elimination._KEY:
        return _onium_elimination._path(m, row)
    if key == "OsO4 then H+":
        if "diol_trap" in row.changes:
            raise ValueError("The conditional ketal is a net endpoint only.")
        key = "OsO4"
    if key == "H2O/H+" and "dual_hydrolysis" in row.changes:
        from ._dual_hydrolysis import _path as dual_path
        return dual_path(m, row)
    if key in _aryne._KEYS:
        return _aryne._path(m, row, key)
    if key in _ionic_carbon._KEYS:
        return _ionic_carbon._path(m, row, key)
    if key in _internal_capture._KEYS:
        return _internal_capture._path(m, row, key)
    if key in _proton_sites._KEYS:
        return _proton_sites._path(m, row, key)
    if key in _carbon_substitution._KEYS:
        return _carbon_substitution._path(m, partner, row, key)
    if key == _williamson._KEY:
        return _williamson._path(m, partner, row)
    if key == _diol_migration._KEY:
        return _diol_migration._path(m, row)
    if key == _cope_elimination._KEY:
        return _cope_elimination._path(m, row)
    if "haloform" in row.changes:
        from ._haloform import _path as haloform
        return haloform(m, key, row)
    if "acyl_exchange" in row.changes or key in {"acyl chloride + nucleophile", "Ac2O (excess)/pyridine"}:
        from ._acyl_exchange import _path as exchange
        return exchange(m, row, partner)
    if "allylic_path" in row.changes:
        from ._allylic_competition import _path as competition_path
        return competition_path(m, key, row)
    if key in {"DCl", "HOAc"}:
        from ._ion_pairs import _path as ion_path
        return ion_path(m, key, row)
    if key in {"self-aldol addition", "self-aldol condensation"}:
        from ._self_aldol import _path as self_aldol_path
        return self_aldol_path(m, key, row)
    if key.startswith("intramolecular aldol"):
        from ._cyclic_aldol import _path as aldol_path
        return aldol_path(m, key, row)
    if key == "KF":
        from ._allylic import _path as allylic_path
        return allylic_path(m, row)
    if key in {"NaH", "KH"}:
        from ._carbon_acid import _path as acid_path
        return acid_path(m, key, row)
    if row.template in {"hydroxide alkoxide closure", "epoxide opening then ether closure",
                        "benzylic alcohol bromination"}:
        from ._tether import _replay
        return _replay(m, key, row, partner)
    if key == "RLi":
        from ._carbonyl_flow import _carbonyl_path
        return _carbonyl_path(m, key, row, partner)
    if key == "LiAlH4" and row.template == "epoxide reduction":
        from ._carbonyl_flow import _Replay
        carbon, retained, oxygen = (row.sites[i][1] for i in (1, 2, 3))
        if (row.mechanism != "epoxide opening" or partner is not None
                or (carbon, retained, oxygen) not in m.GetSubstructMatches(Chem.MolFromSmarts("[CH2]1[C;!H2]O1"))
                or row.changes.get("net_inputs") != "[AlH4-].O"
                or row.changes.get("coproducts") != ("[AlH3]", "[OH-]")):
            raise ValueError("Expected terminal epoxide attack by aluminate, then water.")
        al = m.GetNumAtoms()
        path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[AlH4-].O")), [al, al + 1])
        h = path.hydrogen(al)
        path.step("Transfer hydride as the terminal C–O bond opens",
                  ((al, h), (h, carbon), .35), ((carbon, oxygen), oxygen, -.35))
        path.proton("Water protonates the alkoxide during workup", al + 1, oxygen)
        if len(row.products) != 1 or not path.matches(row.products[0], row.changes["coproducts"]):
            raise ValueError("Epoxide opening disagrees with the alcohol configuration or byproducts.")
        return path.steps
    if key == "LiAlH4" and row.template == "LiAlH4 amide reduction":
        from ._carbonyl_flow import _amide_reduction
        return _amide_reduction(m, row)
    if key == "LiAlH4" and row.template in _ACYL_REDUCTIONS:
        from ._carbonyl_flow import _acyl_reduction
        return _acyl_reduction(m, row)
    if key == "NaBH4/CeCl3":
        from ._carbonyl_flow import _luche_path
        return _luche_path(m, row)
    if key == "NaBH4 (excess)":
        if row.template == "polycarbonyl reduction":
            from ._carbonyl_flow import _polycarbonyl_path
            return _polycarbonyl_path(m, row)
        key = "NaBH4"
    if key == "P2O5":
        from ._polar_flow import _anhydride_path
        return _anhydride_path(m, row)
    if key == "Mg then water":
        from ._polar_flow import _aryl_quench
        return _aryl_quench(m, row)
    if key == "HgSO4/H2SO4/H2O":
        from ._mercury_flow import _sulfate_path
        return _sulfate_path(m, row)
    if key == "Hg(OAc)2/H2O":
        from ._mercury_flow import _mercury_path
        return _mercury_path(m, row)
    if key in {"BH3", "BD3"}:
        from ._borane_flow import _borane_path
        return _borane_path(m, row)
    if key == "Grignard" and any(a.GetAtomicNum() == 14 for a in m.GetAtoms()):
        from ._grignard_replay import _protected_path
        return _protected_path(m, row, partner)
    if key in _carbonyl_keys or (key == "H2O/H+" and row.template in {
            "cyclic acetal deprotection", "cyclic ketal deprotection", "dimethyl acetal hydrolysis",
            "diethyl acetal hydrolysis", "tethered acetal hydrolysis"}):
        from ._carbonyl_flow import _carbonyl_path
        return _carbonyl_path(m, key, row, partner)
    if row.mechanism == "halogenation":
        from ._dihalide_flow import _dihalide_path
        return _dihalide_path(m, key, row)
    if key in _polar_keys:
        return _polar_path(m, key, row, partner)
    if key == "primary amine/H+":
        from ._imine_flow import _imine_path
        return _imine_path(m, partner, row)
    kind = row.mechanism
    sites = {k: v[1] for k, v in row.sites.items()}
    d = m.GetNumAtoms()
    params = Chem.SmilesParserParams()
    params.removeHs = False
    donor_text = _exchange_donors[key] if key in _exchange_donors else _donors[key]
    donor = partner if donor_text is None else Chem.MolFromSmiles(donor_text, params)
    if key == "NaCl" and kind in {"SN1", "E1"}:
        donor = Chem.MolFromSmiles("OC.OC.[Cl-]")
    if aqueous_hx:
        donor = Chem.MolFromSmiles(f"[OH3+].O.O.[{key[1:]}-]")
    capture = kind in ("halohydrin", "haloether")
    tethered = row.template in {"5-membered bromoetherification", "6-membered bromoetherification"}
    if capture:
        solvent = Chem.MolFromSmiles("O" if kind == "halohydrin" else "OC")
        oxygen = d + 2
        base = oxygen + solvent.GetNumAtoms()
        donor = Chem.CombineMols(donor, Chem.CombineMols(solvent, solvent))
    if kind == "epoxide opening":
        water = d + donor.GetNumAtoms()
        donor = Chem.CombineMols(donor, Chem.MolFromSmiles("[OH3+]" if key == "Me2Cu(CN)Li2" else "O"))
    state = Chem.Mol(m) if key == "Curtius" else Chem.CombineMols(m, donor)
    swap = row.changes.get("alcohol_exchange")
    if key == "alkoxide or thiolate":
        d += next(atom.GetIdx() for atom in donor.GetAtoms() if atom.GetFormalCharge() == -1)
        if swap is not None:
            alcohol = Chem.MolFromSmiles(row.changes["net_inputs"])
            solvent_o = state.GetNumAtoms() + next(a.GetIdx() for a in alcohol.GetAtoms() if a.GetAtomicNum() == 8)
            state = Chem.CombineMols(state, alcohol)
    # Freeze implicit hydrogens, exposing only transferred ones in drawings.
    expose = []
    if swap:
        expose.append(solvent_o)
    if key == "Beckmann":
        expose.extend([d, d + 1])
    elif key == "Baeyer-Villiger":
        expose.append(d)
    if key == "OsO4":
        expose.extend([d+5, d+6])
    if key == "MsCl/base":
        expose.append(sites[2])
    if key == "Br2/FeBr3":
        rings = m.GetRingInfo().AtomRings()
        if (len(Chem.GetMolFrags(m)) != 1 or len(rings) != 1 or len(rings[0]) != 6
                or sites[1] not in rings[0] or any(not m.GetAtomWithIdx(i).GetIsAromatic()
                    or m.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in rings[0])
                or Chem.GetFormalCharge(m) or any(a.GetNumRadicalElectrons() for a in m.GetAtoms())):
            raise ValueError("Only a single benzene ring in a neutral, closed-shell substrate is supported.")
        expose.append(sites[1])
    if capture:
        expose.append(oxygen)
    if kind == "epoxide opening":
        expose.append(water)
    if key in {"NaBH4", "LiAlH4"}:
        expose.append(d + 5)
    if kind in ("E1", "E2"):
        expose.append(sites[1])
    if key == "H2O/H+" or aqueous_hx:
        expose.extend([d, d + 1])
    if kind == "SN1" and key == "H2O":
        expose.append(d)
    if key in {"MeOH", "EtOH"} or "ring_face" in row.changes or row.template.endswith("hydride shift capture"):
        expose.append(d)
    if row.template.endswith("hydride shift capture"):
        expose.append(sites[2])
    if row.template.endswith(("addition with hydride shift", "hydration with hydride shift")):
        expose.append(sites[3])
    if row.template.endswith("epoxyalkene cyclization"):
        expose.append(sites[10])
    if row.template.endswith("bromoetherification"):
        expose.append(sites[1])
    if kind in {"intramolecular SN2", "terminal acetylide formation"}:
        expose.append(sites[1])
    state = Chem.AddHs(state, onlyOnAtoms=expose) if expose else state
    for atom in state.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    state.UpdatePropertyCache()

    def hydrogen(i):
        return next(n.GetIdx() for n in state.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1)

    steps = []

    def step(title, *moves):
        nonlocal state
        result = _propagate(state, moves) if key == "HBr/ROOR" else _transfer(state, moves)
        steps.append((title, state, moves, result))
        state = result
        return state

    if swap:
        h = hydrogen(solvent_o)
        step("Solvent transfers a proton to the supplied alkoxide",
             (d, (d, h), .35), ((solvent_o, h), solvent_o, -.35))
        d = solvent_o

    def backside(carbon, leaving, title, donor_atom=d, source_bond=None):
        neighbors = [n.GetIdx() for n in state.GetAtomWithIdx(carbon).GetNeighbors()]
        step(title, (source_bond or donor_atom, (donor_atom, carbon), 0.36), ((carbon, leaving), leaving, -0.45))
        # The incoming ligand is appended last. Correct for that permutation
        # before inverting spatial geometry, independently of CIP priority.
        if (len(neighbors) - 1 - neighbors.index(leaving)) % 2 == 0:
            state.GetAtomWithIdx(carbon).InvertChirality()

    if key in {"Curtius", "Beckmann", "Baeyer-Villiger"}:
        from ._migration_flow import _migration
        _migration(m, key, sites, step, hydrogen)
    elif key == "OsO4" and row.template == "dihydroxylation":
        a, b = sites[1], sites[2]
        metal = d+1
        step("Concerted [3+2] addition forms a cyclic osmate ester. Both C–O bonds form on "
             "one face of the alkene as Os(VIII) is reduced to Os(VI)",
             ((b, a), (a, d), .35), ((d, metal), metal, -.35), ((metal, d+2), (d+2, b), .35))
        state.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)
        mapped = Chem.Mol(state)
        for i in range(d):
            atom = mapped.GetAtomWithIdx(i)
            atom.SetIntProp("react_atom_idx", i)
            atom.ClearProp("old_mapno")
        for n, i in enumerate((a, b), 1):
            mapped.GetAtomWithIdx(i).SetIntProp("old_mapno", n)
        variants = _stereospecific_alkene_addition(m, mapped, atomic_num=8, anti=False)
        for i in (a, b):
            state.GetAtomWithIdx(i).SetChiralTag(variants[face].GetAtomWithIdx(i).GetChiralTag())
        for oxygen, water in ((d, d+5), (d+2, d+6)):
            h = hydrogen(water)
            step("Net hydrolysis: replace an Os–O linkage with O–H without breaking the new C–O bond",
                 (water, (water, metal), .35), ((metal, oxygen), oxygen, -.35),
                 (oxygen, (oxygen, h), .35), ((water, h), water, -.35))
    elif key == "PBr3":
        carbon, oxygen = sites[1], sites[2]
        step("Alcohol oxygen attacks phosphorus as bromide leaves. The O–H bond remains intact",
             (oxygen, (oxygen, d), .35), ((d, d+1), d+1, -.35))
        backside(carbon, oxygen, "Bromide attacks carbon from behind. The C–O pair returns to oxygen, "
                 "releasing HOPBr₂ and inverting the reacting carbon", donor_atom=d+1)
    elif key == "MsCl/base":
        oxygen = sites[2]
        sulfur, chloride, base = d+1, d+4, d+5
        step("Alcohol oxygen attacks sulfur as chloride leaves; the carbon–oxygen bond stays intact",
             (oxygen, (oxygen, sulfur), 0.35), ((sulfur, chloride), chloride, -0.35))
        h = hydrogen(oxygen)
        step("Pyridine removes the proton from oxygen to give the mesylate ester",
             (base, (base, h), 0.35), ((oxygen, h), oxygen, -0.35))
    elif key in {"Furan [4+2]", "Diels-Alder"}:
        from .templates import _cycle_variants
        if key == "Furan [4+2]":
            Chem.Kekulize(state, clearAromaticFlags=True)
        a, b, c, e = (sites[i] for i in range(1, 5))
        left, right = d+sites[5], d+sites[6]
        step("Concerted [4+2] addition: two C–C bonds form" +
             (" and the furan oxygen remains the bridge" if key == "Furan [4+2]" else ""),
             ((a, b), (b, c), 0.32), ((c, e), (e, left), 0.32),
             ((left, right), (right, a), 0.32))
        for atom in state.GetAtoms():
            index = atom.GetIdx()
            atom.SetIntProp("react_idx", int(index >= d))
            atom.SetIntProp("react_atom_idx", index-d if index >= d else index)
        for number, (slot, index) in row.sites.items():
            state.GetAtomWithIdx(slot*d+index).SetIntProp("old_mapno", number)
        for variant, in _cycle_variants("Diels-Alder", (m, partner), state):
            # Fused-ring traversal can change when frozen H counts are re-read.
            if Chem.CanonSmiles(Chem.MolToSmiles(variant)) == Chem.CanonSmiles(row.products[0]):
                state = variant
                steps[-1] = (*steps[-1][:3], state)
                break
        else:
            raise ValueError("The suprafacial addition does not match the selected stereoisomer.")
    elif key == "Br2/FeBr3":
        # Choose the pi bond in the actual Kekulé drawing. Do not decrement
        # an RDKit aromatic bond as if its order were a single integer.
        Chem.Kekulize(state, clearAromaticFlags=True)
        carbon = sites[1]
        h = hydrogen(carbon)
        adjacent, = (b.GetOtherAtomIdx(carbon) for b in state.GetAtomWithIdx(carbon).GetBonds()
                     if b.GetBondType() == Chem.BondType.DOUBLE)
        step("Ring pi electrons attack activated Br2 to give the nonaromatic sigma complex",
             ((adjacent, carbon), (carbon, d), 0.35), ((d, d+1), d+1, -0.35))
        step("Bromide removes the proton; the C–H pair restores aromaticity",
             (d+1, (d+1, h), 0.35), ((carbon, h), (carbon, adjacent), -0.4))
    elif key == "ICH2ZnI/ether":
        a, b = sites[1], sites[2]
        carbon, zinc = d+1, d+2
        step("Concerted syn methylene transfer from the zinc carbenoid; ZnI2 forms",
             ((a, b), (a, carbon), 0.35), ((zinc, carbon), (carbon, b), -0.35),
             ((carbon, d), (d, zinc), 0.45))
        # Recompute allowed face assignments on the atom-indexed transfer
        # product. Only the two alkene endpoints may gain stereochemistry.
        for i in range(d):
            atom = state.GetAtomWithIdx(i)
            atom.SetIntProp("react_atom_idx", i)
            if i in (a, b):
                atom.SetIntProp("old_mapno", 1 if i == a else 2)
        for variant in _stereospecific_alkene_addition(m, state, atomic_num=6, anti=False):
            if row.products[0] in Chem.MolToSmiles(variant).split("."):
                state = variant
                steps[-1] = (*steps[-1][:3], state)
                break
        else:
            raise ValueError("No syn transfer matches the candidate stereochemistry.")
    elif key == "alkoxide/OTs":
        carbon = sites[1]
        leaving, = (n.GetIdx() for n in m.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() == 8)
        backside(carbon, leaving, "Alkoxide attacks the alkyl carbon as tosylate leaves", d + sites[2])
    elif key == "D2O" and row.template == "Grignard D2O quench":
        (carbon, magnesium), = row.changes["broken_bonds"]
        oxygen = d + 1
        step("Net quench: the C–Mg pair forms C–D and the O–D pair returns to oxygen",
             ((carbon, magnesium), (carbon, d), 0.35), ((oxygen, d), oxygen, -0.35))
    elif key == "NaNH2" and kind == "terminal acetylide formation":
        unsaturated = [b.GetBondType() for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
        if (len(Chem.GetMolFrags(m)) != 1 or unsaturated != [Chem.BondType.TRIPLE]
                or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                       for a in m.GetAtoms())):
            raise ValueError("Replay requires a simple hydrocarbon with one terminal alkyne.")
        carbon = sites[1]
        h = hydrogen(carbon)
        step("Amide takes the terminal proton; the C–H pair stays on carbon",
             (d, (d, h), 0.35), ((carbon, h), carbon, -0.35))
    elif key == "HBr/ROOR":
        a, b = sites[1], sites[2]
        h, bromide = d + 1, d + 2
        step("Br radical adds; a carbon radical remains",
             (d, (d, a), 0.32), ((a, b), (d, a), -0.35), ((a, b), b, 0.55))
        step("Carbon radical abstracts H from HBr; Br radical regenerated",
             (b, (b, h), 0.32), ((h, bromide), (b, h), -0.35), ((h, bromide), bromide, 0.55))
        if m.GetBondBetweenAtoms(a, b).IsInRing() and row.products[0] not in Chem.MolToSmiles(Chem.RemoveHs(state)).split("."):
            # Try the two independent face choices on the propagated graph.
            tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
            for first, second in product(tags, repeat=2):
                variant = Chem.Mol(state)
                variant.GetAtomWithIdx(a).SetChiralTag(first)
                variant.GetAtomWithIdx(b).SetChiralTag(second)
                if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(variant)).split("."):
                    steps[0][-1].GetAtomWithIdx(a).SetChiralTag(first)
                    state = variant
                    steps[-1] = (*steps[-1][:3], state)
                    break
    elif kind == "intramolecular SN2":
        nucleophile, carbon = sites[1], sites[5]
        leaving = next(n.GetIdx() for n in m.GetAtomWithIdx(carbon).GetNeighbors()
                       if n.GetAtomicNum() in (35, 53))
        h = hydrogen(nucleophile)
        ether = row.template == "alkoxide ring closure"
        step("Amide deprotonates the alcohol" if ether else "Ethoxide deprotonates the thiol",
             (d, (d, h), 0.35), ((nucleophile, h), nucleophile, -0.35))
        backside(carbon, leaving, "Alkoxide attacks from behind to close the ether ring" if ether else
                 "Thiolate attacks from behind and closes a five-membered ring", nucleophile)
    elif kind == "epoxide opening":
        if key == "NaOMe" and row.template == "terminal epoxide methoxide opening":
            carbon, retained, oxygen = (sites[i] for i in (1, 2, 3))
            if (carbon, retained, oxygen) not in m.GetSubstructMatches(
                    Chem.MolFromSmarts("[CH2]1[CX4]O1"), uniquify=False):
                raise ValueError("Expected attack at the terminal epoxide methylene.")
            backside(carbon, oxygen, f"Methoxide attacks C[{carbon}] from behind; C[{retained}] retains oxygen")
        elif key == "Me2Cu(CN)Li2":
            carbon, retained, oxygen = (sites[i] for i in (1, 2, 3))
            backside(carbon, oxygen, f"Backside methyl transfer to less substituted C[{carbon}]; "
                     f"C[{retained}] retains oxygen", source_bond=(d, d + 1))
        else:
            oxygen, carbon, retained = (sites[i] for i in (1, 2, 3))
            backside(carbon, oxygen, f"Backside attack at C[{carbon}] opens the ring; C[{retained}] retains oxygen")
        h = hydrogen(water)
        step("Protonate the alkoxide at workup",
             (oxygen, (oxygen, h), 0.35), ((water, h), water, -0.35))
    elif row.template == "enone conjugate hydride reduction":
        carbon, oxygen, alpha, beta = (sites[i] for i in (2, 3, 4, 5))
        hydride, water = hydrogen(d), d + 5
        step("Hydride adds at the beta carbon to form an enolate",
             ((d, hydride), (hydride, beta), 0.35),
             ((beta, alpha), (alpha, carbon), -0.35), ((carbon, oxygen), oxygen, 0.35))
        proton = hydrogen(water)
        step("Protonate the enolate at carbon during workup",
             (oxygen, (oxygen, carbon), 0.35), ((carbon, alpha), (alpha, proton), -0.35),
             ((water, proton), water, 0.35))
    elif key in {"NaBH4", "LiAlH4"}:
        if row.template == key + " aldehyde reduction":
            carbon, oxygen = sites[1], sites[2]
        elif row.template == key + " ketone reduction":
            carbon, oxygen = sites[2], sites[3]
        else:
            raise ValueError(f"No verified hydride sequence for {row.template}.")
        h = hydrogen(d)
        # Mixed candidate tables can represent an unlabelled face as NaN.
        face = None if pd.isna(row.hydride_face) else row.hydride_face
        step(f"Transfer hydride to the {face} face of C[{carbon}]" if face else
             "Transfer hydride to the carbonyl carbon",
              ((d, h), (h, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
        if face:
            centre = state.GetAtomWithIdx(carbon)
            centre.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
            if _hydride_face(state, carbon) != face:
                centre.InvertChirality()
            if _hydride_face(state, carbon) != face:
                raise ValueError("Cannot distinguish the requested ketone face.")
        elif row.template == "NaBH4 ketone reduction":
            from ._chair_reduction import _chair_sites, _orient_chair, _trans_alcohol
            chair = _chair_sites(m, relative_only=row.stereo.startswith(("cis-1,4:", "trans-1,4:")))
            if chair and chair[0][0] == carbon:
                _orient_chair(state, chair, _trans_alcohol(row.products[0]))
        water = d + 5
        h = hydrogen(water)
        step("Protonate the alkoxide at workup",
             (oxygen, (oxygen, h), 0.35), ((water, h), water, -0.35))
    elif kind in {"imine hydrolysis", "enamine hydrolysis"}:
        h = hydrogen(d)
        if kind == "imine hydrolysis":
            carbon, nitrogen = sites[1], sites[2]
            step("Protonate imine nitrogen", (nitrogen, (nitrogen, h), 0.35), ((d, h), d, -0.35))
        else:
            beta, carbon, nitrogen = sites[1], sites[2], sites[3]
            step(
                "Protonate the enamine to form an iminium ion",
                ((beta, carbon), (beta, h), 0.35),
                ((d, h), d, -0.35),
                (nitrogen, (nitrogen, carbon), 0.35),
            )
        oxygen = d + 1
        step(
            "Water attacks the iminium carbon",
            (oxygen, (oxygen, carbon), 0.35),
            ((carbon, nitrogen), nitrogen, -0.35),
        )
        h = hydrogen(oxygen)
        step("Deprotonate the oxygen", (d, (d, h), 0.35), ((oxygen, h), oxygen, -0.35))
        step(
            "Protonate nitrogen to make a leaving group",
            (nitrogen, (nitrogen, h), 0.35),
            ((d, h), d, -0.35),
        )
        step(
            "Release the amine as the carbonyl reforms",
            (oxygen, (oxygen, carbon), 0.35),
            ((carbon, nitrogen), nitrogen, -0.35),
        )
        h = hydrogen(oxygen)
        step("Regenerate hydronium", (d, (d, h), 0.35), ((oxygen, h), oxygen, -0.35))
    elif row.template in {"tertiary alcohol bromination", "secondary alcohol bromination"}:
        a = sites[1]
        oxygen = next(n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() == 8)
        step("Protonate the alcohol", (oxygen, (oxygen, d), 0.35), ((d, d + 1), d + 1, -0.35))
        step("Water leaves; form a planar carbocation", ((a, oxygen), oxygen, -0.35))
        state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        step("Bromide captures the carbocation", (d + 1, (d + 1, a), 0.35))
    elif capture or tethered:
        if tethered:
            oxygen, inner, outer = sites[1], sites[2], sites[7]
        else:
            inner, outer = sites[1], sites[2]
        step("Form a bridged bromonium ion" if tethered else "Form a bridged halonium ion",
             ((inner, outer), (outer, d), 0.35),
             ((d, d + 1), d + 1, -0.4), (d, (d, inner), 0.35))
        # The two bridge bonds approach the same face. Try each face and
        # require the final stereoisomer to match the independent prediction.
        bridge = Chem.Mol(state)
        for i in range(d):
            bridge.GetAtomWithIdx(i).SetIntProp("react_atom_idx", i)
        for n, i in enumerate((inner, outer), 1):
            bridge.GetAtomWithIdx(i).SetIntProp("old_mapno", n)
        variants = _stereospecific_alkene_addition(
            m, bridge, atomic_num=state.GetAtomWithIdx(d).GetAtomicNum(), anti=False
        )
        for i in (inner, outer):
            state.GetAtomWithIdx(i).SetChiralTag(variants[face].GetAtomWithIdx(i).GetChiralTag())
        nucleophile = oxygen
        attack = "Tethered oxygen" if tethered else "Solvent"
        step(f"{attack} attacks opposite the bridge", (nucleophile, (nucleophile, inner), 0.35),
             ((inner, d), d, -0.4))
        # The leaving bridge and incoming atom are both last in neighbor order.
        state.GetAtomWithIdx(inner).InvertChirality()
        if tethered:
            h = hydrogen(oxygen)
            step("Remove the oxonium proton", (d + 1, (d + 1, h), 0.35), ((oxygen, h), oxygen, -0.4))
        elif capture:
            h = hydrogen(oxygen)
            step("A second solvent molecule removes the oxonium proton",
                 (base, (base, h), 0.35), ((oxygen, h), oxygen, -0.4))
    elif row.template.endswith("bromoetherification"):
        oxygen, inner, outer = sites[1], sites[2], sites[7]
        step("Form a bridged bromonium ion", ((inner, outer), (outer, d), 0.35),
             ((d, d + 1), d + 1, -0.4), (d, (d, inner), 0.35))
        step("Tethered oxygen opens the bromonium ring", (oxygen, (oxygen, inner), 0.35),
             ((inner, d), d, -0.4))
        h = hydrogen(oxygen)
        step("Remove the oxonium proton", (d + 1, (d + 1, h), 0.35), ((oxygen, h), oxygen, -0.4))
    elif row.template.endswith("epoxyalkene cyclization"):
        o, c, a, b = sites[1], sites[2], sites[10], sites[11]
        h = hydrogen(d)
        step("Protonate the epoxide", (o, (o, h), 0.35), ((d, h), d, -0.4))
        step("Alkene attacks as the epoxide opens", ((a, b), (a, c), 0.35), ((c, o), o, -0.4))
        h = hydrogen(a)
        step("Eliminate to restore the alkene", (d, (d, h), 0.35), ((a, h), (a, b), -0.4))
    elif kind == "allylic capture":
        remote = row.template.startswith("conjugated diene 1,4")
        end, center = (sites[1], sites[2]) if remote else (sites[2], sites[1])
        step(f"Protonate C[{end}]; the positive charge at C[{center}] is delocalized",
             ((end, center), (end, d), 0.35), ((d, d + 1), d + 1, -0.4))
        target = sites[4] if remote else center
        attack = (d + 1, (d + 1, target), -0.35)
        if remote:
            step(f"1,4 addition: chloride attacks C[{target}] as the pi bond shifts",
                 ((sites[3], target), (center, sites[3]), 0.35), attack)
        else:
            step(f"1,2 addition: chloride attacks the adjacent carbon C[{target}]", attack)
        # Replay each face only at the atom that gained chloride. Never
        # change remote stereo or the graph to make a path match.
        if Chem.MolToSmiles(Chem.RemoveHs(state)) != row.products[0]:
            for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                variant = Chem.Mol(state)
                variant.GetAtomWithIdx(target).SetChiralTag(tag)
                if Chem.MolToSmiles(Chem.RemoveHs(variant)) == row.products[0]:
                    state = variant
                    steps[-1] = (*steps[-1][:3], state)
                    break
    elif row.template.startswith("conjugated diene 1,4"):
        a, b, c, e = (sites[i] for i in range(1, 5))
        step("Protonate to form an allylic cation", ((a, b), (a, d), 0.35), ((d, d + 1), d + 1, -0.4))
        step("Remote halide capture with pi bond shift", ((c, e), (b, c), 0.35),
             (d + 1, (d + 1, e), -0.35))
    elif ("ring_face" in row.changes or row.template.endswith("hydride shift capture")
          or (key in {"MeOH", "EtOH"} and kind == "SN1")):
        a = sites[1]
        x = next(n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() in (17, 35, 53))
        step("Ionize the halide", ((a, x), x, -0.4))
        state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if row.template.endswith("hydride shift capture"):
            donor = sites[2]
            h = hydrogen(donor)
            step("1,2 hydride shift to form a tertiary carbocation", ((donor, h), (a, h), 0.35))
            a = donor
            state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if row.template.endswith("allylic transposition"):
            step("Alternative allylic resonance contributor", ((sites[2], sites[3]), (a, sites[2]), 0.35))
            a = sites[3]
        chloride = key == "NaCl" and (a, "Cl") in row.changes["formed_bonds"]
        if chloride:
            step("Chloride captures the carbocation", (d + 4, (d + 4, a), 0.35))
        else:
            step("Solvent captures the carbocation", (d, (d, a), 0.35))
        if "ring_face" in row.changes:
            state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.values[row.changes["ring_face"]])
        if not chloride:
            base = d + {"H2O": 1, "MeOH": 2, "EtOH": 3, "NaCl": 2}[key]
            h = hydrogen(d)
            step("Solvent deprotonates the oxonium ion", (base, (base, h), 0.35), ((d, h), d, -0.4))
    elif row.template == "bridged epoxide bromide rearrangement":
        a, oxygen, bridge, head = (sites[i] for i in (1, 2, 6, 7))
        step("Protonate the epoxide", (oxygen, (oxygen, d), 0.35), ((d, d + 1), d + 1, -0.35))
        step("Open the epoxide to a tertiary carbocation", ((a, oxygen), oxygen, -0.35))
        step("Expand the strained ring as bromide captures the bridgehead",
             ((head, bridge), (bridge, a), 0.35), (d + 1, (d + 1, head), -0.35))
    elif kind == "polar addition":
        from ._path_assessment import _DIRECT, _DIRECT_HX
        a, b = sites[1], sites[2]
        alkyl_shift = row.template in {"alkene hydration with methyl shift", "alkene hydration with ethyl shift"}
        if alkyl_shift:
            a, b = b, a
        acid = key.removesuffix(" (thermodynamic)")
        h, x = (d, d + 1) if acid in {"HBr", "HCl"} and not aqueous_hx else (hydrogen(d), d)
        step(
            "Protonate the alkene; form a planar carbocation", ((a, b), (b, h), 0.35), ((h, x), x, -0.4)
        )
        # An obsolete E/Z tag on the new single bond can change canonical
        # ordering and spuriously trigger the face-resolution fallback.
        state.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)
        protonated = state
        oxonium = None
        if acid in {"HBr", "HCl"} and row.template != "alkene hydration":
            if aqueous_hx:
                x = d + 3
            if row.template.endswith(("addition with hydride shift", "addition with methyl shift")):
                donor = sites[3]
                hydride = row.template.endswith("hydride shift")
                migrating = hydrogen(donor) if hydride else sites[4]
                step("1,2 " + ("hydride" if hydride else "methyl") + " shift before halide capture",
                     ((donor, migrating), (a, migrating), 0.35))
                a = donor
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            step("Bromide captures the carbocation" if acid == "HBr" else "Chloride captures the carbocation",
                 (x, (x, a), 0.35))
            if (row.template not in _DIRECT_HX
                    and row.products[0] not in Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")):
                # Resolve only the atom where the C–X bond just formed.
                for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    state.GetAtomWithIdx(a).SetChiralTag(tag)
                    if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(state)).split("."):
                        break
        else:
            if alkyl_shift or row.template == "alkene hydration with hydride shift":
                group = row.template.split(" with ")[1]
                migrating = sites[4] if alkyl_shift else hydrogen(sites[3])
                step(f"1,2 {group} to a tertiary carbocation", ((sites[3], migrating), (a, migrating), 0.35))
                a = sites[3]
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            step("Water attacks the carbocation", (d + 1, (d + 1, a), 0.35))
            oxonium = state
            h = hydrogen(d + 1)
            step(
                "Remove a proton; regenerate hydronium",
                (d + 2, (d + 2, h), 0.35),
                ((d + 1, h), d + 1, -0.35),
            )
        if (row.template in _DIRECT
                and row.products[0] not in Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")):
            # Protonation fixes b before water or halide sets a. The local
            # neighbor orders persist from each event through the endpoint.
            tags = (Chem.ChiralType.CHI_UNSPECIFIED, Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
            for first, second in product(tags, repeat=2):
                state.GetAtomWithIdx(b).SetChiralTag(first)
                state.GetAtomWithIdx(a).SetChiralTag(second)
                if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(state)).split("."):
                    protonated.GetAtomWithIdx(b).SetChiralTag(first)
                    if oxonium is not None:
                        oxonium.GetAtomWithIdx(b).SetChiralTag(first)
                        oxonium.GetAtomWithIdx(a).SetChiralTag(second)
                    break
    elif kind in {"SN2", "SN1", "E1", "E2"}:
        a = sites[2] if kind in ("E1", "E2") else sites[1]
        neighbors = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()]
        if row.template.startswith(("sulfonate", "alkyl sulfonate")):
            leaving = [o for c, o, *_ in m.GetSubstructMatches(Chem.MolFromSmarts("[CX4]OS(=O)(=O)[#6]"))
                       if c == a]
            if len(leaving) != 1:
                raise ValueError("Expected one sulfonate oxygen at the reacting carbon.")
            x = leaving[0]
        else:
            x = next(i for i in neighbors if m.GetAtomWithIdx(i).GetAtomicNum() in (9, 17, 35, 53))
        departure = ((a, x), x, -0.45)
        if kind == "SN2":
            title = "Backside attack and simultaneous departure"
            if key in _exchange_donors:
                title = ("Iodide" if key != "NaBr" else "Bromide") + " attacks as the " + (
                    "C–O bond breaks to release sulfonate" if m.GetAtomWithIdx(x).GetAtomicNum() == 8
                    else "original halide leaves")
            backside(a, x, title)
        else:
            if kind in ("SN1", "E1"):
                step("Ionization to a planar carbocation", departure)
                state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if kind == "SN1":
                step("Water capture gives an oxonium ion", (d, (d, a), 0.35))
                h = hydrogen(d)
                step("A second water removes a proton", (d + 1, (d + 1, h), 0.35), ((d, h), d, -0.4))
            else:
                b = sites[1]
                h = hydrogen(b)
                moves = [(d, (d, h), 0.35), ((b, h), (a, b), -0.4)]
                if kind == "E2":
                    moves.append(departure)
                step(
                    "Concerted anti elimination" if kind == "E2" else "Deprotonation forms the alkene",
                    *moves,
                )
                for i in (a, b):
                    state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                if _diaryl_elimination(m, b, a):
                    bond = state.GetBondBetweenAtoms(a, b)
                    ends = (bond.GetBeginAtom(), bond.GetEndAtom())
                    refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIsAromatic())
                            for atom in ends]
                    for label, variant in zip(("E", "Z"), _bond_geometries(state, bond, refs)):
                        if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(variant)).split("."):
                            state = variant
                            title, before, moves, _ = steps[-1]
                            steps[-1] = (f"{title} · pathway to {label} alkene", before, moves, state)
                            break
                elif (kind == "E2" and not m.GetBondBetweenAtoms(a, b).IsInRing()
                      and any(bond.GetStereo() != Chem.BondStereo.STEREONONE
                              for bond in Chem.MolFromSmiles(row.products[0]).GetBonds())):
                    bond = state.GetBondBetweenAtoms(a, b)
                    refs = [next((n.GetIdx() for n in end.GetNeighbors()
                                  if n.GetIdx() not in (a, b) and n.GetAtomicNum() != 1), None)
                            for end in (bond.GetBeginAtom(), bond.GetEndAtom())]
                    if None not in refs:
                        for variant in _bond_geometries(state, bond, refs):
                            if row.products[0] in Chem.MolToSmiles(Chem.RemoveHs(variant)).split("."):
                                state = variant
                                steps[-1] = (*steps[-1][:3], state)
                                break
    else:
        raise ValueError("No verified arrow sequence for this transformation.")
    products = _fragments(state)
    if swap is not None and Counter(products) != _required(row.products + row.changes["coproducts"]):
        raise ValueError("Alcohol exchange replay disagrees with the complete product mixture.")
    if key in {"Furan [4+2]", "Diels-Alder"}:
        if Counter(map(Chem.CanonSmiles, products)) != Counter(map(Chem.CanonSmiles, row.products)):
            raise ValueError("Cycloaddition products differ from the predicted stereoisomer.")
        return steps
    if not _required(row.products) <= Counter(products):
        if (capture or key == "OsO4" or tethered) and not face and len(variants) == 2:
            return _path(m, key, row, face=1)
        raise ValueError("Arrow product differs from the predicted structure.")
    return steps


def _fragments(mol: Chem.Mol) -> list[str]:
    """Compare chemical identity, ignoring only external atom-map annotations."""
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    # Reparse both sides after removing explicit H: bridged stereoisomers
    # can otherwise retain different traversals from the reaction graphs.
    return [Chem.CanonSmiles(s) for s in Chem.MolToSmiles(Chem.RemoveHs(copy)).split(".")]


def _required(products) -> Counter:
    return Counter(s for text in products for s in _fragments(Chem.MolFromSmiles(text)))


def _check_path(steps, products, width: int) -> list[str]:
    """Check the complete path before exposing any step to a renderer."""
    from ._independent_review import _electron_check

    if not steps:
        raise ValueError("Empty arrow path.")
    previous = None
    checks = []
    for i, (_, before, moves, after) in enumerate(steps, 1):
        if previous is not None and _mapped_state(previous) != _mapped_state(before):
            raise ValueError(f"Step {i}: mapped input differs from the preceding intermediate.")
        if not moves:
            raise ValueError(f"Step {i}: missing electron transfers.")
        for source, target, _ in moves:
            for point in (source, target):
                ids = point if isinstance(point, tuple) else (point,)
                if (any(type(j) is not int or not 0 <= j < before.GetNumAtoms() for j in ids)
                        or isinstance(point, tuple) and (len(ids) != 2 or ids[0] == ids[1])):
                    raise ValueError(f"Step {i}: invalid arrow endpoint {point!r}.")
            if source == target or isinstance(source, tuple) and not before.GetBondBetweenAtoms(*source):
                raise ValueError(f"Step {i}: invalid arrow source {source!r} for {target!r}.")
        check = _electron_check(before, moves, after, width)
        if check != "pass":
            raise ValueError(f"Step {i}: independent electron ledger {check}; check maps, charges and arrows.")
        checks.append(check)
        previous = after
    missing = _required(products) - Counter(_fragments(previous))
    if missing:
        raise ValueError(f"Final state lacks predicted fragment(s): {dict(missing)}.")
    return checks


def _mapped_state(mol):
    """SMILES reserves zero for unmapped atoms; ledger index i has map i+1."""
    indexed = Chem.Mol(mol)
    for atom in indexed.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    return Chem.MolToSmiles(indexed)


def generate_mechanism(substrate, reagent, solvent="", temperature=None, *, show=True, enumerate_faces=False,
                       product_formula="", path_number=None, second=None):
    """Replay arrows for substitution, elimination, polar addition, selected shifts, cyclizations and hydrolyses.

    NaOEt, HCl, HBr and aqueous acid open simple terminal alkyl epoxides.
    Recognized prediction-only reagents retain candidates with status "no mechanism".
    NaCN, NaN3 and Me2Cu(CN)Li2 open selected epoxides. NaBH4 and LiAlH4 cover aldehydes and ketones.
    NaBH4 (excess) illustrates one order of transfers followed by protonation at workup.
    Luche illustrates formal 1,2 hydride transfer and workup without cerium speciation.
    For LDA then alkyl halide then water then NaBH4, supply the halide as
    second and leave new faces unresolved to replay both operations.
    RLi adds to simple carbonyls or opens a terminal epoxide before internal displacement of chloride.
    LiAlH4 ester, lactone and acid chloride replay includes two hydride transfers before workup.
    Simple N–H carboxamides have a formal amidate and imine pathway.
    Excess Grignard reagent adds twice to supported esters, lactones and acid chlorides.
    NaOH can generate an alkoxide for ring closure or hydrolyze simple esters.
    Self-aldol addition and condensation use two copies of the entered carbonyl.
    MeOH/H+ and EtOH/H+ show reversible ester formation; H2O/H+ can hydrolyze
    a simple ester. KH and NaH remove an acidic
    methylene proton. KF illustrates remote allylic attack. HBr on a primary
    benzyl alcohol illustrates direct displacement after protonation.
    HBr/ROOR shows one radical propagation cycle with single-electron arrows.
    Set enumerate_faces=True to compare both ketone faces even without a supplied
    stereocentre, or both halide capture faces for HCl/HBr on simple acyclic
    R–CH=CH2 and selected exocyclic methylenes. Br2 and Cl2 support anti addition and solvent capture in water
    or methanol. OsO4 shows syn addition and formal osmate ester hydrolysis.
    BH3 and BD3 show a representative trialkylborane and oxidative workup.
    Pd/C and Pt/C alkene hydrogenation returns surface_paths, not arrow steps.
    Mg then water checks insertion as a net edit and replays only workup.
    D2O quenches preformed methyl or primary alkyl Grignards. NaNH2 in liquid
    ammonia removes a terminal alkyne proton. Br2 also supports tethered bromoethers. Read paths separately;
    atom numbers start at zero. In mapped_before and mapped_after, SMILES map
    numbers are one higher than the ledger indices, including transferred H.
    Use product_formula to replay only formula-compatible groups.
    Set path_number to a one-based candidate number to replay just that route.
    For alkoxide/OTs supply the alkoxide anion as second, omitting the spectator cation.
    ICH2ZnI/ether shows concerted methylene transfer. Br2/FeBr3 shows
    replacement of an aromatic hydrogen on a single benzene ring.
    Use second for the amine in primary amine/H+, secondary amine/H+ or
    alkylamine/SNAr, RMgX in Grignard, benzene in H2SO4/benzene, or the
    cyanoalkene in Furan [4+2]. MsCl/base replays alcohol activation with pyridine.
    Ethylene glycol/H+ protects the selected carbonyl; H2O/H+ hydrolyzes
    ethylene glycol acetals and ketals, releasing the diol.
    Beckmann starts at a free ketoxime, Curtius at an acyl azide and
    Baeyer-Villiger at a ketone with mCPBA. Migration retains local geometry.
    The full candidate table and its original ranking remain available.
    """
    m = molecule(substrate)
    report = predict_reaction(m, reagent, solvent, temperature, second=second, enumerate_faces=enumerate_faces,
                              product_formula=product_formula)
    key = report["reagent"]
    if report.get("named_substrate"):
        second, m = m, molecule(report["named_substrate"])
    if not isinstance(second, Chem.Mol):
        second = report["resolved_partner"]
    solvent = report["resolved_solvent"]
    from ._role_flow import _available
    notes = list(report["notes"])
    if _available(report):
        notes.append("Separate operations: later reagents are reserved and earlier byproducts are isolated. "
                     "Hydrides are formal equivalents; negative nitrogen charges represent metal-bound "
                     "states, not free dianions. Proton relays omit intervening solvent molecules.")
    candidates = report["candidates"]
    if report["reagent"] == "NaOH/H2O then H3O+":
        notes.append("Hydronium is reserved for the separate acid workup. The order shown for "
                     "multiple sites is illustrative. Alkali metal and acid counterions are omitted.")
    if not candidates.empty and "complete ester saponification" in candidates.template.values:
        notes.append("One hydroxide is consumed per ester. The order shown for multiple sites is illustrative. "
                     "The carboxylate remains deprotonated until a separate acid workup.")
    if path_number is not None:
        if (isinstance(path_number, bool) or not isinstance(path_number, Integral)
                or not 1 <= path_number <= len(candidates)):
            raise ValueError("Choose a one-based path number from the candidate list.")
        notes.append(f"Only path {path_number} was requested. This selection does not change the ranking.")
    exchange = key in _exchange_donors and not candidates.empty and candidates.template.isin(
        {f"alkyl sulfonate SN2 ({key})", "halide to bromide" if key == "NaBr" else "halide to iodide"}).all()
    if key not in _donors and key not in _surface_keys and not exchange and not _available(report):
        notes.append(f"{key} is recognized for prediction, but arrow replay is not supported.")
        if show:
            print(notes[-1])
        return dict(report, status="no mechanism", steps=pd.DataFrame(), notes=notes)
    if key in _surface_keys:
        paths = {i: stages for i, stages in report["surface_paths"].items()
                 if path_number is None or i == path_number}
        notes.append("Surface steps describe a net syn addition, not electron-pair arrows or "
                     "individual metal intermediates. Only mapped alkene reductions are checked.")
        if show:
            for i, stages in paths.items():
                print(f"Surface path {i}: " + " ".join(stages))
        return dict(report, surface_paths=paths, steps=pd.DataFrame(), notes=notes,
                    status="surface model" if paths else "no mechanism")
    if key == "P2O5":
        notes.append("One possible formal activation sequence, not an established elementary pathway. "
                     "A P4O10 cage represents empirical P2O5 and takes up one water equivalent. "
                     "The phosphorus species and proton transfer order are illustrative.")
    if key == "Mg then water":
        notes.append("Partial replay: Mg insertion is checked only as a net change. Arrows start "
                     "at the aryl Grignard workup, not metal insertion. MgX+ and OH− represent the salt.")
    if key == "Hg(OAc)2/H2O":
        notes.append("Straight-chain monoalkynes only. HgOAc+ and acetate represent Hg(II) "
                     "activation and water capture together, not a free vinyl cation. Assume "
                     "protonolysis and an aqueous acid shuttle. Ligand exchange and enol geometry "
                     "are not assigned.")
    alkyne_path = not candidates.empty and "alkyne_path" in candidates.iloc[0].changes
    if key in {"BH3", "BD3"} and not alkyne_path:
        notes.append("One illustrative trialkylborane uses three copies of the same alkene and "
                     "approach. This does not predict the degree of alkylation or a face preference. "
                     "Hydroperoxide (from H2O2/base) and water are reserved for later workup. "
                     "B(OH)3 and hydroxide are formal balance species, not a borate speciation model. "
                     "Arrow panels show only reacting fragments, retaining the full ledger indices.")
    if key in {"Grignard", "RLi"} and m.HasSubstructMatch(Chem.MolFromSmarts("[N;D3;H0]")):
        notes.append("The neutral tertiary amine assumes isolation as the free base. Acidic solution "
                     "can protonate nitrogen; coordination and salt equilibria are omitted.")
    if key == "PBr3" and not candidates.empty:
        notes.append("One alcohol substitution is shown via the protonated intermediate. "
                     "Further reactions of HOPBr₂ and base-assisted pathways are omitted.")
    if key == "Grignard":
        if any(a.GetAtomicNum() == 14 for a in m.GetAtoms()):
            notes.append("Protected carbonyl replay assumes the TBS ether survives a brief, mild workup. "
                         "Prolonged acid exposure can remove it.")
        notes.append("The C–Mg bond is polarized toward nucleophilic carbon. Hydronium in the "
                     "ledger is reserved for later workup: adding acid first would quench RMgX. "
                     "MgX+ represents the counterion; aggregation and coordination are omitted.")
        if "ester Grignard acyl substitution" in candidates.template.values:
            notes.append("The ester alkoxy group gives a separate alcohol during workup. "
                         "The candidate lists the alcohol derived from the acyl carbon.")
    if key in _carbonyl_keys - {"Grignard"}:
        notes.append("Hydronium and water represent acid catalysis and proton transfers. "
                      "A replay does not establish an equilibrium composition or facial preference.")
    if key == "H2O/H+" and candidates.template.isin(
            ["cyclic acetal deprotection", "cyclic ketal deprotection"]).any():
        notes.append("Aqueous acid opens the acetal and releases ethylene glycol. The free "
                     "carbonyl is shown; hydration and hemiacetal equilibria are not modeled.")
    if key in {"OsO4", "OsO4 then H+"}:
        notes.append("Formal osmate ester hydrolysis with water represents workup. The Os(VI) "
                     "product is bookkeeping, not a speciation assignment. Catalyst regeneration is omitted.")
    if key == "H3O+ then TsOH":
        notes.append("Hydronium/water represents the proton shuttle in both stages. Switch from "
                     "aqueous hydrolysis to catalytic TsOH with water removal after the aldehyde forms.")
    if key == "H2SO4/benzene":
        notes.append("Direct trapping by excess benzene is shown. Rearrangements and further alkylation "
                     "are not ruled out by this replay.")
    if key == "primary amine/H+":
        notes.append("Isolated acyclic aliphatic carbonyls and straight-chain primary alkylamines. "
                     "Hydronium and water illustrate proton transfers. Dehydration can give both "
                     "imine geometries when the carbon substituents are distinguishable.")
    if key == "MsCl/base":
        notes.append("Pyridine represents the base. Substitution at sulfur is shown as a net "
                     "displacement. The alcohol oxygen remains between carbon and sulfur.")
    if key == "Furan [4+2]":
        notes.append("Three electron pairs move in one step. Both partners react suprafacially; "
                     "the relative positions of the alkene substituents are retained.")
    if key == "Br2/FeBr3":
        notes.append("FeBr3 polarizes Br2. The replay omits iron coordination and shows the bromide "
                     "of FeBr4− as Br−. One resonance contributor represents the arenium ion; "
                     "deprotonation gives HBr and regenerates the catalyst.")
    if key == "ICH2ZnI/ether":
        notes.append("The two C–C bonds form from the same face in one step. ZnI2 is shown using "
                     "formal covalent bonds. No free carbene or separate carbocation is assumed.")
    if key == "D2O":
        notes.append("Net transfer from D2O to a preformed Grignard. MgX+ and OD− represent the salt "
                     "for atom and charge balance; coordination and aggregation are not modeled.")
    if exchange:
        notes.append("The incoming halide and the departing anion are explicit. The alkali cation is "
                     "a spectator. The arrows show one displacement, not the position of equilibrium.")
    if key == "NaCCH":
        notes.append("Acetylide can attack carbon or remove a beta hydrogen. Use a dry medium. "
                     "Elimination gives acetylene; the sodium counterion is omitted.")
    if key == "NaNH2":
        notes.append("The replay assumes one equivalent of sodium amide in liquid ammonia; Na+ is omitted.")
    if key in _CYCLIC_HCL:
        notes.append("The two resonance drawings describe one allylic ion, not two successive intermediates. "
                     "Chloride can attack either end. Path numbers distinguish routes even when products coincide.")
        if key == "HCl/FeCl3":
            notes.append("Net HCl addition only. Iron coordination and catalyst turnover are not shown.")
    if key in ("Br2", "Cl2") and not alkyne_path:
        notes.append("For local addition, the bridge shields one face. Backside attack breaks the carbon–halogen bond "
                     "at the attacked site. Inversion is spatial; a CIP letter need not change.")
    radical = key in {"HBr/ROOR", "NBS/hv", "Br2/hv"}
    if radical:
        notes.append("Fishhooks move one electron each. Starts after initiation and shows one propagation cycle; termination omitted.")
    if "secondary alcohol bromination" in report["candidates"].template.values:
        notes.append("One possible ionization path is shown. Concerted substitution and elimination can compete.")
    if key == "Me2Cu(CN)Li2":
        notes.append("Formal methyl transfer: Me2Cu− and spectator cyanide represent the cyanocuprate "
                     "inventory, not its solution structure. Hydronium is reserved for later workup. "
                     "Inversion describes spatial geometry, not a required R/S change.")
    elif "epoxide opening" in report["candidates"].mechanism.values:
        notes.append("Water represents later workup. Inversion describes spatial geometry, not a required R/S change.")
    if key == "RLi" and "organolithium addition" in candidates.template.values:
        notes.append("Formal C–Li transfer; aggregation and coordination omitted. Hydronium is reserved "
                     "for separate workup. Acid present initially would quench the reagent.")
    if key == "LiAlH4" and "LiAlH4 amide reduction" in candidates.template.values:
        notes.append("For simple N–H amides, one formal amidate-to-imine pathway is shown. "
                     "Separate donors and the Al–O–Al fragment track atoms, not required equivalents "
                     "or actual aggregate structures. Water is for later workup only. Further salt "
                     "hydrolysis and possible primary amide dehydration are not modeled.")
    elif key == "LiAlH4" and candidates.template.isin(_ACYL_REDUCTIONS).any():
        notes.append("Acyl reduction takes two hydride transfers. Separate AlH4− donors are bookkeeping, not "
                     "required equivalents. Water represents later workup; coordination and subsequent "
                     "inorganic reactions are omitted.")
    elif key == "NaBH4/CeCl3":
        notes.append("Formal Luche 1,2 transfer. BH4− represents a hydride donor and water represents later "
                     "workup. Cerium coordination, actual boron species and competing 1,4 pathways are omitted. "
                     "The arrows do not select a face.")
    elif key in {"NaBH4", "LiAlH4"}:
        notes.append("Formal single hydride transfer. Water represents later workup only; metal coordination and subsequent inorganic reactions omitted.")
    if key == "NaBH4 (excess)":
        notes.append("One illustrative order, not a rate prediction. A separate BH4− represents each "
                     "hydride transfer for bookkeeping, not required equivalents. Water represents "
                     "later workup; boron coordination and actual borate species are omitted.")
    if key == "LDA then alkyl halide then water then NaBH4":
        notes.append("Ledger inventory only: the halide enters after enolization. Isolate the neutral "
                     "ketone after aqueous workup before adding borohydride. Water drawn in the ledger "
                     "supplies the final proton. Separated salts are retained for atom accounting. "
                     "No C/O or facial preference or boron speciation is inferred.")
    if not radical and key not in {"D2O", "KH", "NaH", "RLi", "KF"}:
        notes.append(
            "Schematic 2D arrows; explicit transferring H is representative. Some counterions may be omitted. Only selected shifts are modeled. Paths are formal possibilities, not evidence that unstable cations form."
        )
    rows = []
    aqueous_hx = _aqueous_ring_capture(m, key, _normalize(solvent))
    for path, r in enumerate(candidates.itertuples(), 1):
        if path_number is not None and path != path_number:
            continue
        if r.assessment == "mechanistically unfavorable":
            notes.append(f"Path {path} is mechanistically unfavorable. {r.assessment_reason}")
        if key == "MsCl/base" and solvent.strip().lower() not in {"", "pyridine"}:
            notes.append(f"Path {path} withheld: the base in this replay is pyridine.")
            continue
        if key == "NaNH2" and "".join(solvent.lower().split()) not in {
                "", "nh3", "nh3(l)", "ammonia", "liquidammonia", "liquidnh3"}:
            notes.append(f"Path {path} withheld: only liquid ammonia is supported for this replay.")
            continue
        if "acid_epoxide" in r.changes and not r.changes.get("opening_replay"):
            notes.append(f"Path {path} withheld: acidic epoxide opening is prediction only.")
            continue
        if r.mechanism == "bridged elimination":
            notes.append(f"Path {path} withheld: near-syn cage elimination has no anti E2 replay.")
            continue
        if (key == "NaNH2" and r.mechanism == "E2" and "conjugated_enone" not in r.changes
                and "allylic_path" not in r.changes):
            notes.append(f"Path {path} withheld: a direct E2 sketch would skip alcohol deprotonation and workup.")
            continue
        try:
            if r.mechanism == "E2":
                from ._independent_review import _fixed_anti_endpoint
                anti = _fixed_anti_endpoint(m, r)
                if anti is not None and not Chem.MolFromSmiles(r.products[0]).HasSubstructMatch(
                        anti, useChirality=True):
                    raise ValueError("Product contradicts fixed anti geometry or retained configuration.")
            if key == "NaNH2" and "conjugated_enone" in r.changes:
                from ._base_paths import _halo_ketone
                if not any(t["sites"] == r.sites and t["products"] == r.products
                           for t in _halo_ketone(m, "", []) or []):
                    raise ValueError("The alkene does not follow from anti elimination at these sites.")
            steps = _path(m, key, r, partner=molecule(second) if second is not None else None,
                          aqueous_hx=aqueous_hx)
            expected = r.products + r.changes["coproducts"] if key == "PBr3" else r.products
            checks = _check_path(steps, expected, 1 if radical else 2)
        except (ValueError, KeyError, StopIteration) as exc:
            notes.append(f"Path {path} withheld: {exc or 'incomplete atom mapping'}")
            continue
        for i, (title, before, moves, after) in enumerate(steps, 1):
            # For new bonds draw toward the acceptor atom; retain the exact
            # destination bond in the machine-readable electron ledger.
            arrows = []
            for source, target, bend in moves:
                if not radical and isinstance(target, tuple) and not before.GetBondBetweenAtoms(*target):
                    # Bond order in the ledger is arbitrary. Aim at the end
                    # outside the donating atom or bond, even for reversed pairs.
                    donors = source if isinstance(source, tuple) else (source,)
                    target = target[0] if target[1] in donors else target[1]
                arrows.append((source, target, bend))
            if show:
                if key in {"BH3", "BD3", "NaBH4 (excess)"}:
                    before.SetBoolProp("_focus_arrows", True)
                draw_mechanism(before, arrows, True, f"{path}.{i} {r.mechanism} · {title}",
                               single_electron=radical)
            _, charge, electrons = _inventory(after)
            rows.append(
                dict(
                    path=path,
                    step=i,
                    mechanism=r.mechanism,
                    rank=r.rank,
                    action=title,
                    before=Chem.MolToSmiles(before),
                    after=Chem.MolToSmiles(after),
                    mapped_before=_mapped_state(before),
                    mapped_after=_mapped_state(after),
                    transfers=[(s, t) for s, t, _ in moves],
                    drawing_arrows=arrows,
                    arrow_guide="; ".join(
                        f"{j}: {_point(s)} → {_point(t)}" for j, (s, t, _) in enumerate(moves, 1)
                    ),
                    electrons_per_arrow=1 if radical else 2,
                    independent_electrons=checks[i-1],
                    charge=charge,
                    electrons=electrons,
                    verified=True,
                )
            )
        if show:
            draw_mechanism(steps[-1][-1], numbering=True, title=f"Path {path} · {r.rank} products")
    count = len({r["path"] for r in rows})
    return dict(
        status="no mechanism"
        if not rows
        else "partial"
        if key == "Mg then water" or (path_number is None and count < len(candidates))
        else report["status"],
        reasoning=report["reasoning"],
        context=report["context"],
        evidence=report["evidence"],
        carbonyl_selectivity=report["carbonyl_selectivity"],
        product_formula=report["product_formula"],
        excluded=report["excluded"],
        notes=notes,
        candidates=candidates,
        steps=pd.DataFrame(rows),
    )
