"""Qualitative evidence for individual pathways, separate from relative rank."""
from rdkit import Chem

_DIRECT_HX = {"alkene hydrohalogenation", "HCl addition"}
_DIRECT = {"alkene hydration", *_DIRECT_HX}
_POLAR = {"HCl", "HBr", "H2O/H+"}
_SMALL_ALKOXIDES = {"NaOMe", "NaOEt"}


def _minor_groups(rows):
    """A lower-ranked route alone cannot classify a product reached another way."""
    if not any(row["rank"] == "favored" for row in rows):
        return []
    assessments = {}
    for row in rows:
        assessments.setdefault(row["products"], set()).add((row["rank"], row["assessment"]))
    return [group for group, evidence in assessments.items()
            if evidence == {("alternative", "minor candidate")}]


def _product_label(row, minor_groups):
    if row.products in minor_groups:
        return "Predicted minor"
    if row.assessment == "plausible, uncertain" and row.rank == "unranked":
        return "Plausible, unranked"
    return row.rank


def _polar(mol, row, shifts):
    rx = row["template"]
    if rx in shifts:
        return "plausible, uncertain", (
            "Migration can give a more substituted carbocation. The competition with direct capture "
            "is unresolved under the stated conditions.")
    if rx not in _DIRECT:
        return
    site, other = (mol.GetAtomWithIdx(row["sites"][i][1]) for i in (1, 2))
    if site.GetDegree() == 1 and other.GetDegree() > 1:
        return "mechanistically unfavorable", (
            f"This orientation puts positive charge on terminal C[{site.GetIdx()}], an unstabilized "
            "primary site. The opposite protonation avoids that penalty. Do not infer a detectable "
            "minor product from this formal route.")
    if shifts:
        if row["rank"] == "alternative" and rx in _DIRECT_HX:
            return "minor candidate", (
                "Halide can trap the initial secondary carbocation before migration. The model "
                "favors the rearranged route, but direct capture need not be absent.")
        return "plausible, uncertain", (
            "Direct attack can trap the initial carbocation before a 1,2 shift. The extent of "
            "capture versus rearrangement is unknown.")
    if site.GetDegree() == 2 and other.GetDegree() == 3:
        return ("minor candidate" if row["rank"] == "alternative" else "plausible, uncertain"), (
            f"This orientation develops secondary cation character at C[{site.GetIdx()}] rather "
            "than tertiary at the other end. Both sites are substituted, so the less favored "
            "orientation can compete. The ratio is unknown.")


def _directors_disfavor(mol, site):
    """Methoxy and nitro on a single benzene, both directing away from this position."""
    if mol.GetRingInfo().NumRings() != 1:
        return False
    pattern = Chem.MolFromSmarts("[CH3]Oc1[cH][cH]c([N+](=O)[O-])[cH][cH]1")
    match = mol.GetSubstructMatch(pattern)
    return bool(match and len(match) == mol.GetNumAtoms()
                and mol.GetBondBetweenAtoms(site, match[5]) is not None)


def _carbon_neighbors(atom):
    return sum(a.GetAtomicNum() == 6 for a in atom.GetNeighbors())


def _allylic_reason(mol, row):
    match = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH;R]=[C;R;H0]-[CH;R]=[CH;R]"))
    if match and sum(a.GetDegree() > 2 for a in mol.GetAtoms()) == 1:
        remote = row["template"].startswith("conjugated diene 1,4")
        protonated = row["sites"][1 if remote else 2][1]
        if protonated == match[3]:
            return ("Protonation at this end gives two secondary allylic contributors rather than "
                    "access to a tertiary one. This channel is less supported; 1,2 and 1,4 capture "
                    "can converge on the same product.")
        if remote:
            return ("Remote chloride capture can leave the more substituted double bond. "
                    "This alone does not establish equilibration or exclusive 1,4 addition.")
        return ("The tertiary end of the allylic ion can trap chloride directly. Reionization "
                "could change the distribution; the extent of equilibration is unknown.")
    return ("An allylic ion permits capture at either end. Different routes can reach the same "
            "product; path counts do not establish abundance.")


def _assess(mol, key, rows, simple, incomplete):
    """Keep even strongly disfavored formal paths inspectable, never as measured yields."""
    shifts = {r["template"] for r in rows if r["template"].endswith(
        ("with methyl shift", "with ethyl shift", "with hydride shift"))}
    mechanisms = {r["mechanism"] for r in rows}
    for row in rows:
        rx, kind, rank = row["template"], row["mechanism"], row["rank"]
        result = None
        if incomplete:
            result = "not assessed", "Enumeration or structural review was incomplete."
        elif rank == "favored":
            result = "favored candidate", "Preferred by the model, not a measured major product or yield."
        elif rank == "alternative" and row.get("site_disadvantage"):
            result = "minor candidate", row["site_disadvantage"]
        elif rank == "alternative" and "ylide_transfer" in row["changes"]:
            result = "minor candidate", (row["selectivity"] +
                " The less favored oxaphosphetane geometry can still form; no ratio is inferred.")
        elif "heck" in row["changes"] and rank == "alternative":
            result = "minor candidate", (
                "The linear Z alkene places both substituents on the same side, increasing crowding."
                if row["changes"]["heck"] == "Z" else
                "Branched insertion competes with the usual linear orientation of this electron-poor alkene.")
        elif key == "Br2/hv" and rank == "alternative" and row["changes"].get("allylic_abstraction") is False:
            result = "minor candidate", (
                "Within direct radical substitution this site lacks the resonance stabilization "
                "of the competing allylic radical.")
        elif row["changes"].get("vinyl_bromide") == "E" and rank == "alternative":
            result = "minor candidate", (
                "The added H and Br are on the same side. The one-equivalent course model "
                "usually favors opposite sides but does not exclude this geometry.")
        elif "allylic_path" in row["changes"]:
            if key == "HBr":
                diene = Chem.MolFromSmiles(row["products"][0])
                conjugated = diene.HasSubstructMatch(Chem.MolFromSmarts("C=C-C=C"))
                detail = ("Conjugation can stabilize this diene." if conjugated else
                          "The double bonds are isolated, without the stabilization of a conjugated diene.")
                if "shift" in kind:
                    detail += " Migration sacrifices allylic stabilization of the cation."
                result = "plausible, uncertain", detail + " Product stability alone does not set the reaction rate."
            elif key == "AgNO3":
                result = "plausible, uncertain", "Halide trapping can aid ionization, but solvent capture can compete."
            else:
                result = "plausible, uncertain", (
                    "The new diene is conjugated with the ketone. A stepwise enolate route is also possible."
                    if kind == "1,4 elimination" else
                    "Amide can act as a base or a nucleophile. The structure alone does not decide between them.")
        elif key in _POLAR and simple:
            result = _polar(mol, row, shifts)
        elif key == "HBr/ROOR" and rx == "alternative radical HBr addition" and simple:
            result = "mechanistically unfavorable", (
                "This orientation leaves a primary carbon radical rather than the more substituted "
                "radical. It is not evidence of a competing ionic reaction.")
        elif (kind in {"halohydrin", "haloether"} and rank == "alternative"
              and _carbon_neighbors(mol.GetAtomWithIdx(row["sites"][1][1]))
              < _carbon_neighbors(mol.GetAtomWithIdx(row["sites"][2][1]))):
            result = "minor candidate", (
                "Backside opening at the less substituted carbon is possible, but solvent attack "
                "usually favors the carbon with more positive character. No ratio is predicted.")
        elif kind == "halogenation" and "haloether" in mechanisms and rank == "alternative":
            result = "plausible, uncertain", (
                "Halide can open the halonium ion instead of methanol. Their relative concentrations "
                "and nucleophilicities affect the amount of dihalide.")
        elif key == "Br2/FeBr3" and rx == "aromatic bromination" and _directors_disfavor(mol, row["sites"][1][1]):
            result = "mechanistically unfavorable", (
                "This site is meta to methoxy and ortho to nitro. Both directors favor the other "
                "pair of equivalent positions.")
        elif kind == "allylic capture":
            result = "plausible, uncertain", _allylic_reason(mol, row)
        elif "carbonate_ethylation" in row["changes"] and rank == "alternative":
            result = "minor candidate", (
                "Carboxylate attack can form the ester. The course model favors phenoxide "
                "attack when both oxygens have been deprotonated; no ratio is known.")
        elif key == "NaCCH" and kind == "E2" and rank == "alternative" and "SN2" in mechanisms:
            result = "minor candidate", (
                "Acetylide can remove a beta H, but its small size and access to the primary "
                "carbon favor backside substitution under these conditions.")
        elif kind == "E2" and key in _SMALL_ALKOXIDES and rank == "alternative":
            beta, alpha = (mol.GetAtomWithIdx(row["sites"][i][1]) for i in (1, 2))
            if any(r["mechanism"] == "E2" and r["rank"] == "favored"
                   and r["sites"][2] == row["sites"][2]
                   and _carbon_neighbors(mol.GetAtomWithIdx(r["sites"][1][1])) > _carbon_neighbors(beta)
                   for r in rows):
                result = "minor candidate", (
                    f"Removal of an anti beta H at C[{beta.GetIdx()}] gives a less substituted "
                    f"alkene at C[{alpha.GetIdx()}]. The small base generally favors the competing "
                    "more substituted alkene; this is not a measured ratio.")
        elif key in {"EtOH", "MeOH"} and kind in {"SN1", "E1"} and {"SN1", "E1"} <= mechanisms:
            result = "plausible, uncertain", (
                "Solvent capture and beta proton loss can compete after ionization. The solvent "
                "alone does not establish the product ratio.")
        elif rx == "imine formation" and row["stereo"].startswith(("E:", "Z:")):
            result = "plausible, uncertain", (
                "Both C=N geometries are possible. Crowding alone cannot establish the solution composition.")
        elif row.get("crowded_face") and rank == "alternative":
            result = "plausible, uncertain", (
                "Syn delivery from the crowded face is still possible. The steric estimate does "
                "not quantify the amount of this diastereomer.")
        row["assessment"], row["assessment_reason"] = result or (
            "not assessed", "No separate pathway assessment is available for this case.")
