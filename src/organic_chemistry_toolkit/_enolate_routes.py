"""Intramolecular and crossed enolate reactions with explicit carbon sources."""

from rdkit import Chem


def _activated_site(mol):
    """One saturated 1,3-diketone or beta-keto ester, without other handles."""
    if len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
            or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None
    if sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 2:
        return None
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts(
        "[CX4][C](=O)[CH,CH2;X4][C](=O)[CX4,$([OX2][CX4])]"))
    for match in matches:
        if all(a.GetAtomicNum() != 8 or a.GetIdx() in match for a in mol.GetAtoms()):
            return match[3]
    return None


def _families():
    for size in (5, 6):
        chain = "".join(f"[CX4:{i}]" for i in range(4, size + 2))
        bridge = f"{chain}[C:{size + 2}](=[O:9])"
        yield (
            f"diethyl Dieckmann {size}-membered closure",
            "[CH3:14][CH2:10][O:11][C:1](=[O:2])[CH2:3]" + bridge + "[O:12][CH2:13][CH3:15]"
            ">>[C:14][C:10][O:11][C:1](=[O:2])[CH:3]1" + bridge + "1.[OH:12][C:13][C:15]",
            "[CH3:14][CH2:10][O:11][C:1](=[O:2])[CH:3]1" + bridge + "1"
            ">>[C:14][C:10][O:11][C:1](=[O:2])[CH2:3]" + bridge + "OCC",
            "Ethoxide and ethanol, then mild protonation. An ester enolate attacks the other ester. "
            "The remaining alpha H allows enolate trapping. Ethanol is the net coproduct.",
            ("CCOC(=O)" + "C"*(size-1) + "C(=O)OCC",),
            ("CCOC(=O)C1" + "C"*(size-2) + "C1=O", "CCO"),
        )
        # Methyl ketone donor: its carbonyl is now inside the new ring.
        tether = "".join(f"[CX4;!R:{i}]" for i in range(4, size + 1))
        yield (
            f"keto ester Claisen {size}-membered closure",
            "[CH3:1][C:2](=[O:3])" + tether + "[C:7](=[O:8])[O:9][CH3:10]"
            ">>[CH2:1]1[C:2](=[O:3])" + tether + "[C:7]1=[O:8].[OH:9][CH3:10]",
            "[CH2:1]1[C:2](=[O:3])" + tether.replace(";!R", ";R1") + "[C:7]1=[O:8]"
            ">>[CH3:1][C:2](=[O:3])" + tether.replace(";!R", "") + "[C:7](=[O:8])OC",
            "Form the terminal ketone enolate, cyclize onto the methyl ester and expel methoxide. "
            "Protonate after trapping the diketone enolate. Other enolates can compete.",
            ("CC(=O)" + "C"*(size-3) + "C(=O)OC",),
            ("O=C1CC(=O)" + "C"*(size-3) + "1", "CO"),
        )
    yield (
        "cyclic ethyl beta-keto ester hydrolysis and decarboxylation",
        "[CX4:1]@[C;r5,r6:2](=[O:3])@[CX4;R1;H0,H1;!$(C[!#6]):4]-!@[C:5](=[O:6])[O:7][CH2:8][CH3:9]"
        ">>[C:1][C:2](=[O:3])[C:4].[O:6]=[C:5]=O.[OH:7][C:8][C:9]",
        "[CX4:1]@[C;r5,r6:2](=[O:3])@[CH;R1:4]-!@[CX4:10]"
        ">>[C:1][C:2](=[O:3])[C:4]([C:10])C(=O)OCC",
        "Hydrolyze the ethyl ester, acidify and heat. Loss of carbon dioxide gives an enol, "
        "then a ketone. Configuration at the enolized carbon is unresolved. "
        "Reverse proposal limited to alpha-alkylated ketones.",
        ("CCOC(=O)C1(C)CCCC1=O",), ("CC1CCCC1=O", "CCO", "O=C=O"),
    )
    for label, head, stock, product in (
        ("formylation", "[CH:5]", "CCOC=O", "O=CC1CCCCC1=O"),
        ("acylation", "[CX4:10][C:5]", "CCOC(=O)CC", "CCC(=O)C1CCCCC1=O"),
    ):
        yield (
            "cyclic ketone alpha " + label,
            "[CX4:1]@[C;r5,r6:2](=[O:3])@[CH2:4]." + head + "(=[O:6])[O:7][CH2:8][CH3:9]"
            ">>[C:1][C:2](=[O:3])[CH:4][C:5](=[O:6])" + ("[C:10]" if label == "acylation" else "")
            + ".[OH:7][C:8][C:9]",
            "[CX4:1]@[C;r5,r6:2](=[O:3])@[CH:4]-!@" +
            ("[C:5](=[O:6])[CX4:10]" if label == "acylation" else "[CH:5]=[O:6]") +
            ">>[C:1][C:2](=[O:3])[CH2:4]." + head + "(=[O:6])OCC",
            "Preform the cyclic ketone enolate, then add the ethyl ester. Ethoxide leaves. "
            "Protonate the stabilized enolate; the drawn keto form can enolize. Check self-condensation.",
            ("O=C1CCCCC1", stock), (product, "CCO"),
        )
    yield (
        "fused intramolecular Michael addition",
        "[O:1]=[C;r5,r6:2]@[CH2:3]@[CH:4]-!@[CH2:5][C:6](=[O:7])[CH:8]=!@[CH,CH2:9]"
        ">>[O:1]=[C:2][CH:3]1[CH:4][CH2:5][C:6](=[O:7])[CH2:8][C:9]1",
        "[O:1]=[C;r5,r6:2]@[CH;R2:3]1[CH;R2:4][CH2;R1:5][C:6](=[O:7])[CH2:8][CH,CH2;R1:9]1"
        ">>[O:1]=[C:2][CH2:3][CH:4][CH2:5][C:6](=[O:7])[CH:8]=[C:9]",
        "The ring enolate attacks the tethered enone beta carbon, closing a six-membered ring. "
        "Protonate the new enolate. Other enolates can compete; no junction stereochemistry assigned.",
        ("C=CC(=O)CC1CCCC(=O)C1",), ("O=C1CCC2C(=O)CCCC2C1",),
    )
    ketone = "[CX4;R1:1]@[C;r5,r6;R1:2](=[O:3])@[CH2;R1:4]@[CH2;R1:5]"
    ether = "[C:1][C:2]([O:3][Si](C)(C)C)=[CH:4][CH2:5]"
    query = "[CX4;R1:1]@[C;r5,r6;R1:2]([O:3][Si]([CH3])([CH3])[CH3])=@[CH;R1:4]@[CH2;R1:5]"
    yield (
        "cyclic silyl enol ether formation",
        ketone + ">>" + ether,
        query + ">>[C:1][C:2](=[O:3])[CH2:4][CH2:5]",
        "Enolize the ketone and trap oxygen with trimethylsilyl chloride. "
        "Compare other enolates. The temporary silyl group is supplied by reagent.",
        ("O=C1CCCCC1",), ("C[Si](C)(C)OC1=CCCCC1",),
    )
    yield (
        "Saegusa-Ito oxidation",
        query + ">>[C:1][C:2](=[O:3])[CH:4]=[CH:5]",
        "[CX4;R1:1]@[C;r5,r6;R1:2](=[O:3])@[CH;R1:4]=@[CH;R1:5]>>" + ether,
        "Palladium(II) acetate converts the cyclic trimethylsilyl enol ether to an enone. "
        "The palladium enolate needs a suitable beta H. Metal and silicon byproducts omitted.",
        ("C[Si](C)(C)OC1=CCCCC1",), ("O=C1C=CCCC1",),
    )
