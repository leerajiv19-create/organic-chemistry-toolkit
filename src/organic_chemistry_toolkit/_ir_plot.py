"""Mid-IR teaching bands and transmittance plots. No measured intensities inferred."""

import numpy as np
from rdkit import Chem


def _ir_bands(mol):
    """Representative centres, relative absorbances, FWHM (cm⁻¹), assignments."""
    bands = []

    def has(query):
        return mol.HasSubstructMatch(Chem.MolFromSmarts(query))

    def add(label, *peaks):
        bands.extend((*peak, label) for peak in peaks)

    if has("[CH3]"):
        add("CH₃ stretch", (2962, 55, 27), (2874, 32, 25))
        add("CH₃ bend", (1455, 28, 23), (1376, 32, 19))
    if has("[CH2;X4]"):
        add("CH₂ stretch", (2926, 55, 28), (2854, 37, 24))
        add("CH₂ bend", (1465, 25, 20), (1300, 12, 22))
    if has("[CH;X4]"):
        add("C–H stretch", (2890, 21, 27))
    if has("[CH2][CH2][CH2][CH2]"):
        add("CH₂ rocking", (722, 19, 16))
    if has("[OH][CX4,c]"):
        add("O–H stretch", (3370, 87, 325))
        add("O–H bend", (1410, 18, 34), (665, 26, 155))
        center = 1220 if has("[OH]c") else 1150 if has("[OH][CX4;H0]") else 1100 if has("[OH][CH]") else 1055
        add("C–O stretch", (center, 80, 17))
    if has("[CH3][CH2][OH]"):
        add("C–C–O modes", (1090, 46, 17), (880, 35, 14))
    if has("[CX4]O[CX4]"):
        add("C–O–C stretch", (1115, 70, 29), (1060, 26, 23))
    if has("cO[CX4]"):
        add("Aryl ether", (1245, 65, 21), (1040, 44, 19))
    if has("[CH,CH2]=C"):
        add("=C–H stretch", (3075, 22, 21))
    if has("C=C"):
        add("C=C stretch", (1645, 24, 18))
    if has("[CH2]=[CH]"):
        add("Vinyl bend", (990, 65, 13), (910, 74, 14))
    if has("C#N"):
        add("C≡N stretch", (2245, 52, 12))
    if has("C#C"):
        add("C≡C stretch", (2120 if has("[CH]#C") else 2200, 13, 16))
    if has("[CH]#C"):
        add("≡C–H stretch", (3305, 62, 19))
        add("≡C–H bend", (640, 48, 24))
    if has("c1ccccc1"):
        add("Ring stretch", (1600, 31, 16), (1580, 13, 15), (1495, 30, 18))
        if has("[cH]"):
            add("Aromatic C–H", (3060, 18, 18), (3030, 21, 16))
            add("Ring modes", (1175, 10, 15), (1070, 16, 15), (1028, 15, 13))
            if has("[cH]1[cH][cH][cH][cH][cH0]1"):
                add("Aryl C–H bend", (750, 58, 17), (695, 64, 15))
            elif has("[cH0]1[cH][cH][cH0][cH][cH]1"):
                add("Aryl C–H bend", (830, 55, 19))
    if has("[NH2;+0]"):
        add("N–H stretch", (3450, 26, 42), (3350, 28, 42))
        add("NH₂ bend", (1610, 29, 28))
    if has("[NH;+0]"):
        add("N–H stretch", (3320, 31, 55))
    if has("[CX4][NX3;!$(NC=O)]"):
        add("C–N stretch", (1130, 23, 22))
    if has("[N+](=O)[O-]"):
        add("Nitro stretch", (1545, 81, 24), (1350, 75, 24))
    if has("[CX4]Cl"):
        add("C–Cl stretch", (695, 43, 22))
    if has("[CX4]Br"):
        add("C–Br stretch", (590, 34, 22))

    # Treat each carbonyl locally, so a conjugated group does not shift an
    # independent saturated carbonyl elsewhere in the molecule.
    seen = set()
    for i, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("C=O")):
        atom = mol.GetAtomWithIdx(i)
        neighbors = [n for n in atom.GetNeighbors()
                     if mol.GetBondBetweenAtoms(i, n.GetIdx()).GetBondType() == Chem.BondType.SINGLE]
        elements = [n.GetSymbol() for n in neighbors]
        conjugated = any(n.GetIsAromatic() or any(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(n).GetAtomicNum() == 6
            for b in n.GetBonds()) for n in neighbors if n.GetAtomicNum() == 6)
        if "N" in elements:
            label, center = "Amide", 1660
            if any(n.GetAtomicNum() == 7 and n.GetTotalNumHs() == 1 for n in neighbors):
                add("Amide II", (1540, 36, 25))
        elif "O" in elements:
            oxygen = neighbors[elements.index("O")]
            if oxygen.GetFormalCharge():
                continue
            if oxygen.GetTotalNumHs():
                label, center = "Acid", 1710
                add("Acid O–H", (2930, 59, 570), (2670, 17, 155), (2550, 12, 100))
                add("Acid C–O", (1280, 52, 38))
                add("Acid O–H bend", (1410, 22, 34), (935, 25, 45))
            elif any(n.GetIdx() != i and any(b.GetBondType() == Chem.BondType.DOUBLE
                     and b.GetOtherAtom(n).GetAtomicNum() == 8 for b in n.GetBonds())
                     for n in oxygen.GetNeighbors()):
                add("Anhydride C=O", (1820, 72, 22), (1760, 88, 22))
                continue
            else:
                label, center = "Ester", 1740
                add("Ester C–O", (1240, 78, 28), (1175, 38, 19), (1045, 51, 21))
        elif atom.GetTotalNumHs():
            label, center = "Aldehyde", 1730
            add("Aldehyde C–H", (2820, 22, 32), (2720, 24, 25))
        elif elements.count("C") == 2:
            label, center = "Ketone", 1715
            add("C–C(=O)–C", (1105, 18, 22))
        elif "Cl" in elements:
            label, center = "Acyl chloride", 1800
        else:
            continue
        if label in ("Ester", "Ketone"):
            center += 70 if atom.IsInRingSize(4) else 30 if atom.IsInRingSize(5) else 0
        if conjugated and label != "Amide":
            center -= 30 if label == "Ketone" else 20
        if (label, center) not in seen:
            add(label + " C=O", (center, 100, 23))
            seen.add((label, center))
    return sorted(set(bands), reverse=True)


def _check_ir(positions):
    if any(not 400 <= x <= 4000 for x in positions):
        raise ValueError("Mid-IR needs 400–4000 cm⁻¹. For ppm values choose ¹H or ¹³C NMR.")


def _ir_axes(ax, title):
    from matplotlib.ticker import MultipleLocator

    # Expand the crowded fingerprint end, with a continuous scale change at 2000.
    ax.set_xscale("function", functions=(
        lambda x: np.where(x <= 2000, x, 2000 + (x - 2000) / 2),
        lambda x: np.where(x <= 2000, x, 2000 + (x - 2000) * 2),
    ))
    ax.set_xticks([4000, 3500, 3000, 2500, 2000, 1800, 1600, 1400, 1200, 1000, 800, 600, 400])
    ax.xaxis.set_minor_locator(MultipleLocator(100))
    ax.yaxis.set_minor_locator(MultipleLocator(5))
    ax.set(xlim=(4000, 400), ylim=(0, 102), xlabel="Wavenumber (cm⁻¹)", ylabel="Transmittance (%)")
    ax.set_title(title, loc="left", fontsize=11, pad=10)
    ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=9)
    ax.grid(axis="y", color="#e4e9ee", linewidth=0.6)
    ax.set_axisbelow(True)


def _draw_ir(ax, bands, *, selected=None, title="IR · simulated from peak list", measured=False):
    """Plot relative absorbance bands or measured (wavenumber, %T) pairs."""
    _check_ir(x[0] for x in bands)
    _ir_axes(ax, title)
    if measured:
        x, y = np.array(sorted(bands)).T
        if len(x) < 2 or np.any(np.diff(x) == 0) or np.any((y < 0) | (y > 100)):
            raise ValueError("Supply at least two distinct wavenumbers and transmittance from 0 to 100%.")
    else:
        x = np.linspace(400, 4000, 7201)
        absorbance = np.zeros_like(x)
        maximum = 100 if bands and len(bands[0]) == 4 else max(b[1] for b in bands)
        for band in bands:
            center, weight = band[:2]
            width = band[2] if len(band) > 2 else 22
            # Pseudo-Voigt profiles: add overlapping absorbances before
            # converting to %T. Width is full width at half maximum.
            u = (2 * (x - center) / width) ** 2
            absorbance += (weight / maximum) * (0.68 * np.exp(-np.log(2) * u) + 0.32 / (1 + u))
        y = 98 * 10 ** (-1.15 * absorbance)
    ax.plot(x, y, color="#173b4b", linewidth=1.35)
    marked = []
    if measured:
        indices = [] if selected is None else [selected]
    else:
        indices = sorted(range(len(bands)), key=lambda i: (i != selected, -bands[i][1]))
    for i in indices:
        pos = bands[i][0]
        scaled = pos if pos <= 2000 else 2000 + (pos - 2000) / 2
        if len(marked) >= 9 or any(abs(scaled - other) < 215 for other in marked):
            continue
        marked.append(scaled)
        tip = np.interp(pos, x, y)
        active = i == selected
        color = "#c2410c" if active else "#325969"
        if active:
            ax.scatter([pos], [tip], s=34, color=color, zorder=4)
        caption = f"{pos:g}"
        if len(bands[i]) == 4:
            caption += "\n" + bands[i][3]
        # Place deep-band labels beside the trough rather than over the minimum.
        above = tip < (15 if len(bands[i]) == 4 else 10)
        offset = (-38 if scaled > 530 else 38) if above else 0
        ax.annotate(caption, (pos, tip), xytext=(offset, 14 if above else -9),
                    textcoords="offset points", va="bottom" if above else "top",
                    arrowprops=dict(arrowstyle="-", color=color, lw=0.7) if above else None,
                    ha="left" if pos > 3850 else "right" if pos < 500 and not above else "center",
                    fontsize=8.5, color=color, weight="bold" if active else "normal",
                    bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1))
