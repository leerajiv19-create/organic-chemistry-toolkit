"""Visual references from B41 lectures; no source images or text needed in Git."""

C3 = "chapter 3 post .pdf"
C7 = "chapter 7_post_F2025.pdf"
C9 = "Chapter 9_post_F2025.pdf"

# Filename, PDF page (one based), exclusive Pillow box at 144 dpi, type, SMILES, note.
CASES = [
    (C9, 78, (1050, 390, 1300, 570), "drawing", "CCCC(C)C(Br)C", "secondary bromide"),
    (C9, 78, (1114, 824, 1380, 974), "drawing", "CCCC(C)(Br)CC", "tertiary bromide"),
    (C9, 94, (645, 142, 833, 254), "drawing", "CC=C(C)C", "internal alkene"),
    (C9, 94, (639, 314, 802, 439), "drawing", "C=C(C)CC", "terminal alkene"),
    (C9, 100, (1028, 260, 1292, 369), "drawing", "C/C=C/C=C(C)C", "conjugated diene with border"),
    (C9, 103, (947, 713, 1200, 950), "drawing", "CC(C)C1=CCCCC1", "ring alkene"),
    (C9, 104, (963, 169, 1219, 406), "drawing", "CC(C)C1=CCCCC1", "redrawn ring alkene"),
    (C9, 104, (953, 677, 1200, 917), "drawing", "CC(C)C1C=CCCC1", "allylic substituent"),
    (C9, 127, (373, 614, 602, 736), "drawing", "CCBr", "ethyl bromide"),
    (C7, 36, (1095, 519, 1422, 665), "drawing", "CCC#CCCC", "internal alkyne"),
    (C7, 42, (1057, 688, 1255, 804), "drawing", "C=CCBr", "allyl bromide"),
    (C7, 43, (87, 510, 471, 732), "drawing", "O=CCCCCO", "hydroxy aldehyde"),
    (C9, 103, (1229, 883, 1410, 969), "label", "CO", "CH3OH handwritten"),
    (C9, 78, (867, 564, 976, 637), "label", "O", "H2O handwritten"),
    (C7, 36, (1221, 321, 1337, 417), "label", "N", "NH3 handwritten"),
    (C3, 71, (1066, 930, 1180, 978), "printed", "CO", "MeOH"),
    (C9, 29, (1002, 624, 1149, 679), "printed", "CO", "MeOH"),
    (C3, 33, (345, 220, 604, 323), "printed", "CO", "CH3OH"),
    (C3, 33, (740, 220, 1110, 323), "printed", "CCO", "CH3CH2OH"),
]
