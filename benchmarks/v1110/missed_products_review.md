# Six missing literal products — independent development review

**Only F16 3e is an undisputed recognition-only miss.** 3371 9e has both
a blank fill and a disputed bridge. The other four fills match the papers;
the printed products conflict with the reagents or atom inventory. Keep
all six as literal misses. No corrected key or experimental product data
were supplied to resolve the conflicts.

Snapshot: `compare_workups.load` on `workups-fall.csv`, `workups-spring.csv`,
`f13_workups_scores.csv` and `f14_joined_scores.csv` gave 78 unique prompts,
76 correct fills, zero wrong fills, 72 inclusions, 50 exact full sets,
62 exact displayed sets and 22/23 exact favored sets. Filter: `included=0`,
not picker mismatch. F16 3a is the sole ranked miss. These are existing
development results; I did not rerun the dashboard or rescore assisted inputs.

## Diagram and chemistry checks

I compared the original local question and answer diagrams side by side.
Page references below are one-based PDF pages. **B** = supplied Bruice,
*Organic Chemistry* 8e (`CHMB41 + 42 text.pdf`); **41** = supplied CHMB41
chapter slides; **42** = CHMB42 `Lecture 7,8.pdf`. These sources support
reaction principles, not amendments to the exam keys.

### F16 3e — `51DWF16ex3` and `k`, p. 4 Q2e

The uninterrupted front bridge crosses a broken rear stroke; there is no
atom at the crossing. Br points down on the right. The key places the
double bond on that side between non-bridgeheads. Loss of H and Br gives
C7H11Br → C7H10. The C–Br center becomes planar; the bridgeheads retain
their spatial arrangement and norbornene is achiral. The alternative
β site would put a double bond at a small-cage bridgehead.

With NaOtBu/tBuOH, the keyed elimination is a conditional candidate.
Independent MMFF geometry gave Br–Cα–Cβ–H angles −114.0° and +7.6° at
the methylene, **no anti pair**. 41 ch. 9 pp. 83–85 emphasizes anti;
B pp. 416, 458 covers bridgehead strain and the less favorable syn route.
Geometry alone does not prove syn E2, accessibility or preference.
The supplied-input result in `f16_pathways_scores.csv` already matches.
Prioritize crossing continuity, bridge depth and Br face in recognition;
test mirror, face reversal, erased gap and true junction controls. Abstain
on ambiguous perspective. A broader validation set of independently drawn
cages and mechanistic evidence would be needed for generalization or ranking.

### 3371 9e — `9.pdf` and `9answer.pdf`, p. 3 Q2e

Furan plus a Z alkene (both cyano groups on the same side, one methyl)
under mild heating, labelled irreversible. The two diene termini bond to
the alkene carbons; the internal diene bond becomes double. The oxygen
joining the termini must remain the one-atom bridge. C4H4O + C5H4N2 gives
C9H8N2O; the unlabeled bridge in the `rac` key instead gives C10H10N2
(O replaced by CH2). The two nitriles remain cis. In the oxygen analogues
of the [key pair](exam_extended_notes.md), all four centers reverse together
between mirror images. Both nitrile carbons lie farther from bridge O
(3.61 Å each) than methyl C (2.99 Å), consistent with the drawn relative
orientation. B p. 396 and 41 ch. 8 pp. 43–44 support cis transfer and a
general endo tendency, not exclusive selectivity for this pair.

Promote the [paired preview](paired_drawing.md) only with both structures,
separator, ring O, two π strokes, both cyano labels, Z geometry and conditions
independently supported. Check E and damaged-label controls. Score partner
and geometry separately: the key input field alone tests furan. The reported
four assisted oxygen-bridged candidates represent two relative arrangements
and their mirrors. Recognition cannot fix the literal bridge. Seek clarification
of O versus CH2 and substrate-specific endo/exo evidence before ranking.

### F16 3a — `51DWF16ex3` and `k`, p. 4 Q2a

Dashed Br on (R)-2-bromopentane, NaN3/DMSO. Backside N attack displaces
Br with inversion at C2. Both Br before and directly attached N after
outrank propyl, methyl and H, so here R → S accompanies spatial inversion.
The displayed C5H11N3 is consistent. The red solid wedge ends at a bend
before N, literally C6H13N3. Its S label does not reconcile the extra CH2.
No homologation step is shown. B pp. 432, 752; 41 ch. 9 p. 28. Retain
direct substitution; request confirmation of the wedge endpoint.

### 3371 10d — `10.pdf` and `10answer.pdf`, p. 4 Q2d

Four carbons precede OH. PBr3 then Mg/ether preserves the butyl skeleton;
the former CH2OH carbon bonds to benzaldehyde's carbonyl carbon. Mild acid
protonates the alkoxide. Four plus seven carbons give racemic
1-phenylpentan-1-ol (C11H16O), the displayed R/S pair. The wedged OH and
`rac` in the key agree on stereochemistry, but only three carbons extend
past the carbinol center (C10H14O). B pp. 500, 781; 42 pp. 16–17.
Check transferred fragment length; clarify whether propanol or a longer
product was intended. No carbon deletion is warranted.

### Spring 2018 13b — `13.pdf` and `13answer.pdf`, p. 4 Q2b

Both print HCl, excess water. The key shows trans Cl/OH, `rac` (RR/SS,
C6H11ClO). Chloride is not the electrophilic chlorine required for the
usual chloronium/water opening; no oxidant is shown. B pp. 280–281, 290;
41 ch. 6 pp. 23–24. Protonation followed by chloride capture gives the
displayed chlorocyclohexane (C6H11Cl); water capture and deprotonation can
give cyclohexanol (C6H12O). Neither has a stereocenter. Consider an
**unranked** competing hydration path for explicitly aqueous HX, with
dry HX and Cl2/water as distinct controls. Ask whether electrophilic
chlorine was intended. Acid/chloride concentrations, temperature, time and
product evidence are missing for a preference under the printed conditions.

### F13 3-4D — `51ZTF13ex3` and `k`, p. 4 Q4D

The first box follows MeSO2Cl/pyridine. Alcohol O attacks sulfur, chloride
leaves and deprotonation gives R–O–SO2Me (C7H16O3S), as recorded in
`f13_workups.json`. The handwritten chain runs straight to S (C7H16O2S).
The next keyed NaI step and printed primary iodide corroborate a mesylate
leaving group: iodide substitutes at CH2, not a stereogenic carbon. The
branched CH has two identical methyl groups. B pp. 500–501; 41 ch. 10
pp. 15–19. Check retention of the original C–O bond through activation
and its cleavage only at substitution. Request confirmation of the missing O;
do not substitute a sulfone rule.

## Verification limits

Integration follow-up: `python benchmarks/v1110/missed_products_check.py`
checks these six cases with **supplied** inputs. Aqueous HCl now shows
both unranked captures; Cl2/water separately reproduces the printed pair.
The oxygen-bridge pair is included among four furan stereoisomers. F16
3e still needs drawing confirmation and has no anti-E2 replay. None of
these checks changes the original scoring references.

Dashboard follow-up: `major_picker.py f15 f16 3371 s18 --output mechanism54.csv`
reproduced 53 records exactly against `workups-fall.csv` and `workups-spring.csv`.
Only the `displayed` field of S18 13b changed, adding cyclohexanol. All
54 scores stayed the same. Replay SHA-256:
`133e8fcfbd4893dffddc5e7ea35ae796365c341e838f8f258b4821051ef60234`.

Loaded `tooluniverse-organic-chemistry` via the skill tool. RDKit and the
bundled `smiles_verifier.py` agreed on formulas and heavy-atom counts for
the 25 checked entries (inputs, partners, literal products, displayed
structures and proposed analogues). Stereo checked separately with RDKit;
3D checks used explicit H, embedding seed 76 and MMFF optimization, one
geometry per structure. The bundled reagent lookup covered Grignard but
lacked NaN3, NaOtBu, HCl, PBr3, Mg, MsCl and pyridine. Local textbook and
lecture checks supplied the mechanistic context. No new textbook coverage,
blind results or key changes follow from this review.
