# CHMB41 and CHMB42 · Lecture mechanisms and Synthesis Studio

In Jupyter, run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("CHMB42")
```

## Lecture mechanisms

Choose **Lecture mechanism → L. 9 · Aldol condensation by E1cb** and click
**Full mechanism**. Follow the enolate into the new C–C bond. Find
the step where base removes another proton, then see how hydroxide leaves.
Use **Next step** or scroll down to see the entire selected path together.

The list contains 64 CHMB41 and 116 CHMB42 examples, organized by PDF page.
Some are practice variations. Use **View lecture page** to compare the original.
Choosing a **Course topic** jumps to the first related example where available.
The list also lets you jump to another chapter without changing the tool form.

**Reaction** opens first. Read the labels above the straight arrows in
the overall drawing. Numbered reagent lines give the order of addition.
Choose **Full mechanism** to see the steps. Changing **Replay path** also
updates **Reaction**. In playback, curved arrows show how electrons
move. In **Illustrated walkthrough**, each arrow names the reagent, condition
or change at that point. A repeated structure at the start of a row continues
the previous row. A double-headed arrow (↔) connects resonance contributors
of the same species.

**Gold** marks the reaction site. In arrow playback, compare the highlighted
electron sources on the left with their destinations on the right. For
**Ch. 6 · 1,2-Hydride shift**, follow the same H from the ring onto the
adjacent carbon. Try **1,2-Methyl shift** next: an entire CH₃ moves instead.
In illustrated sequences, gold calls attention to a group or bond to follow;
the snapshots do not assign atom identities across steps.

In both views, **blue circles with −** mark negative formal charges and
**red circles with +** mark positive ones. Read each sign next to its atom,
even when the whole molecule is neutral. In **CHMB42 → L. 10 · Malonic
ester synthesis**, follow the negative charge through enolate formation
and compare it with the state after the new C–C bond forms.

- **Arrow playback** (175 examples): compare before and after drawings,
  charges and moving hydrogens. **Replay path** switches to a competing
  pathway and updates the whole sequence. **Export CDXML** saves the selected
  path. Some replays start after activation or summarize a workup; read
  the numbered explanation and model assumptions.
- **Illustrated walkthrough** (5 examples): read the numbered explanation
  alongside selected structures. These are teaching drawings, not independently
  replayed electron transfers. For example, **Ch. 7 · Lindlar reduction**
  shows the net effect of adding hydrogen on a catalyst surface.

In **CHMB41 Ch. 6, pp. 47–48**, follow the oxygen of water into malic
acid. The fumarase example supplies the product face and uses generic
proton sites. In **CHMB42 L. 2, pp. 43–44**, follow nitrogen loss and
chlorine transfer in a formal copper radical model for Sandmeyer
chlorination. These are worked models; the drawings do not identify
enzyme residues or establish the copper species present in solution.

### Try the new playback controls

Under **Full mechanism**, select **Animate electrons → Play transfer**.
Pause or drag the slider to follow simultaneous arrows. **Next step** moves
to the next intermediate. The same controls work in **Reactions → Explain
selected path** for supported custom inputs. For a full clip with atom
motion, use **Watch path video** with the [local video library](examples/animations/README.md).

Turn on **Predict first** before advancing. Select the electron source and
destination for each arrow, then **Check prediction**. You can also type
`2-10>1` to send the pair from bond 2–10 to atom 1 in step 2 of the CHMB41
hydride shift lecture path. **Reveal transfer** shows the answer without
marking a correct prediction. Changing steps clears this quick attempt.
For saved attempts across a whole path, use the mechanism editor below.

1. In **CHMB42 → L. 2 · Aromatic directing effects**, open **Full mechanism**.
   After the first attack, select **Resonance after**. Use **Compare** to
   follow the same numbered atoms. Check **Animate electron pairs** and
   press play. Only electron placement changes. The ortho and para paths each have four
   modeled drawings, including oxygen donation. The meta path has three.
   Changing steps clears the comparison. The viewer lists checked electron
   shifts for supported closed-shell states, with a 24-drawing limit.
2. In **L. 3 · McLafferty rearrangement**, start with the ion already formed.
   Each fishhook moves one electron. Follow the hydrogen to oxygen and
   identify the neutral fragment that the detector misses.
3. In **L. 7–8 · Formaldehyde: iminium and cyclic aminal**, switch **Replay
   path**. Check the starting amine again: these are separate experiments.
4. In **L. 10 · Robinson annulation**, step through the eight transfers
   and find where the second ring closes.
5. In **CHMB41 → Ch. 7 · Dissolving-metal reduction**, alternate one-electron
   reduction with proton transfer. Each Na supplies one solvated electron.
   The three fishhooks in step 1 describe one reduction, including the
   redistribution of a π pair. Compare the final E alkene with Lindlar reduction.

### Practice in the mechanism editor

Open **Reactions → Mechanism editor**. Under **Practice**, choose **CHMB41**
or **CHMB42**, then a chapter or lecture and a lesson. The first number
in a lesson is the PDF page or range. Choose **Path** before drawing:
switching paths or lessons clears your attempts. The five lessons marked
**view only** have illustrations in the course tabs but no automatic grading.

For example, choose **CHMB42 → Lecture 11 → 68–69 · Side-chain radical
bromination**. Each fishhook carries one electron. Tap a source and then a
destination. An amber dashed line marks a bond that is forming.

1. Tap atom **8** and the amber **8–11** site. Then tap bond **1–11**
   and **8–11**. The forming H–Br bond now has two electrons. Choose
   **Check step**: the other electron of the old C–H bond is still missing.
2. Tap **1–11** and atom **1**. The full text equivalent is
   `8>8-11; 1-11>8-11; 1-11>1`. Check again and choose **Next step**.
3. Draw bromine capture. **Hint** describes the change; a second click
   identifies sources. **Show solution** opens playback with CDXML export.
   Viewing a solution does not submit it.
4. **Edit step** lets you revisit supplied intermediates. **Check mechanism**
   checks all saved arrows, including their direction and multiplicity.
   You may enter simultaneous arrows in any order. Correcting an earlier
   answer requires checking it again.
5. Once all steps pass, draw or type the final product and click **Compare
   product**. Include the lesson's product fragments separated by dots,
   with any specified stereochemistry. Omit balancing species.

The editor checks the selected reference pathway. A mismatch does not
rule out other chemically reasonable mechanisms. Choose **Custom** to
return to your own substrate and reagent.

### Compare two mechanisms

Choose the first example in a pair and select **Full mechanism**.
Pause at the first new bond. Predict what will change, then select the
second example with the same title prefix and select **Full mechanism**
again. **Replay path** compares alternatives within a single example.

| Course | Look for | What changes? |
| --- | --- | --- |
| CHMB41 Ch. 6 | 2-Methylpropene | Bromide or water opens the same bromonium bridge. |
| CHMB41 Ch. 6 | 1-Butene | Acid hydration puts OH at C2; hydroboration–oxidation puts it at C1. |
| CHMB41 Ch. 7 | 1-Pentyne | Trace the enol oxygen to the ketone or aldehyde. |
| CHMB41 Ch. 9 | 2-Bromobutane | Cyanide adds a carbon; azide does not. Both displacements invert the center. |
| CHMB41 Ch. 9 | 2-Bromo-2-methylbutane | Compare the β hydrogens accessible to ethoxide and tert-butoxide. |
| CHMB42 L. 6 | Acetyl chloride | Ethanol gives an ester; ethylamine gives an amide. |
| CHMB42 L. 6 | Lactone opening | Find the original ring oxygen after attack by methylamine or hydroxide. |
| CHMB42 L. 7–8 | Ethyl Grignard | Count carbon neighbors at the alcohol carbon after addition to formaldehyde or acetone. |
| CHMB42 L. 7–8 | Cyclohexanone | Compare a new C–C bond from cyanide with a new C–H bond from hydride. |
| CHMB42 L. 9 | Propanal | Stop at the β-hydroxy aldehyde or continue through E1cb elimination. |

### CHMB42 Lecture 2: ortho, meta or para?

Choose **L. 2 · Ortho and para · toluene** and select **Full mechanism**.
Call the carbon bearing the methyl group C1. Count around the ring: the
neighbors are **ortho** (C2/C6), the next pair **meta** (C3/C5), and the
opposite carbon **para** (C4). Change **Replay path** and watch where Br
attaches. Before advancing, draw the three ring positions that can carry
positive charge. Check them against the guide above the full sequence.
The drawings are resonance contributors, not three separate reaction steps.

| Compare these Lecture 2 examples | Question to answer |
| --- | --- |
| Anisole, acetanilide and methyl benzoate | Does the ring touch a lone-pair donor or the carbonyl carbon? |
| Chlorobenzene and trifluoromethylbenzene | Why does only one of these deactivated rings direct ortho and para? |
| Nitrobenzene | Which attack avoids placing positive charge on the ring carbon bonded to N⁺? |
| Toluene and tert-butylbenzene | Why don't two equivalent ortho sites guarantee twice as much ortho product? |
| 4-Nitroanisole and 4-methylanisole | With methoxy at C1, does the group at C4 favor the same sites or different ones? |

The examples use ring bromination to compare directing effects. A replay
shows a possible electron path; it does not measure the rate or product ratio.

### Opening the lecture slides

The examples use representative structures and work offline without lecture
files. Click **View lecture page → Choose PDF** to select your own copy
from any folder. The dashboard remembers it for that chapter or lecture
until you recreate the dashboard. It can also find local PDFs with the original
filenames under `test problems + data/CHMB41` or `test problems + data/CHMB42`
in the notebook folder or an ancestor. Change **PDF page** to inspect the
rest of a multipage example. The slide number may differ from the PDF page.
The course PDFs are not distributed.

## Synthesis Studio

Choose **Course topic → 7–8 · Aldehydes, ketones and carbon donors**.
Click **Open topic in Synthesis Studio**. You now have an editable project.
Before running it, sketch the missing structures on paper or use the drawing
controls. **Run synthesis** solves the scheme as edited. **Apply scheme**
fills in the selected solution. **Undo** restores the previous scheme.

From **Synthesis → Synthesis Studio**, switch **Example collection** to
**CHMB41** or **CHMB42** to browse all 27 exercises. **Load example** opens
the selected starting puzzle; **Run example** reloads it and solves it.
Browsing alone does not replace the board. **Freeform** also opens older
Linear projects.

**Lecture 5 extension.** Compare `CCC(Cl)CC` and `CC(Cl)C` with
`octk.predict_h_nmr`. In 3-chloropentane, replacing either H on a CH₂
can create two stereocenters. The two CH₂ proton environments each
integrate to 2H across the two arms. In 2-chloropropane the two methyls
give one 6H environment. Face A/B rows identify possible sites, not
experimentally resolved shifts. This model covers selected stereotopic
relationships, not every nonequivalent proton.

These are original practice projects aligned with the supplied chapter
and lecture topics. Introductory chapters use a reaction as a way to
practice a structural idea. A `?` is a gap; `formula:` constrains composition,
not connectivity or stereochemistry. A possible match need not be the
preferred product. Spectral clues in the prompt are for **you** to interpret.

## CHMB41 · worked checks

| Chapter | Project | Check after running |
| --- | --- | --- |
| 1 | Count bonds and electrons | Ethanol becomes ethanal. The carbon bonded to oxygen becomes trigonal; neutral oxygen still has two lone pairs. |
| 2 | Make a carbon nucleophile | The terminal alkyne loses H to a strong base. Its acetylide attacks the primary ethyl carbon, giving but-1-yne. |
| 3 | Rotate the carbon chain | Open butane in Stereo studio → Newman accessibility. Compare `0 1 2 3` at 180° and 60°. The anti methyl groups are farther apart. |
| 4 | Mirror-image challenge | The incoming azide inverts the local arrangement. Starting from the mirror image gives the mirror-image product. Compare the bonds, not the printed `@` alone. |
| 5 | Remove one π bond | Dissolving-metal reduction gives E-but-2-ene. Both E and Z have formula C₄H₈. |
| 6 | Reverse the orientation | Polar HBr addition favors 2-bromopropane; radical addition with peroxide favors 1-bromopropane. The two branches use separate portions. |
| 7 | Assemble Z-pent-2-ene | Three carbons plus two give pent-2-yne. Lindlar reduction puts the two alkyl groups on the same side. |
| 8 | Construct a six-membered ring | Each end of the diene bonds to a dienophile carbon. The two inner diene carbons form the remaining alkene. |
| 8 | Conjugated diene competition | Both 1,2 and 1,4 capture are possible. The 1,4 product has the more substituted remaining double bond. |
| 9 | Nucleophile or base? | Ethoxide can displace chloride to give an ether or remove a neighboring H to form propene. Compare 20 and 80 °C. |
| 10 | Open, then oxidize | Attack at the less hindered end gives butan-2-ol after workup, then butan-2-one. The formula alone also permits an aldehyde. |
| Final | Extend phenylacetylene | Make the C–C bond before dissolving-metal reduction. Check the two substituents are opposite. |

## CHMB42 · worked checks

| Lecture | Project | Check after running |
| --- | --- | --- |
| 1 | Recover aromaticity | Loss of H⁺ from the substitution intermediate restores the ring’s six π electrons. |
| 2 | Direct a second substitution | Nitro withdraws electron density. Meta attack avoids the particularly unfavorable resonance contributor with positive charge on the nitro-bearing carbon. |
| 3 | Molecular-ion isotope pair | Bromoethane has one Br. Its two common Br isotopes explain the nearly equal peaks two mass units apart. |
| 4 | An IR mystery | The aldehydic C–H clue favors propanal, formed from propan-1-ol. A ketone also has a carbonyl band. |
| 5 | One six-proton singlet | Both oxidation products fit C₃H₆O. Equivalent methyl groups in acetone give a 6H singlet. Propanal would also have an aldehydic proton. |
| 6 | Competing acyl substitutions | Water gives acetic acid; excess ammonia gives acetamide. Chloride leaves in each case. |
| 7–8 | Assemble hexan-3-one | One portion gives propanal. A second gives 1-bromopropane, then propylmagnesium bromide. Combine under dry conditions, work up to hexan-3-ol and oxidize. Count three carbons from each branch. |
| 7–8 | Add to a cyclic substituent | Ethyl adds to the carbonyl carbon. After workup that carbon bears OH, ethyl, methyl and cyclopentyl. |
| 9 | Alkylate an enolate | The two methyl ends of acetone are equivalent. Carbon alkylation extends one end to give butan-2-one. |
| 9 | Aldol addition and dehydration | The donor retains its aldehyde. The acceptor carbonyl becomes the β-OH of 3-hydroxybutanal. Dehydration gives but-2-enal; unspecified geometry is not a third isomer. |
| 10 | Self-Claisen condensation | The central carbon of the β-keto ester lies between both carbonyls. Count eight product carbons after losing the two-carbon ethoxy group from one ester. |
| 11 | Build a primary amine | The incoming cyanide carbon becomes the CH₂ next to NH₂ in propan-1-amine. |
| 11 | Brominate pyrrole | Under controlled monosubstitution, attack next to nitrogen allows more resonance stabilization of the intermediate. |
| Review | Two methylene triplets | The side chain is CH₂–CH₂OH, consistent with hydroboration and oxidation of styrene. A CH(OH)–CH₃ group would split differently. |
| Review | Aromatic relay | Nitrate, reduce to aniline, form the diazonium ion under cold conditions, then replace the diazonium group with Br. |
