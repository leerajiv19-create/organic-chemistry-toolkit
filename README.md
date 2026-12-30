# Organic Chemistry Toolkit

[![PyPI](https://img.shields.io/pypi/v/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Python](https://img.shields.io/pypi/pyversions/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Tests](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml)

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

**Reading labels and calculations:** Atom maps such as `:1` identify atoms
for tracking. They do not change isomer identity or NMR symmetry. Isotopes
do matter: `C[2H]` has three observable protons in the ¹H estimate.
`octk.check_balance` checks elements and charge by default. Turn on
`isotope_aware` in the editable **Tool index → check_balance** example
to count each explicit isotope separately. A negative delta means a label
is missing from the products. This checks totals, not the label's position.
Use `octk.unsaturation` on one connected
structure at a time and positive, finite coefficients for `octk.atom_economy`.

**Try a mechanism in Reactions → Predict.** Enter `CC1CO1` with `NaOEt`
in `EtOH`. Select **Explain selected path** to see ethoxide attack the
terminal carbon, then water protonate the alkoxide. Compare `HCl` or `HBr`
with the solvent blank, then with `water` to include competing diol
formation. `H2O/H+` uses water as nucleophile and regenerates hydronium.
Try `C[C@H]1CO1` to see how attacking different carbons affects configuration.
For an internal epoxide, try `C[C@H]1[C@H](CC)O1` with `H2O/H+`,
`MeOH/H+` or `EtOH/H+`. Watch the attacked carbon invert while the
other C–O bond stays in place. With `C1CCC2OC2C1` and `H2O/H+`, the
model assumes cis fusion and shows both mirror-image trans diols.

For enamine formation try `CC=O`, `CC(C)=O` or `CC(C)C=O` with
`secondary amine/H+` and partner `CNC`. Follow the hydrogen removed next
to the iminium carbon in the final step. With `CCC(C)=O`, removing H
on one side gives a terminal alkene. The other side gives E and Z
alternatives. Each path releases water and regenerates acid.

**Compare competing sites.** Try `CC(=O)Cl` with `acyl chloride + nucleophile`
and partner `NCCO`. Nitrogen attack gives an amide and oxygen attack gives
an ester. Both paths assume triethylamine captures acid. These are initial
products; the ester may transfer its acyl group to nitrogen.
For `OCCC(O)C` with `PCC` or `Jones`, compare what happens if only one
alcohol reacts. Neither result establishes selective isolation. Try
`PCC (excess)` to oxidize both sites. See the [worked examples](examples/competing_sites.py).

If a reagent such as `PCC` or
`mCPBA` has prediction support only, the Python result retains candidates
and reports `no mechanism` with an empty step table.

```python
import organic_chemistry_toolkit as octk

balance = octk.check_balance(["[2H]O[2H]"], ["O"], isotope_aware=True)
assert balance["delta"] == {"[2H]": -2, "H": 2}
flow = octk.generate_mechanism("CC1CO1", "NaOEt", solvent="EtOH", show=False)
print(flow["steps"][["action", "before", "after"]])
```

**Trace a ring closure.** In **Retro → Compare routes**, use `Cc1cc(N)n(-c2ccccc2)n1`
as the target with `CC(=O)CC#N` and `NNc1ccccc1` as stock. The two
hydrazine nitrogens become neighbors in the ring. The nitrile nitrogen
becomes the amino group outside the ring. To check the net reaction in Python:

```python
import organic_chemistry_toolkit as octk

rule = "5-aminopyrazole formation from a beta-ketonitrile and an arylhydrazine"
print(octk.reaction_outcomes("CC(=O)CC#N", rule, "NNc1ccccc1")["outcomes"])
```

**Compare two ways to make a benzothiazole.** Use `CCc1nc2ccccc2s1`
as the target and `Nc1ccccc1S` as one starting material. With `CCC(=O)O`
the model closes the ring with formal loss of two waters. Switch to `CCC=O`:
the first product still has a saturated carbon between nitrogen and sulfur.
Oxidation is a separate step. [Run both routes](examples/ring_routes.py).

For **aromatic bromination**, compare C4 on the neutral aminopyrazole above
with the phenyl ring. A favored site is a qualitative prediction for one
substitution. Strong competing donors can leave the sites unranked.
For electron playback, try `CC1(C)CO1` with `MeOH/H+` or `EtOH/H+`.
Compare the two attack sites and follow the proton back to the solvent.

**Which bottle supplied the carbon?** In **Retro → Compare routes**, try
`COc1ccc([13CH2]Br)cc1` with `COc1ccc(Br)cc1`, `CN(C)[13CH]=O` and
`BrC(Br)(Br)Br` as stock. The label starts on dimethylformamide (DMF).
Follow it through the aldehyde and alcohol to the final bromide. Carbon
tetrabromide supplies bromine, but its carbon leaves as bromoform.
[Run the example](examples/explicit_donors.py) to check the atom origins
and compare two possible orientations of an unsymmetrical pyrazole.

In **Reactions → Named template**, compare `O=Cc1ccc(F)cc1` and
`O=Cc1cccc(F)c1` with `CCNC` under **ortho- or para-fluorobenzaldehyde
substitution with a secondary amine**. The first aldehyde activates
fluoride displacement. The second is meta, outside this rule. With
`Cn1cncc1` and `O=C1CCC(=O)N1Br`, compare both ring bromination sites
under **pyrrole or imidazole ring bromination with NBS**. No radical
initiator is assumed.

**Which nitrogen closes the ring?** In **Retro → Compare routes**, enter
`Cc1csc(Nc2ccccc2)n1` with `CC(=O)CBr` and `NC(=S)Nc1ccccc1` as stock.
One nitrogen of the thiourea becomes part of the ring. The other stays
outside. Closing through the other nitrogen gives a different structure,
not a resonance drawing. Water and the acid equivalent are coproducts.
[Run both ring examples](examples/competing_closures.py), including a
two-step example that follows labelled carbon and nitrogen.

**Compare two routes to an ether.** Try `CCC[18O]c1ccccc1` with
`[18OH]c1ccccc1`, `CCCO` and `CS(=O)(=O)Cl`. The two-step route activates
the alcohol before substitution. The ether oxygen comes from the phenol.
Elimination can give propene instead. A one-step Mitsunobu route uses
different reagents. Check the conditions and which stock portions each
route consumes.

**Why make an ester just to remove it?** In **Retro → Compare routes**,
try `CCOC(=O)c1ccc(COC)nc1` with `CCOC(=O)c1ccc(C)nc1`,
`OOC(=O)c1cccc(Cl)c1`, `CC(=O)OC(C)=O` and `CI`. Allow four steps.
Oxidizing the pyridine nitrogen enables the Boekelheide rearrangement,
which puts an acetate on the neighboring side chain. Ethanolysis releases
the alcohol before methylation. The original ethyl ester can exchange
with ethanol without changing its structure. The route does not prove
which individual oxygen atoms survive.

[Run the acetate, triazole and sulfur examples](examples/acetate_routes.py).
For the triazole, compare the thiol and thione drawings. A proton moves
between sulfur and nitrogen, so these are tautomers. In the displacement
example, the labelled sulfur comes from the thiol, not the leaving group.

**Which nitrogen reacts?** In **Reactions → Named template → Coupling**,
enter `CS(=O)(=O)Cl` first and `Nc1ccc(Nc2ccccc2)cc1` second. Compare
the primary aniline and secondary aryl amine sulfonylation templates.
Each uses one portion of the same sulfonyl chloride. They show competing
products, so do not add both products to a single reaction equation.

**When should I remove a protecting group?** In **Single reaction**, try
`Cc1ccn(C2CCCCO2)n1` with `azole N-THP deprotection`. The recovered N–H
is on the nitrogen that held THP. An alternative N–H tautomer is a different
drawing. The planner also handles N-Boc and conditional N-PMB cleavage.
[Run the nitrogen examples](examples/nitrogen_masks.py) to compare three
alkylation sites and see why a cyclic amine can stay masked until the last step.

**Where did the carbonyl carbon come from?** In **Reactions → Named template
→ Coupling**, use `CCN` and `O=[13C](Cl)Oc1ccccc1` with `primary amine
capture of phenyl chloroformate`. Use the resulting carbamate first and
`N1CCCCC1` second for `O-phenyl carbamate aminolysis with a secondary amine`.
The label stays in the urea. Phenol leaves in the second step.

[Run the carbonyl transfer examples](examples/carbonyl_transfer.py) to
compare this route with two other cases. When methyl iodide reacts with
an amino-4-pyridone, the ring nitrogen, oxygen and amino group give
alternative products. When both groups of a methyl/ethyl diester are
hydrolyzed, the diacid, methanol and ethanol form together after workup.

**Which oxygen moves?** In **Reactions → Named template → Coupling**, choose
`sulfide to sulfoxide with a peroxyacid`. Enter `CCSC` and `CC(=O)O[18OH]`.
The terminal oxygen (labelled 18) ends up on sulfur. The rest of the donor
becomes acetic acid. To reach a sulfone, use a second portion of peracid.

[Run the oxygen and ring examples](examples/oxygen_transfer.py) to follow
the label and compare two ways to make an isoxazoline. With an aldoxime
and a terminal alkene, the two orientations give different products.
Neither is marked as preferred.

**Where can bromine attach?** In **Reactions → Named template → Coupling**,
select `dialkyl ketone alpha bromination with bromine`. Enter `CCC(C)=O`
and `BrBr`. The two carbons next to the carbonyl can each react. The
two product groups are alternatives; `Br` in each group represents HBr.
[Run the halide examples](examples/halide_sites.py) to compare these sites,
substitute an activated iodoazine with an amine and trace an alkyl iodide
through a three-step benzothiophene synthesis.

**Does the oxygen stay or leave?** In **Reactions → Named template → Coupling**,
choose `phenol triflation with triflic anhydride`. Use `[18OH]c1ccccc1` and
`O=S(=O)(C(F)(F)F)OS(=O)(=O)C(F)(F)F`. The labelled oxygen remains on
the phenyl ring and forms a bond to sulfur. Now try `secondary alkylamine
substitution with primary mesylate` using `CNC` and `CCC[18O]S(C)(=O)=O`.
The amine attacks carbon, and the labelled oxygen leaves with the mesylate.
[Run both examples and compare pyrrole acetylation sites](examples/sulfonyl_transfer.py).

**Can the product tell you which ester you started with?** Hydrolysing
methyl or ethyl propanoate gives the same acid. Try `octk.retrosynthesis("CCC(=O)O")`
to see possible starting materials. [Run the stock example](examples/reverse_stock.py)
to see how the planner uses a labelled propyl ester instead. Follow the
carbon-13 label into the alcohol released during hydrolysis.

**Where does the nitrile nitrogen go?** In **Reactions → Named template →
Coupling**, start with `CCC#[15N]`. Choose `nitrile addition of hydrogen
sulfide to a primary thioamide` and enter `S` (hydrogen sulfide in SMILES).
The label stays on the thioamide. Now choose `nitrile condensation with
cysteamine to a thiazoline` and enter `NCCS`. The ring gets its nitrogen
from cysteamine and the label leaves in ammonia.
[Run the isotope comparison](examples/nitrile_atoms.py).

**Which nitrogen gets protected?** In **Reactions → Named template →
Coupling**, choose `mono-Boc transfer to an alkylamine with an aniline or phenol`.
Enter `NCCc1ccc(N)cc1` and `CC(C)(C)OC(=O)OC(=O)OC(C)(C)C`. One nitrogen
is on the side chain and the other is attached directly to the ring. Both
can react. [Follow a two-step plan](examples/competing_amines.py) that
requires isolating one of the two products before acylating the other nitrogen.

**Where does the alcohol oxygen go?** In **Reactions → Named template →
Coupling**, choose `primary alcohol fluorination with DAST`. Try `CCC[18OH]`
with `CCN(CC)S(F)(F)F`. The oxygen-18 label ends up on sulfur in this
net model. [Run the comparison](examples/alcohol_transfers.py) to see
how a diol instead keeps both oxygens in a five- or six-membered ring.

**DMF or DMF-DMA?** In **Reactions → Named template → Coupling**, try
`activated ketone methylene condensation with DMF-DMA` with `CCOC(=O)CC(C)=O`
and `CO[13CH](OC)N(C)C`. The carbon-13 label moves into the new double
bond. [Follow it into a pyrimidine ring](examples/formyl_donors.py) and
compare with DMF, which supplies an aldehyde carbon in a different reaction.

**Which ketone could give pentane?** Both pentan-2-one and pentan-3-one
can give the same chain when C=O becomes CH₂. [Try the stock check](examples/ketone_restoration.py):
the labelled carbon stays in the chain, while the oxygen leaves it.
In **Reactions → Named template → Single reaction**, compare `Wolff-Kishner reduction`
on `CCC(=O)CC` with `ionic deoxygenation of a diaryl or propargylic benzylic alcohol`
on `CC#C[C@H]([18OH])c1ccccc1`. The second example starts from an alcohol.
Find oxygen-18 in the formal water product. The triple bond might also
react, or the chain might rearrange to an allene.

**Where does the phenol oxygen come from?** In **Reactions → Named template
→ Coupling**, choose `diazonium hydrolysis with explicit water`. Enter
`[15N]#[N+]c1ccc(F)cc1` and `[18OH2]`. Oxygen-18 appears in the phenol;
nitrogen-15 leaves with the other nitrogen as N₂. [Run both steps](examples/diazonium_water.py)
to see why the planner forms the diazonium ion just before hydrolysis.

**Which bromine is replaced?** In **Reactions → Named template → Coupling**,
choose `aryl bromide coupling with a primary alkylamine`. Enter
`Cc1ccc(Br)cc1Br` and `CCN` (ethylamine). Either brominated ring carbon
can form the C–N bond. The two products are alternatives; the toolkit
doesn't predict which predominates. `Br` in each group represents HBr
before the base captures it. [Run the three-step example](examples/aryl_amination.py)
to see why a bromine on a side chain needs separate treatment.

**Where does the nitrogen go?** In **Reactions → Named template → Coupling**,
choose `nitrile condensation with ethylenediamine to an imidazoline`.
Enter `CC[13C]#[15N]` and `NCCN`. The carbon-13 becomes a ring carbon,
but nitrogen-15 leaves in ammonia. Both ring nitrogens come from `NCCN`.
Compare this with reduction in [the worked example](examples/nitrile_fates.py):
the nitrogen stays attached to carbon. The example also shows how to inspect
competing nitrogen sites before choosing a protecting group.

**Can the same bromine donor react at two different places?** Enter
`COc1ccc(C)cc1` and `O=C1CCC(=O)N1Br` (NBS) in **Named template → Coupling**.
Choose `activated benzene ring bromination with NBS` for polar conditions,
then `benzylic methyl bromination with NBS` for radical conditions.
The first replaces a ring hydrogen; the second changes `CH3` to `CH2Br`.
In both cases succinimide is a coproduct. [Run the comparison](examples/halogen_sites.py)
and follow a labelled nitrogen through the related iodine transfer.

**Which oxygen stays in the ring?** In **Named template → Coupling**,
choose `oxazole formation from an alpha-bromo ketone and primary amide`.
Enter `CC(=[17O])CBr` and `CCC(=[18O])N`. In this model the amide oxygen
becomes ring oxygen and the ketone oxygen leaves in water. The labels
show the assumed atom mapping; oxygen exchange could change the experimental
result. [Run the example](examples/partner_atoms.py) to see both labels.

**Where does the alcohol oxygen go?** In **Reactions → Named template →
Coupling**, select **N-acyl oxazolidinone methanolysis**. Enter
`CC[C@H](C)C(=O)N1C(=O)OC[C@@H]1Cc1ccccc1` and `C[18OH]`. Look for
`[18O]` in the ester. The other product is the recovered chiral auxiliary,
the ring that was temporarily attached to the acyl group. The model assumes
no oxygen exchange or epimerization. [Run the example](examples/auxiliary_atoms.py)
or try ethanolysis with `CC[18OH]` to make the ethyl ester instead.

**Which atom forms the bond?** Under **Named template → Coupling**,
select **aryl iodide coupling at sulfur or nitrogen of an aminothiophenol**.
Use `Fc1ccc(I)cc1` and `[15NH2]c1cccc([34SH])c1`. Find the carbon that
lost iodine. In one candidate it bonds to sulfur-34; in the other it bonds
to nitrogen-15. Neither site is ranked first. [Run the example](examples/competing_sites.py)
to compare those alternatives and see how two amines can compete for
one Boc protecting group.

**Which oxygen enters the ring?** In **Reactions → Named template → Coupling**,
choose **isoxazole from a 1,3-diketone and hydroxylamine**. Try `CCC(=O)CC(C)=O`
and `[15NH2][18OH]`. Oxygen-18 and nitrogen-15 stay together in the ring.
The two ketone oxygens leave in two water molecules. Compare the two possible
positions of the ethyl group. [Run the example](examples/ring_partners.py)
to also trace an epoxide opening and an aryl triflate coupling.

**Which benzyl group leaves?** In **Reactions → Named template → Coupling**,
select `N-debenzylative carbamoylation of a cyclic amine with a chloroformate`.
Enter `Fc1ccc([13CH2]N2CCCCC2)cc1` and `O=C(Cl)OCc1ccccc1`. The carbon-13
label follows the group originally attached to nitrogen into benzyl chloride.
The other benzyl group stays on oxygen in the carbamate. These two products
form together. [Run the example](examples/temporary_carbons.py) to compare
an ester route where a benzyl group enters and leaves before the final step
is complete. The planner needs that reagent even though none of its carbons
end up in the target.

**Which oxygen leaves?** In **Reactions → Named template → Coupling**,
choose `crossed aldol condensation of an aryl methyl ketone and aromatic aldehyde`.
Enter `CC(=[18O])c1ccccc1` and `[17O]=Cc1ccccc1`. Oxygen-18 stays on the
ketone. In the formal atom map, oxygen-17 leaves in water. The enone and
water form together. [Run the example](examples/oxygen_fates.py) to compare
two alternative products when a pyridone reacts through nitrogen or oxygen.

**What happens to an ester during ring formation?** In **Reactions → Named
template → Coupling**, choose `Hantzsch thiazole formation with a thioamide`.
Enter `CC(=O)CCl` and `CC[13C](=O)[18O]CC(N)=S`. The ester stays intact as
the ring forms. Run `ester hydrolysis` on the product: oxygen-18 stays
with the alcohol and carbon-13 leaves in the acid. [Run the two-step
example](examples/thiazole_esters.py). The ring alone cannot tell you
whether the starting ketone carried chlorine or bromine.

**Which electron pair moves?** Under **Reactions → Predict**, try
`CCOS(C)(=O)=O` with `NaI` in acetone. Play the two arrows together:
iodide attacks carbon while the C–O bond electrons go to oxygen.
For `CCCBr` with `NaCCH` in dry THF, compare attack at carbon (SN2)
with removal of a neighboring hydrogen (E2). The second path produces
acetylene as well as propene. [Run the checks](examples/exchange_arrows.py).

### Practice and check mechanisms in 1.11.9

Try **Reactions → Predict** with `CCC(C)=O`, partner `CCBr`, dry THF
and −78 °C. Choose the sequence below. Either carbon beside the ketone
can react. Compare the two C-alkylation paths without assuming which
predominates. Isolate the ketone after the aqueous workup before reducing
it. The replay keeps later reagents visible for atom tracking.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CCC(C)=O",
    "LDA then alkyl halide then water then NaBH4",
    second="CCBr", solvent="THF", temperature=-78, show=False)
print(flow["steps"][["path", "action", "independent_electrons"]])
```

Open **Reactions → Mechanism editor** and choose **CHMB41** or **CHMB42**
under **Practice**. Draw arrows by tapping their sources and destinations.
Use **Check step** for immediate feedback or **Check mechanism** to grade
all the arrows in your selected path. [Try a worked example](COURSE_STUDIO.md#practice-in-the-mechanism-editor).

In [Course Studio](COURSE_STUDIO.md), 175 of 180 examples now have arrow
playback. The other five are illustrated walkthroughs. Gold highlights
show where the reaction happens. Try **CHMB42 → L. 2 · Aromatic directing effects → Full mechanism
→ Resonance after**. Compare the drawings without moving the nuclei. In
Lecture 3, a fishhook represents one electron in a fragmenting molecular ion.

Try planning an azo coupling. The stock includes nitrous acid (`O=NO`).
The first step makes a diazonium ion. In the second step, compare the
requested para product with the ortho alternative in `other_products`.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "Oc1ccc(N=Nc2ccc(F)cc2)cc1", ["Nc1ccc(F)cc1", "O=NO", "Oc1ccccc1"],
    stock_only=True, carbon_stock=True, first_match=True,
    max_steps=2, max_nodes=30, show=False)
print(plan["steps"][["reaction", "other_products"]])
```

The planner checks routes against supplied stock. The experimental
precursor model remains under evaluation and is not included.

Watch the [schematic SN2 inversion](examples/animations/BacksideAttack.mp4)
without installing Manim. Follow the two electron pairs, then compare the
stereocenters side by side. The [storyboard](examples/animations/scenes.md)
explains the pause at the transition state. To render locally, run `python examples/animations/verify_sn2.py`
with the toolkit installed, then `python -m manim -qh --fps 30 examples/animations/sn2.py BacksideAttack`
in an environment with Manim Community 0.22.1.

For CHMB41 and CHMB42, [build the offline mechanism library](examples/animations/README.md).
Search 180 lessons, compare paths and replay individual steps. The library
includes 242 electron-flow videos and five illustrated overviews.

[See earlier releases](CHANGELOG.md).

| I want to… | Where to go |
|---|---|
| See what a reagent might do | **Reactions → Predict** |
| Apply a specific transformation | **Reactions → Named template**. Select **Single reaction** for one input or **Coupling** for two, then **Run template**. |
| Draw electron movements | **Reactions → Mechanism editor** |
| Edit a synthesis project | **Synthesis → Synthesis Studio → Scheme**. Drag molecules and connect branches on the Freeform board. |
| Follow reagents and workups in order | **Synthesis → Synthesis Studio → Sequences** |
| Check templates or worked examples | **Advanced → Validation → Run validation** |

Scheme and Sequences keep their own edits when you switch between them.
In **Draw & name**, send a starting material to **Reactions** to apply a
template, or to **Synthesis** to plan a route.

[Read the independent endpoint and arrow checks](INDEPENDENT_REVIEW.md)
to distinguish product agreement from electron bookkeeping.

In **Reactions → Predict**, type `CC(=O)O` as
Substrate and `EtOH, H+, heat` as Typed reagent. Clear Partner and Solvent.
Click **Predict reaction → Explain selected path**. [Play the six steps,
follow the oxygen atoms and export editable CDXML](INDEPENDENT_REVIEW.md#play-and-export-a-mechanism).

In Jupyter, run `import organic_chemistry_toolkit as octk` and
`octk.dashboard("Sequences")`. Click **Run sequence**. The three cards
show an aldehyde, a negatively charged alkoxide, then the alcohol after
workup. [Edit the sequence, compare branches or inspect equivalents](SEQUENCES.md).
Choose **Protect OH and extend an alkene** to compare the two epoxide
faces and follow the original alcohol through protection and deprotection.
Try **Ester → isolated acid → amide** to carry one product through a workup.
**Isolate and dry** checks that the selected structure actually formed on
that branch and keeps the other products in the history.

In **Reactions**, enter `CC(Br)CC` as Substrate and `[Na+].CCCC[O-]`
as Typed reagent. Leave Partner, Solvent and temperature blank. Compare
substitution with the two possible elimination sites. Inspect the arrow
steps and repeat at 80 °C. Heat is a qualitative teaching heuristic.
The open-chain model reads the O or S donor from the anion structure.

```python
import organic_chemistry_toolkit as octk

report = octk.predict_reaction("CC(Br)CC", "[Na+].CCCC[O-]")
print(report["reactivity"], report["preferred_elimination"])
print(report["candidates"][["mechanism", "products", "rank"]])
blocked = octk.predict_reaction("O=CCCO", "Grignard", "THF", second="C[Mg]Br")
print(blocked["reactivity"]["blocked"])  # Free OH consumes reagent.
```

**Which alcohol was oxidized?** In **Predict**, try `[18OH]CC=CC(O)C`
with `MnO2`. Both alcohols are next to the double bond. Oxidizing the
left one puts oxygen-18 in the aldehyde. Oxidizing the right one leaves
the label on the alcohol and forms a ketone. These are single-site
alternatives; the model doesn't choose between them.

```python
import organic_chemistry_toolkit as octk

report = octk.predict_reaction("[18OH]CC=CC(O)C", "MnO2", show=False)
print(report["candidates"][["products", "rank"]])
print(report["audit"]["independent"])
```

The independent check reconstructs the carbonyl at the reported site.
It checks the product, not individual electron transfers on manganese dioxide.

**Does reduction keep the alkene?** Enter `C/C=C/[13C](=[18O])C[C@H](OC)C`
and `Luche` in **Predict**. Follow carbon-13 and oxygen-18 from the
carbonyl to the alcohol. The existing alkene geometry and remote
configuration should survive. The new alcohol centre has no assigned face,
so a partial stereo check is appropriate.

```python
import organic_chemistry_toolkit as octk

r = octk.predict_reaction("C/C=C/[13C](=[18O])C[C@H](OC)C", "Luche", show=False)
print(r["candidates"][["products", "rank"]])
print(r["audit"]["independent"][0]["isotope_positions"])
flow = octk.generate_mechanism("C/C=C/[13C](=[18O])C[C@H](OC)C", "Luche", show=False)
print(flow["steps"][["action", "independent_electrons"]])
```

In **Index → generate_mechanism**, choose `NaBH4/CeCl3` and replay
the same example. The first arrow pair shows
hydride addition to carbon and movement of the carbonyl π pair onto
oxygen. Workup then protonates oxygen. The formal drawing uses
borohydride and water; it omits cerium coordination and does not
identify the actual boron species in solution.

To follow a labeled atom, try **Typed reagent** `[K+].[13CH3][18O-]`
with **Substrate** `C[C@H](Br)CC` and **Solvent** `DMF`. Leave **Partner**
blank. The carbon-13 and oxygen-18 enter the ether together in substitution.
In elimination they stay in the methanol coproduct. The potassium ion is
a spectator and is omitted from this reaction ledger.

```python
import organic_chemistry_toolkit as octk

report = octk.predict_reaction("C[C@H](Br)CC", "[K+].[13CH3][18O-]", "DMF")
for row in report["candidates"].itertuples():
    print(row.mechanism, row.products, row.changes["coproducts"])
```

### Which molecule supplies the ether oxygen?

Change **Solvent** to `methanol`. In the product list, compare **direct**
and **after exchange**, then click **Explain selected path**. Direct
attack puts both labels in the ether. After proton exchange, ordinary
methanol supplies the attacking oxygen and the labels stay in the
methanol coproduct. Check **Compare stereochemistry** to see both possible
alkene geometries where either methylene hydrogen can align for elimination.

```python
flow = octk.generate_mechanism("CCBr", "[K+].[13CH3][O-]", "methanol", show=False)
for row in flow["candidates"].itertuples():
    print(row.Index + 1, row.products, row.changes["active_oxygen"])
print(flow["steps"][["path", "step", "action"]])
```

`active_oxygen` gives the input slot and atom index, starting at zero.
Slot 0 is the substrate, 1 the supplied anion, and 2 the solvent as
written in `changes["net_inputs"]`. `product_origins` and
`coproduct_origins` use the same numbering.

For simple open-chain alkyl chlorides, bromides and iodides, try sodium
methoxide in ethanol or sodium ethoxide in methanol. When the alcohol
and supplied alkoxide match, select **alkoxide or thiolate** and enter
`CC[O-]` as **Partner** in ethanol to compare both atom histories for
the same ether. The usual named ethoxide profile in ethanol retains its
standard product comparison. These paths do not predict equilibrium
fractions or a product ratio.

### Reading printed conditions

In **Reactions → Predict**, enter `CC(C)O` as **Substrate** and
`1. NaH; 2. CH3I` as **Typed reagent**. Leave **Partner** blank: the
methyl iodide is already specified. Hydride removes the alcohol proton,
then oxygen attacks the methyl carbon. The resulting ether is `COC(C)C`.

```python
import organic_chemistry_toolkit as octk

r = octk.predict_reaction("CC(C)O", "1. NaH; 2. CH3I")
print(r["reagent"], r["resolved_partner"], r["candidates"].products.tolist())
print(r["audit"]["independent"][0]["net_balance"])
steps = octk.generate_mechanism("CC(C)O", "1. NaH; 2. CH3I", show=False)["steps"]
print(steps[["before", "after", "independent_electrons"]])
```

- Use commas for materials present together and `then` or numbered stages
  for order. For example, `1. DIBAL-H, -78 °C; 2. water` specifies a cold
  reduction before workup. **Temp (°C)** accepts a number, such as `-78`.
  Two conflicting temperatures or solvents cause an error.
- Enter a separately drawn reactant in **Partner**. `heat` with a conjugated
  diene and activated alkene can suggest a cycloaddition. Heat alone rarely
  specifies a reaction. Read **Notes** for assumed conditions and extent.
- Each `products` tuple is one outcome. An alkene and a departing amine
  may be formed together. `preferred_ring` compares ring monobromides
  only; `favored_groups` is the overall comparison. An empty ranking
  means the evidence did not resolve a preference.
- A balanced net reaction does not verify each electron movement.
  Unsupported conditions or no candidates mean the model could not answer.

Try these **Substrate** and **Typed reagent** pairs with the other boxes
blank. Select **Compare stereochemistry** to inspect new configurations.

| Substrate | Typed reagent | What to check |
|---|---|---|
| `C[C@H](O)CCC` | `MsCl, Et3N then NaOAc in DMF then NaOH, water, heat` | The first operation makes a leaving group. Acetate attacks from behind. Hydrolysis removes the acetyl group without flipping the carbon again. Try **Synthesis Studio → Sequences → Invert an alcohol via acetate** to edit the stages. |
| `CC[C@H](O)CCC` | `MsCl, Et3N then potassium benzoate in DMF then KOH, water, heat` | Replace `potassium benzoate` with `[K+].[O-]C(=O)c1ccccc1` or `sodium propionate`. Compare the ester intermediates. The alcohol ends up inverted in each substitution pathway. Elimination can compete. |
| `CC[C@H](Br)CCC` | `KN3 then LAH then water` | Follow the nitrogen that replaces bromine. It stays attached as the other two nitrogens leave as N₂. The arrows show formal electron accounting; the free amine assumes isolation after workup. |
| `C[CH+]CC` | `water` | Start with a charged carbon. Water donates a lone pair. The immediate product still has a positive charge, now on oxygen. Compare with `acetic acid` and see which oxygen keeps its H. |
| `C[NH+]=C1CCCC1` | `[AlH4-]` | Follow H from aluminum to carbon. The C=N bond becomes a single bond and nitrogen loses its positive charge. The ledger includes AlH₃. |
| `C[O+](C)C` | `[C-]#C` | Acetylide takes a methyl group. Look for both propyne and dimethyl ether in the same answer. |
| `CCc1ccccc1` | `NBS/hv` | Each fishhook moves **one** electron. A bromine radical removes H. The carbon radical reacts with Br₂, releasing another bromine radical. |
| `C=CC(C)CC` | `NBS heat` | Turn on face enumeration. Compare capture at either end of the allylic radical. The resonance drawing represents the same radical, not another reaction step. |
| `CCC(C)CC` | `Br₂ hν` | Compare abstraction sites in an alkane. The arrows show propagation only. Site weights are illustrative, not yields. |
| `CCC(O)C(C)C` | `catalytic sulfuric acid` | Assuming water removal and equilibration, compare direct elimination with a hydride shift. Two paths can lead to the same alkene. Leave solvent and temperature blank for this model. |
| `CCOC(C)=O` | `hydroxide (first addition)` | Stop after hydroxide attacks the ester. The former carbonyl oxygen now carries a negative charge. For supported single esters, a bare `OH⁻` assumes this first step. Choose `NaOH/H2O (excess)` to continue through cleavage and proton transfer. |
| `CCOC(=O)CC` | `H3O+ (first protonation)` | Stop when the carbonyl oxygen takes a proton. The other product is water. In **Problems**, put `Request: first step` on its own line after `Reagent: H3O+` or `Reagent: OH-`. Bare `H3O+` asks for the hydrolysis endpoint. |
| `O=C1OCCC1` | `LiAlH4 (first addition)` | Stop after a single hydride adds. The ring is still closed. Look for the O–Al bond and separate Li⁺. In **Problems**, select **First lactone hydride addition**. Remove `Request: first step` to compare the complete reduction. |
| `CC=CO` | `enol tautomerization` | Follow a proton to carbon, then watch water remove the oxygen proton to form propanal. In **Problems**, select **First enol protonation** to stop at the charged intermediate and water. |
| `C[CH+]C(C)C` | `carbocation rearrangement` | Follow a neighboring C–H bond as it moves to the positive center. The new cation is still charged. No trapping reagent was supplied. |
| `C=CC(C)CC` | `MeOH/H+` | Select **Compare stereochemistry**. Compare direct methanol capture with capture after hydride migration. The paths do not establish a product ratio. |
| `CCCC#C` | `BH3, THF then NaOH, H2O2` | Compare aldehyde and ketone formation after a single addition. BH₃ can add again, so this model does not promise selective aldehyde formation. |
| `C=CCC#C` | `excess hydrogen, Pt` | Count three molecules of H₂ for complete reduction. The result is a net surface model. |
| `CCC#CCCC` | `H2, Lindlar Cat.` | Both hydrogen atoms add from the same face. Look for the Z alkene, then compare with `Na/NH3`. |
| `CCC(C)CC` | `bromine, heat` | Heating can start a radical chain. Compare the favored substitution site with `Br2/hv`. The replay shows propagation, not initiation. |
| `COC(=O)CCC(C)=O` | `(a) excess LAH in dry THF; (b) acidic work-up` | The reducing agent meets the ester and ketone before the acid is added. Compare with one-site reduction by removing `excess`. |
| `CCCCBr` | `sodium thiophenolate (1.3 equiv.) in dimethyl sulfoxide` | A sulfur nucleophile replaces bromide at a primary carbon. The amount is recorded, not converted to a yield. |
| `CCOC(C)=O` | `1) KOH(aq), heat 2) H3O+` | Watch the ester split into ethanol and acetate. The acid workup converts acetate to acetic acid. Compare with `NaOH/H2O (excess)` to stop at the salt. |
| `NCCO` | `Ac2O (excess), pyridine` | Follow two acetyl transfers. The amine becomes an amide, and the alcohol becomes an ester. Each transfer releases one acetic acid equivalent. |
| `CCCCCl` | `React this primary chloride with sodium cyanide in DMF at room temperature.` | The chloride leaves and cyanide adds one carbon. The toolkit checks the named substrate against your drawing. Try changing the drawing to a secondary chloride. |
| `C=C(C)C=C` | `pent-2-yne` | Compare two ways to join the diene and alkyne. One of the alkyne’s two π bonds remains in the ring. These drawings do not establish that the reaction will proceed readily. |
| `CCOC(=O)CC` | `1. DIBAL-H -78 °C 2. H2O` | Look for propanal. The model assumes limited hydride and a cold quench. Remove the temperature to see why the preference depends on conditions. |
| `CCC(=O)Cl` | `excess NH3` | One ammonia molecule supplies the amide nitrogen. A second accepts a proton. Look for ammonium and chloride in the final mechanism state. |
| `C1CC[C@H]2O[C@H]2C1` | `EtMgCl then dilute aqueous acid` | Attack opens the oxygen bridge from behind. The incoming ethyl group and OH end up on opposite faces. Compare both attack sites. |
| `CCOC(=O)CBr` | `PPh3 then n-BuLi then propanal` | PPh₃ replaces Br, then the base removes a proton. Only then does the ylide react with the aldehyde. Compare both alkene geometries and follow the oxygen into phosphine oxide. |
| `O=Cc1ccc(Cl)cc1` | `(2,6-dimethoxybenzylidene)triphenylphosphorane` | This ylide is already prepared. Its aromatic ring helps spread the charge. Both E and Z are possible; no preference is assigned. |
| `[Li+].CC(OC)O[AlH3-]` | `aluminate collapse` | Follow the return of C=O and transfer of the departing methoxy group to aluminum. This formal step groups bond changes together; it does not predict their timing. Li⁺ stays in the drawing. |
| `CCOC(=O)CC` | `1.0 eq. LDA` | One equivalent of strong base removes H next to the carbonyl. The negative charge is shared between C and O. The drawing shows one resonance form, before workup. |
| `CCC(N)=O` | `HCl, water, heat` | Follow water addition, departure of ammonia and its protonation to ammonium. The model assumes prolonged heating. |
| `CC1(C)OCCO1` | `excess water, catalytic acid` | Recover the ketone and ethylene glycol together. This assumes mild acid and prompt neutralization; longer treatment can move an alkene. |
| `CC[Li]` | `(R)-2-methyloxirane then aqueous workup` | Leave Partner blank. The named epoxide becomes input 1, the drawn donor input 2. Attack opens the ring at CH₂ and preserves the other center. For two drawings choose `alkyl metal then aqueous workup`, with the electrophile as Substrate. |
| `CC(=O)CCCCBr` | `ethylene glycol/H+ then Mg/THF then butanal then H3O+ then excess water, catalytic acid then PCC` | Protect the ketone before making the Grignard reagent. Addition and workup count as one operation. Compare intermediate structures as the ketone returns and the new alcohol is oxidized. These are net changes, without elementary insertion arrows. |
| `CCC=O` | `drawn ylide olefination` | Load the example to fill Partner. Compare both alkene geometries. Under the assumed dry, salt-free conditions, an alkyl ylide usually favors Z and a carbonyl-stabilized ylide usually favors E. Follow the oxygen into triphenylphosphine oxide. |
| `CCC(=O)O` | `butan-1-ol, catalytic acid` | The incoming alcohol supplies the ester oxygen. For another primary alcohol, choose `primary alcohol/H+` and draw it in Partner. The preference assumes excess alcohol and water removal. |
| `CC(O)=NC` | `imidic acid tautomerization` | Follow proton exchange and the change from C=N to C=O. The neutral amide is favored. In Problems, a blank Reagent line also works for this isolated imidic acid. |
| `CCC(C)=O` | `ethylamine pH 4` | Follow six steps through the amino alcohol to the imine. Mild acid helps water leave. Compare the two geometries without assuming a ratio. |
| `CCC(C)=O` | `HCN` | Select **Compare stereochemistry** to see both cyanohydrin configurations. Trace cyanide is assumed. Addition is reversible. |
| `CC=O` | `acetylide then aqueous workup` | Enter `[C-]#Cc1ccccc1` in Partner. The negatively charged carbon adds first; the separate quench supplies the OH proton. |
| `CCC[Li]` | `2 n-propyllithium, CuI` | The drawing counts twice. Use the resulting lithium dialkylcuprate with `1-bromocyclohexene` to replace vinyl bromine. The ledger gives net changes, without modeling copper oxidation states along the path. |
| `CC[Mg]Cl` | `(2R)-2-methylbutanal then water` | Compare the two faces of the aldehyde. The existing center retains its arrangement. Only the new alcohol center varies. |
| `O=C1OCCC1` | `ethylamine, heat` | Nitrogen replaces the ring oxygen at the carbonyl. The ring opens, so the OH and amide stay in **one** molecule. Follow the three formal steps; proton shuttles are simplified. |
| `COc1ccc(C=O)cc1` | `ethyl (triphenylphosphoranylidene)acetate` | The preformed Wittig reagent replaces the aldehyde oxygen with a carbon group. Compare E and Z. The neighboring ester stabilizes the reagent; E is generally favored under the assumed dry, salt-free conditions. |
| `Br[Mg]CCCCCC1OCCO1` | `butanal then H3O+ (complete hydrolysis)` | A protected aldehyde survives carbon addition. Completing the acid treatment releases the aldehyde and ethylene glycol. A brief quench alone does not establish this outcome. |
| `CCOC(=O)CCCCC(=O)OCC` | `one equivalent LDA then H3O+, heat` | The ester ends react with each other. After hydrolysis and loss of CO₂, look for cyclopentanone and **two** ethanol molecules. Assume dilute, dry addition followed by prolonged heating in aqueous acid. |
| `CC#CCC` | `HgSO4 H2SO4 H2O` | Compare two possible ketones. Follow the oxygen from water through an enol, a structure with OH on a double-bond carbon. The arrows show a simplified catalyst cycle; neither orientation is preferred here. |
| `O=C(Cl)CCc1ccccc1` | `AlCl3` | Find the new bond between the acid chloride carbon and the aromatic ring. Follow the temporary loss and return of aromaticity. The free ketone assumes workup. |
| `C[C@H]1C[Br+]1` | `water` | Start halfway through bromohydrin formation. Water attacks from behind the bridge, usually at the more substituted end. The oxygen still has two H atoms. Paste `C[C@@H]([OH2+])CBr` with `water` to see the next proton transfer. |
| `CC[C@H](C)[OH+]P(Br)Br` | `Br⁻` | Bromide replaces the activated group from behind. The carbon inverts. Find `OP(Br)Br` in the final mechanism drawing. |
| `ClC1CCCCO1` | `MeOH/heat` | The ring oxygen helps chloride leave. Turn on face enumeration to compare both methanol approaches. Heating can also favor elimination; this model shows the substitution branch. |
| `FC1(CCl)CCCC1` | `NaI/acetone/heat` | Find the primary C–Cl bond. Iodide displaces chloride while the C–F bond remains. Branching can slow this reaction. |
| `CCC(Br)C` | `H2O/heat` | Follow one direct substitution pathway. The unspecified alcohol center leaves both hands possible. No claim is made about competition with elimination or rearrangement. |
| `CC1C=CC=C1` | `NaOMe/MeOH then neutralize` | Follow the H between the two double bonds. The negatively charged ring has six π electrons. Adding H back at different positions gives new isomers and can regenerate the starting structure. |
| `NCCCC=O` | `HCl (cat.)` | The amine and aldehyde are on the same chain. Follow the six arrow steps to see a five-membered ring form, water leave and the acid return. The neutral imine assumes water removal and isolation. |
| `CC(O)C1CCC1` | `H2SO4` | The four-membered ring can expand when water leaves. Compare the favored five-membered alkene with direct elimination. This assumes dehydrating acid. Try `H3PO4, heat` to specify heating. |
| `C1=CCCCC1` | `1. mCPBA 2. KOH, water` | The first stage makes a three-membered epoxide. Hydroxide attacks from the opposite side in the second stage. Follow both oxygen atoms into the trans diol. |
| `CCC(Br)(c1ccccc1)c1ccccc1` | `DMSO, heat` | Compare with `water` at room temperature. Two phenyl rings help stabilize the positive charge after bromide leaves. The model favors loss of a neighboring hydrogen on heating in DMSO, and capture in unheated water. |
| `CC(=O)CCC1(C)OCCO1` | `1. EtMgBr 2. H3O+` | Ethyl adds to the exposed ketone. A brief acid rinse may leave the protected ketone intact. Longer contact with aqueous acid can uncover it. Compare both products; the label gives no duration. |
| `CC(C)=CCC#C` | `1 equivalent HBr` | Compare the two sites. Ionic addition to the isolated double bond can give a tertiary carbocation. The triple bond is less reactive here. Move the two bonds next to each other (`CC(C)=CC#C`) to see why the isolated-site preference no longer applies. |
| `CCC(=O)CCC=O` | `1. 1 equiv. MeMgBr 2. H3O+` | Compare attack at the aldehyde and ketone. The less crowded aldehyde is favored here. One equivalent does not guarantee that every molecule reacts exactly once. |
| `CCC(=O)CCC=O` | `ethylene glycol, H+; NaBH4; H3O+` | If you isolate the protected aldehyde first, the ketone is available for reduction. The last stage restores the aldehyde. |
| `CC(=O)CCC1OCCO1` | `NaBH4` | Set Solvent to `EtOH`. The free ketone is reduced while the protected carbonyl stays masked. Compare both faces. |
| `CCOC(C)(OCC)CC` | `H2O/H+` | Set Solvent to `water`. Follow seven steps to butan-2-one and two ethanol molecules. |
| `C=[N+](C)[O-]` | `cis-2-butene, heat` | Select **Explain selected path**. Both bonds form on one alkene face. Change `cis` to `trans` to move the methyl groups to opposite ring faces. |
| `[2H][C@H]1C=CC=C[C@H]1[2H]` | `heat` | Follow the two deuterium labels as the ring opens. The two ends rotate in opposite directions. Both allowed rotation choices are shown without predicting a ratio. |
| `CCCC#C` | `1. NaNH2; 2. CH3CH2I` | The terminal alkyne loses H before its carbon attacks ethyl iodide. Reversing the order changes the problem. |
| `CCC1CO1` | `MeMgBr, ether then mild H3O+` | The new carbon bond forms at the less crowded end of the epoxide. Water is added later to turn the alkoxide into an alcohol. |
| `OCCCC(=O)O` | `cat. sulfuric acid` | The alcohol and acid ends join to make a five-membered cyclic ester. The model assumes water removal. |
| `CCOC(=O)CC(=O)C` | `strong H3O+, heat` | The ketone and ethanol form together. Look under **Other fragments** for `O=C=O` (carbon dioxide). |
| `OCCC[C@H]1CO1` | `H+` | The tethered alcohol can form two rings. The five-membered closure attacks the more substituted epoxide carbon from behind. |
| `NCCCCCl` | `BuLi, THF` | The base removes a nitrogen proton. Nitrogen then attacks the carbon bonded to chlorine to close a ring. |
| `CC(=O)c1ccc(O)cc1` | `hydroxide ion` | Look for negative charge on the phenolic oxygen. Hydrogen next to the ketone is less acidic. |
| `CC=CC(=O)C` | `LDA` | Count outward from the carbonyl: alpha is one carbon away, gamma is three. Try `LDA (gamma)` only if the question specifies that site. |
| `CC(N(C)C)CC` | `1. excess CH3I 2. Ag2O, H2O 3. heat` | The alkene and amine belong together. The prediction covers the net sequence. |
| `CCC(=O)Cl` | `NaN3 then H2O/heat` | The carbonyl carbon leaves as carbon dioxide. The amine has one fewer carbon. An alcohol can trap the intermediate instead. |
| `CC(=O)C=C` | `1) KCN 2) H3O+ 3) BH3 4) H3O+` | Follow the cyanide carbon to `CH2OH`. This assumes addition at the beta carbon, complete hydrolysis, drying and selective reduction of the acid. The ketone stays intact under those assumptions. |
| `CC[Mg]Br` | `CO2` | Before acid is added, the product is a negatively charged carboxylate. Compare `1. CO2 2. H3O+` to see the neutral acid. |
| `C[S+](C)C.[I-]` | `NaH` | Hydride takes H from a carbon next to sulfur. Look for adjacent positive and negative charges in the ylide. |
| `Cc1ccccc1Br` | `NaNH2, NH3` | Find H next to the brominated carbon. Losing H and Br gives benzyne. Compare attack at either end of its short-lived triple bond. |
| `C=CC=C` | `(Z)-pent-2-enal` | The name supplies the partner. Compare `(E)-pent-2-enal` to see how the two groups change from the same face of the ring to opposite faces. |
| `CNCCC(C)=O` | `formaldehyde, H+` | A carbon from formaldehyde links nitrogen to a carbon beside the ketone. The ring product is a net prediction. |
| `CC1(OCCO1)CCCCNC` | `1. H3O+ 2. NaBH3CN, H+` | Acid uncovers a ketone. The amine can close a ring before reduction. No single new face is assumed. |
| `CC(=O)CCCC=C` | `OsO4 then H+` | Compare the open diol with a possible cyclic ketal. The amount of water matters. Only the diol has an arrow replay. |
| `CC(=O)CC(O)(C)C` | `basic aqueous solution, heat` | Retro-aldol cleavage gives two molecules of acetone together. Follow the three arrow steps. Dehydration can compete. |
| `OCC(=O)[C@@H](O)CO` | `aqueous base` | Compare four open-chain sugar drawings, including return to the starting sugar. The model follows one round of exchange, not the full solution mixture. |
| `CC#[N+][O-]` | `heat` | Set Partner to `C#CC(=O)OC`. Check both ways the ends of the dipole can join the alkyne to form a five-membered ring. |
| `C/C=C/Br` | `Pd(0), triethylamine` | Set Partner to `C=CC#N`. Compare the favored linear E alkene with the Z and branched alternatives. The original double bond keeps its geometry. |
| `OCCO` | `butanal, TsOH` | Both OH groups join the aldehyde carbon, assuming water removal. A small ring needs two OH groups on the same face. |
| `NCC(=O)OC` | `N-acetyl-L-alanine, DCC, THF` | DCC activates the acid. The free amine makes the peptide bond. Compare the D form; retention assumes prompt coupling before epimerization. |
| `CCOC(=O)CCC(=O)CCC#N` | `1. excess LiAlH4 2. H2O` | Sufficient hydride reduces all three isolated sites. Ethanol is released too. The new alcohol face is unspecified. |
| `Brc1ccccc1` | `1. HNO3/H+ 2. NaOMe` | Separate the acid before adding methoxide. Nitro next to or opposite the halogen helps substitution; meta alone does not. |
| `C=CC#N` | `1,3-butadiene, heat` | Leave Partner blank. The indexed drawings put the named diene first and your alkene second. |
| `CCC#CC=CC` | `maleic anhydride` | Under mild conditions the enyne cannot close like an ordinary diene. **No reaction** is a scoped negative prediction. **No prediction** means the model cannot decide. |
| `O=C1OCCC1` | `(i) two equivalents methyllithium, THF (ii) water` | The first addition opens the cyclic ester. The second adds to the resulting ketone. **Explain selected path** shows both additions and both workup protons. |
| `OCCCC=C` | `1. TBSCl, imidazole 2. mCPBA 3. EtMgBr 4. mild H3O+ 5. TBAF` | The silyl group shields the original OH. After epoxidation, ethyl adds at the terminal carbon. Fluoride restores the original OH. This net answer leaves the new alcohol configuration open. |

One equivalent means one mole of reagent per mole of starting material.
Compare `HBr (1.0 eq.)` and `2 equivalents hydrogen bromide` on `CCC#CC`.
One addition leaves a double bond; two give two bromines on the same
carbon. Neither amount decides **which** carbon reacts. In rankings,
two mirror images can be favored together over a different reaction
without one mirror image being preferred.

### Blind Test Studio

To repeat a graded batch later, open **Review previous assessments**.
Paste the downloaded `assessments.json` into **Saved assessments** and
click **Recheck saved predictions**. This regrades the locked predictions,
runs the current model separately and lists gains and losses by metric.
**Download comparison** saves the new locks and both grades. The answer
key is used for scoring, never as input to prediction. This is a development
comparison, not a new blind assessment.

In Jupyter, run `import organic_chemistry_toolkit as octk` and
`octk.dashboard("Blind Test Studio")`. Try the default bromoethane question:

1. Select **Grade favored set**, then **Lock prediction**. Download the JSON
   before opening the key. Its digest detects edits against the original
   fingerprint; it cannot establish when someone saw the answers.
2. Enter `CCO` under **Expected groups** and select **Compare with key**.
   Ethanol is included and favored. The candidate list also contains an
   elimination product, so it does not equal a major-only key.
3. **Build assessment PDF** exports this question. Download the session
   assessments before closing. **New question** keeps reaction fields:
   replace or clear the example conditions before locking another question.

For a new problem, type SMILES or transfer drawings. Put alternative outcomes
on separate lines. Join co-products with dots and repeat identical fragments.
Turn off exact stereo before locking if the question leaves geometry open.
Isotope labels still count. See the [dashboard fields](DASHBOARD_FIELDS.md).

In **Retro → Compare routes**, load **Alkylate a cyclic keto ester**
or **Fuse rings by conjugate addition**. [Trace the target carbons](REASONING.md#which-carbons-survive-the-route)
and see why two possible alkylation sites can give different products.

In Synthesis, try a [two-step route from a diester to a cyclic ketone](REASONING.md#building-and-opening-carbonyl-rings).
Route details show which small molecules form alongside each intermediate.

In Reactions, load `AgNO3` and compare the two trienes. See
[What can compete at an allylic site?](REASONING.md#what-can-compete-at-an-allylic-site)
for arrow replay, thermal ring closure and new ring disconnections.

Compare `H2/RhCl(PPh3)3` and `H2/Pd-C (excess)` on
`C=CCC(C)=CC`. See [Which bond does the catalyst reduce?](REASONING.md#which-bond-does-the-catalyst-reduce)
for competing sites, protecting groups and chiral catalysts.

Try `CC(=O)CCCC(C)=O` with **intramolecular aldol**.
Compare [ring formation and elimination](REASONING.md#when-does-the-ring-lose-water)
and work backward from the conjugated product.

Try `OCC(CCl)CBr` with `NaOH` and click **Explain selected path**.
See [What can the intermediate do next?](REASONING.md#what-can-the-intermediate-do-next)
for ring formation, proton transfer and remote substitution.

Compare `NaBH4` with `NaBH4 (excess)` on `CC(=O)CCC=O`.
The first lists single events; the second reduces both carbonyls. Click
**Explain selected path** to follow each transfer. The [carbonyl comparison](REASONING.md#which-carbonyl-reacts)
separates site preference from stereochemistry. Excess `NaBH4` and `H2/Pd-C`
cover one to four supported sites; excess `PCC` covers two to four separate
sites on simple open chains. A net change from drawn inputs can include atoms
from omitted reagents or workup. Check arrow replay separately.
When substitution competes with elimination, `preferred_elimination` can
identify a leading alkene even with no overall `favored_groups`. For example,
try `octk.predict_reaction("CC(Cl)CC", "NaOH")["preferred_elimination"]`.
For E2, the template and planner use anti alignment when both acyclic
centers are specified and only one beta hydrogen is available. On a
cyclohexane, a substituted beta carbon can lack the required trans hydrogen.
The E1 model does not impose this E2 constraint.

Open the [retrosynthesis notebook](examples/Retrosynthesis.ipynb),
[step-by-step setup](tools/RETROSYNTHESIS.md) or
[1.11.9 PDF guide](Organic_Chemistry_Toolkit_V1.11.9_Guide.pdf).

The [Dashboard field guide](DASHBOARD_FIELDS.md) explains
screen labels and every function parameter, including units and defaults.
In Synthesis Studio, **Operation** is the transformation (e.g. `esterification`);
**Partner** is the second molecule (e.g. ethanol, `CCO`, when starting with
acetic acid). For a one-input step such as `CCBr` with `NaOH`, use `NaOH`
as the operation and leave Partner empty.

**New in 1.11.0:** [Build a worked exam answer PDF](#build-a-worked-exam-answer-pdf),
[open a problem](#open-a-problem) or [try protected synthesis](#protected-synthesis).

**New in 1.10.0:** [Read spectrum images](#from-a-spectrum-image-to-an-unknown)
and [compare coupling routes and competing products](#coupling-partners-and-competing-products).
Try **Solve puzzle → Run tool** to [fill a missing reagent and intermediate](tools/RETROSYNTHESIS.md#solve-a-synthesis-puzzle).
For [drawing and structure naming](tools/RETROSYNTHESIS.md#draw-and-name-a-molecule),
open `octk.dashboard("Workspace")` and choose **Use drawing → Name structure**.
For 1.10.0, [install the editor files once](#draw--name-shows-a-preview-but-no-drawing-canvas).
In **Compare routes**,
you can also [include verified AI suggestions](tools/RETROSYNTHESIS.md#optional-ai-proposals).
Load **Recover dienophile geometry** to [work backwards from a trans cycloadduct](tools/RETROSYNTHESIS.md#check-stereochemistry-before-accepting-a-route).
Try **Move a terminal double bond** to [compare double-bond position and E/Z geometry](tools/RETROSYNTHESIS.md#moving-a-double-bond-versus-predicting-its-geometry).

**Try offline machine learning.** In **Retro → Compare routes**, load
**Meet at a primary alcohol**, expand **Search limits & strategy** and
set **Search order** to `learned`.
Compare it with `guided` (the default) using the same budget:

```python
import organic_chemistry_toolkit as octk

for order in ("guided", "learned"):
    result = octk.plan_retrosynthesis(
        "CCC=O", ["CCCOC(C)=O"], search=order, max_steps=2,
        max_nodes=30, forward_depth=1, carbon_stock=True, show=False,
    )
    print(order, result["status"], result["expanded"], result["limited"])
```

The bundled model estimates how many steps might connect a stock molecule
to a proposed precursor. It changes which branches are tried first.
Both orders check exact structures and replay the route. Fewer expansions
need not mean a faster search. The experimental model runs on CPU with
no account, download or extra installation. See the
[training and evaluation notes](benchmarks/v1120/ranking/README.md).

**Where does the ester oxygen go?** In **Reasoning**, load
[Ester hydrolysis with labelled hydroxide](REASONING.md#follow-an-ester-through-three-moves).
Compare the oxygen in acetate with the one in ethanol. Then try **Ester aminolysis**.
In **Plan routes**, [remove one ester while retaining another](REASONING.md#can-i-remove-one-ester-and-keep-another)
and follow the two different ethyl groups through the route.

**Which oxygen forms an enol ether?** In **Retro → Compare routes**, enter
`COC(C)=CC(C)=O` and stock `CC(=O)CC(C)=O; CI; CC[O-].[Na+]`.
Set one step and enable competition review. Keep the salt together as one
entry. The ketone reacts with ethoxide in dry THF before methyl iodide
enters. The enolate can bond through carbon or either oxygen.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("COC(C)=CC(C)=O",
    ["CC(=O)CC(C)=O", "CI", "CC[O-].[Na+]"], max_steps=1,
    carbon_stock=True, review_competition=True, show=False)
step = r["steps"].iloc[0]
print(step.conditions, step.ether_oxygen_origins)
print(r["competition"][["intended_set", "alternative_sets", "preference"]])
```

The pairs `(1, 2)` and `(1, 6)` mean that product oxygen 1 could come
from either ketone oxygen. Indices use the displayed canonical SMILES,
starting at zero. The inputs are listed as ketone, halide and salt;
`conditions` gives the order of addition. Inspect the route's arrow
replay to see the proton move and the halide leave. This terminal
operation covers simple acyclic ketones and the shared site of
1,3-diketones. It does not choose a major product or E/Z geometry.
**Open in Studio** keeps the salt on the arrow after `|`, for example
`ketone enolate O-alkylation | CC[O-].[Na+]`. The ketone and halide
remain editable structures. Keep the salt on the arrow to recheck
activation rather than just the two-structure net transformation.

**Can the planner make the ketone first?** Set **Depth** to 2. For
`COC(C)=C(C)C(C)=O`, enter
`CC(=O)CC(C)=O; CI; CC[O-].[Na+]; CI; CC[O-].[Na+]`.
The first methyl bonds to carbon. A fresh portion of ethoxide removes
the remaining middle hydrogen, then the second methyl bonds to oxygen.
Use **Replay arrows** on each step to compare the two attacks.

```python
import organic_chemistry_toolkit as octk

stock = ["CC(=O)CC(C)=O", "CI", "CC[O-].[Na+]", "CI", "CC[O-].[Na+]"]
r = octk.plan_retrosynthesis("COC(C)=C(C)C(C)=O", stock,
    max_steps=2, max_nodes=30, carbon_stock=True,
    review_competition=True, show=False)
print(r["steps"][["reaction", "stock_slots", "product"]])
print(r["steps"].iloc[-1].carbon_portions)
```

Here `stock_slots` is `(0, 1, 2)` then `(None, 3, 4)`. `None` means
the prepared ketone. `carbon_portions` gives each carbon's stock slot
and atom index in the canonical stock SMILES. `ether_oxygen_stock`
gives the product oxygen, original ketone slot and original oxygen.
Python counts from zero; the dashboard numbers stock entries from one.
The two-stage planner counts repeated portions for this sequence.
Freeform checks the reactions but does not track inventory quantities.

In **Compare routes**, click **Replay arrows**. In **Freeform**, choose
the solved arrow under **Inspect**, then click **Replay arrow**. Press
**Play transfer** for proton removal, switch to stage 2 for halide
capture, or drag the slider to inspect the arrows. The two stages use
the same atom numbers. The static diagrams remain below the player.

**Can the molecule close a ring?** In **Reasoning**, try
[Ring closure with inversion](REASONING.md#can-one-molecule-close-a-ring).
In **Plan routes**, try a fused ketone:

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("O=C1CCOc2ccccc21", ["Oc1ccccc1", "O=C(O)CCBr"],
    max_steps=3, max_nodes=30, first_match=True, carbon_stock=True, show=False)
print(r["steps"][["reaction", "product", "cautions"]])
```

First form the ether, then activate the acid, then close the ring.
Activating the acid first would let phenoxide attack the acid chloride
instead. Use sufficient base for the free acid and phenol in the first
step. The final closure must reproduce the ketone by electron movement.

**Which carbons become the ring?** In **Compare routes**, enter
`CCN1CCCC1` with stock `O=C1CCC(=O)O1; CCN`. Try two steps with full carbon
tracing. The ethyl group comes from ethylamine. All four ring carbons come
from succinic anhydride. The two carbonyl carbons in the intermediate
become the two `CH2` groups beside nitrogen.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("CCN1CCCC1", ["O=C1CCC(=O)O1", "CCN"],
    max_steps=2, first_match=True, carbon_stock=True, show=False)
print(r["steps"][["reaction", "forward_product"]])
print(r["steps"].iloc[-1].route_origins)
```

**Where did the nitrile carbon come from?** In **Plan routes**, use the
target and three starting materials below. The `13` marks one carbon so
you can follow it from hydrogen cyanide into the product.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis(
    "CCC([13C]#N)N1CCCC1", ["CCC=O", "C1CCNC1", "[13CH]#N"],
    max_steps=2, max_nodes=30, forward_depth=1, stock_only=True,
    carbon_stock=True, first_match=True, show=False)
print(r["steps"][["reaction", "forward_product", "coproducts"]])
print(r["steps"].iloc[-1].route_origins)
```

The amine adds to propanal. The temporary product has an OH and an N on
the same carbon. The next step loses water and captures cyanide through
an iminium ion. Read these as two events in one mixture. Neither face is
preferred by this model. Replace `[13CH]#N` with `C#N` and the labelled
target no longer matches the stock.

**Which nitrogen reacts?** In **Plan routes**, try this diamine. One
nitrogen sits in the ring; the other sticks out from it. Either can
replace fluorine on the activated aromatic ring.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis(
    "N#Cc1ccc(N2CCC(N)C2)cc1", ["N#Cc1ccc(F)cc1", "NC1CCNC1"],
    max_steps=1, max_nodes=30, stock_only=True, carbon_stock=True,
    first_match=True, show=False)
print(r["steps"][["forward_product", "other_products", "selectivity"]])
```

The requested product uses the ring nitrogen. `other_products` shows
the competing attachment through the outside nitrogen, alongside formal
HF (`F`) before base capture. `unranked` means the search found a way
to make the requested structure but cannot tell which site will win.

**How does a ring get its two carbons?** In **Plan routes**, try the
following five-membered oxadiazole. Look for the two lowercase `c` atoms
between the ring numbers. The ester provides the one next to the propyl
chain. Cyanogen bromide supplies the one bearing `N`.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis(
    "CCCc1nnc(N)o1", ["CCCC(=O)OC", "NN", "BrC#N"],
    max_steps=2, max_nodes=30, stock_only=True, carbon_stock=True,
    first_match=True, show=False)
print(r["steps"][["reaction", "forward_product"]])
print(r["steps"].iloc[-1].route_origins)
```

Hydrazine replaces the ester’s methoxy group, giving `CCCC(=O)NN`.
The two adjacent nitrogen atoms stay together as the ring closes.
The planner uses matching stock fragments to decide which possibilities
to check first. A match still needs to reproduce the product in the
forward direction. Check `other_products` for competing outcomes.

**What does the base do?** Try `octk.predict_reaction("O=C(Cl)CCc1ccc(F)cc1",
"morpholine, Et3N")`. Morpholine supplies the amide nitrogen. Triethylamine
captures acid. Inspect `result["candidates"]` after assigning the return
value to `result`. An empty `favored_groups` means the toolkit has not
ranked a preferred product. These examples model net reactions.

In **Coupling**, try `quinoxaline formation with a vicinal dicarbonyl`
with `CC(=O)C(C)=O` and `Nc1ccccc1N`. Each nitrogen takes a different
carbonyl carbon. For `benzimidazole cyclodehydration with a carboxylic acid`,
replace the first input with `CC(=O)O`. Both nitrogens now bond to the same
acid carbon under dehydrating conditions. Each net reaction releases two
waters; neither assigns a preferred orientation.

To keep an existing N-alkyl group, try `N-alkylbenzimidazole
cyclodehydration with a carboxylic acid` with `CC(=O)O` and `CNc1ccccc1N`.
For `vicinal diaminoazine cyclodehydration with a carboxylic acid`, use
`CC(=O)O` and `Nc1ncncc1N`. Compare the two positions for the ring NH:
these are tautomers, not two different carbon skeletons.

**Follow the two oxygens of an ester.** Select `1,2,4-oxadiazole from
amidoxime and ethyl ester` with `CC(N)=NO` and `CCC(=O)OCC`. In this net
model the carbonyl oxygen ends up in water, and the other ester oxygen
leaves with ethanol. The ring oxygen comes from the amidoxime. For the
alternate input `CC(=N)NO`, select the **N-hydroxyamidine tautomer** rule.
Choose the methyl ester version if your donor ends in `OC` instead of `OCC`.

**Protect an amino group while reacting at a ring nitrogen.** Try:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCn1nc(C)cc1N1C(=O)c2ccccc2C1=O",
    ["Nc1cc(C)n[nH]1", "O=C1OC(=O)c2ccccc21", "CCI"],
    max_steps=2, stock_only=True, carbon_stock=True,
    review_competition=True, first_match=True, show=False,
)
print(route["steps"][["reaction", "product"]])
```

The first step, `primary amine protection with phthalic anhydride`, keeps
the amino nitrogen and supplies eight temporary carbons. Compare both
possible ring N sites when adding ethyl. To remove the mask afterward,
use **Single reaction → phthalimide hydrazinolysis**. Check for other
groups that could react with hydrazine before choosing this route.

**When should I remove a protecting group?** Fmoc temporarily covers an
amine. Here the acid becomes a tert-butyl ester first. Base then removes
Fmoc, leaving the ester in place. In **Retro**, enter the two starting
materials separately and turn on carbon tracing.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CC(C)(C)OC(=O)CC[C@H](F)CN",
    ["O=C(O)CC[C@H](F)CNC(=O)OCC1c2ccccc2-c2ccccc21", "C=C(C)C"],
    max_steps=2, stock_only=True, carbon_stock=True,
    review_competition=True, first_match=True, show=False,
)
print(plan["steps"][["reaction", "product", "cautions"]])
```

The product keeps five carbons from the protected acid and four from
isobutene. The Fmoc carbons leave. If the stock instead contains
di-tert-butyl dicarbonate, use its own rule and check for competing Boc
protection. The two donors are not interchangeable inventory entries.

**Can the same reactants make two structures?** In **Coupling**, compare
`2-pyridone N-alkylation with primary bromide` and its **O-alkylation**
counterpart. Use `CCBr` first and `O=c1cccc[nH]1` second. The alkyl group
can attach to nitrogen or oxygen. Solvent and counterion matter, so the
planner shows the competing structure without choosing a winner.

For a different kind of choice, try `picoline addition to an aromatic aldehyde`
with `Cc1ccccn1` and `O=Cc1ccccc1`. Here the same bonds form, but attack
from opposite faces gives two mirror images:

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes(
    "Cc1ccccn1", "picoline addition to an aromatic aldehyde",
    "O=Cc1ccccc1", enumerate_faces=True,
)
print(result["product_outcomes"])
```

In **Single reaction**, try `Robinson-Gabriel oxazole cyclodehydration`
on `CC(=O)N[C@H](C)C(=O)CC`. Change `@` to `@@` and repeat. Both give
the same ring because that carbon becomes planar.

**Follow an ether through two steps.** In **Retro**, try `c1ccc(OC2CCCCC2)cc1`
from `Oc1ccccc1`, `OC1CCCCC1` and `CS(=O)(=O)Cl`. The alcohol first
becomes a mesylate. Phenoxide then replaces the leaving group, so the
ether oxygen comes from the phenol. For a stereogenic ring carbon the
substitution inverts its arrangement. Elimination to cyclohexene competes;
the route does not predict which product dominates.

**How does a nitrile become part of a ring?** Try this two-step example:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "O=C1NCc2ccccc21", ["COC(=O)c1ccccc1C#N"],
    max_steps=2, stock_only=True, carbon_stock=True,
    first_match=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

The nitrile becomes a primary amine. It attacks the neighboring ester,
forming a five-membered cyclic amide (a lactam) and releasing methanol.
This route assumes selective hydrogenation. A strong hydride can reduce
the ester too, removing the group needed for ring closure.

**Which part of an anhydride transfers?** In **Coupling**, try
`phenol acylation with anhydride` on `Oc1ccc(F)cc1` and `CCC(=O)OC(C)=O`.
Each possible ester comes with a different acid. In **Retro**, the planner
can match either acyl group to this same starting material, including
when the phenol itself must first be made.

**Why does a triazole have several drawings?** In **Coupling**, try
`3-amino-1,2,4-triazole from aminoguanidine and methyl ester (1H)`
with `NNC(=N)N` and `CCC(=O)OC`. Compare the 2H and 4H entries. These
are alternative placements of a proton, not three molecules formed
together. The alcohol and water are coproducts. With an unsaturated
ester such as `C/C=C/C(=O)OC`, addition across the conjugated double
bond can compete with ring formation.

**Which nitrogen stays in the indole?** In **Reactions → Named template →
Coupling**, try `Fischer indole synthesis` with `N[15NH]c1ccccc1` and
`CC(=O)c1ccccc1`. The nitrogen attached to the benzene ring stays in
the indole. The terminal nitrogen leaves as ammonia after neutralization.
Move the label to the other nitrogen to see the difference:

```python
import organic_chemistry_toolkit as octk

for donor in ("N[15NH]c1ccccc1", "[15NH2]Nc1ccccc1"):
    result = octk.reaction_outcomes(
        donor, "Fischer indole synthesis", "CC(=O)c1ccccc1"
    )
    print(result["outcomes"])
```

Three more **Coupling** examples:

| Template | Starting material and second reactant | What to check |
| --- | --- | --- |
| `aniline diazotization with nitrous acid` | `Nc1ccccc1` and `O=[15N]O` | The labelled nitrogen is farthest from the ring. In **Retro**, try `Oc1ccccc1` from these inputs with ordinary `O=NO` instead. Hydrolysis follows diazotization. |
| `indole C3 cyanation with chlorosulfonyl isocyanate` | `c1ccc2[nH]ccc2c1` and `O=[13C]=NS(=O)(=O)Cl` | The labelled carbon becomes the nitrile carbon. The model assumes DMF before water. |
| `N-alkylpyrrole C-acylation with an aromatic acyl chloride` | `Cn1cccc1` and `O=C(Cl)c1ccccc1` | Compare attachment next to nitrogen and one position farther away. These are alternative products, not a predicted ratio. |

**Follow the donor.** In **Reactions → Named template → Coupling**,
try these pairs. The named templates describe net reactions.

| Template | Inputs | What to follow |
|---|---|---|
| `primary alkyl bromide substitution with thioacetate ion` | `CCCBr` and `CC(=O)[S-]` | Sulfur attaches to the primary carbon. Bromide leaves. For `CCCCl` or `CCCI`, choose chloride or iodide instead. |
| `primary alkyl bromide substitution with thioacetic acid` | `CCCBr` and `CC(=O)S` | Base first removes the acidic proton. The formal HBr is trapped by base. Chloride and iodide have separate templates too. |
| `amine N-formylation with methyl formate` | `CCN` and `CO[13CH]=O` | Carbon-13 enters the amide. Methanol leaves. For `CCOC=O`, choose ethyl formate; ethanol leaves instead. |
| `amine N-sulfamoylation with sulfamoyl chloride` | `CNC` and `[15NH2]S(=O)(=O)Cl` | The labelled nitrogen stays on sulfur. The amine supplies the other nitrogen. |

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis("CCNC=O", ["CCBr", "CCOC=O"],
    max_steps=2, max_nodes=30, stock_only=True, carbon_stock=True,
    first_match=True, show=False)
print(plan["steps"][["reaction", "inputs", "forward_product", "coproducts"]])
```

**Which oxygen enters the acid?** In **Reactions → Named template →
Coupling**, choose **aromatic cyclic anhydride hydrolysis with hydroxide
then acid workup**. Use `O=C1OC(=O)c2ncccc21` and `[18OH-]`. The acid
workup supplies a proton. Compare the two possible positions of oxygen-18:

```python
import organic_chemistry_toolkit as octk

ring = "O=C1OC(=O)c2ncccc21"
opening = octk.reaction_outcomes(
    ring, "aromatic cyclic anhydride hydrolysis with hydroxide then acid workup", "[18OH-]"
)
for products in opening["outcomes"]:
    print(products)
```

The two carbonyl groups are different. With ordinary hydroxide (`[OH-]`)
both openings give the same unlabeled diacid. The model does not predict
which oxygen position will dominate or simulate oxygen exchange.

```python
import organic_chemistry_toolkit as octk

report = octk.reaction_outcomes("O=C1OC(=O)c2ncccc21",
    "aromatic cyclic anhydride hydrolysis with water", "O", explain=True)
row, = report["ranked_outcomes"]
trace = row["why"]["changes"]
for mapping in [trace["product_origins"], *trace.get("alternative_product_origins", [])]:
    print("Water oxygen ends at product atom", mapping[0].index((1, 0)))
```

Each mapping covers the **whole product set**. Keep coproducts together.
The first mapping explains the displayed bond changes. Symmetry can also
produce equivalent assignments; match limits can hide others. In a plan,
`atom_origin_options` lists each step's possible local mappings for its
forward product. `route_origins` still traces carbon along one replay.

- For **aromatic cyclic anhydride hydrolysis with water**, use `O` instead
  of hydroxide and select the water template.
- For **pyridinedicarboxylic anhydride mono-opening with an alcohol**, use
  `CO` (methanol) with the original ring. One acid group becomes an ester.
- For **benzylic chloride ether formation with a primary alcohol**, try
  `ClCc1ccc(C(=O)O)cc1` and `CCO`. This replaces chloride at the carbon
  next to the ring. Allow enough base to neutralize the acid and form
  alkoxide, then acidify. `Cl` represents formal HCl before base capture.
  An intact anhydride can consume the alcohol, so open it first.

**Where does the new carbon come from?** In **Reactions → Named template
→ Coupling**, choose **secondary amine hydroxymethylation with formaldehyde**.
Use `CNC` (dimethylamine) and `[13CH2]=O` (formaldehyde with carbon-13).
Then try **Mannich aminomethylation of a phenol or hydroxypyridone** with
the intermediate and `Oc1ccccc1` (phenol).

```python
import organic_chemistry_toolkit as octk

first = octk.reaction_outcomes(
    "CNC", "secondary amine hydroxymethylation with formaldehyde", "[13CH2]=O"
)
intermediate = first["outcomes"][0][0]
second = octk.reaction_outcomes(
    intermediate, "Mannich aminomethylation of a phenol or hydroxypyridone", "Oc1ccccc1"
)
for products in second["outcomes"]:
    print(products)
```

Follow `[13CH2]`: it connects nitrogen to a ring carbon next to the OH
(ortho), a ring carbon opposite it (para), or the oxygen itself. Each
line includes water (`O`). The intermediate can form reversibly, and the
oxygen-linked product can break down again. The three lines are candidates,
not a prediction of equal amounts or a single major product.

**Replacing two chlorides at phosphorus.** In **Reactions → Named template
→ Coupling**, choose **aryl phosphorodichloridate monoamination** with
`O=P(Cl)(Cl)Oc1ccccc1` and `CCN`. The amine replaces one chloride.
Use the intermediate `CCNP(=O)(Cl)Oc1ccccc1` in **aryl
phosphoramidochloridate alcoholysis** with `CC(O)CO`. This diol has two
alcohol sites. Compare the two products:

```python
import organic_chemistry_toolkit as octk

first = octk.reaction_outcomes(
    "O=P(Cl)(Cl)Oc1ccccc1", "aryl phosphorodichloridate monoamination", "CCN"
)
intermediate, = (s for s in first["outcomes"][0] if s != "Cl")
second = octk.reaction_outcomes(
    intermediate, "aryl phosphoramidochloridate alcoholysis", "CC(O)CO"
)
for products in second["outcomes"]:
    print(products)
```

Each line is a different site choice. `Cl` represents the HCl formed
alongside the product and trapped by base. The model does not choose a
favored site or assign a configuration at phosphorus.

**Making a carbon–carbon bond through an imine.** In **Reactions → Named
template → Coupling**, use **imine formation** with benzaldehyde
(`O=Cc1ccccc1`) and methylamine (`CN`). The nitrogen stays in the product.
Use the dry imine, not the original aldehyde, in the next reaction:

```python
import organic_chemistry_toolkit as octk

imine = octk.reaction_outcomes("O=Cc1ccccc1", "imine formation", "CN")["outcomes"][0][0]
addition = octk.reaction_outcomes(
    imine, "aldimine addition with a trimethylsilyl enol ether", "C=C(C)O[Si](C)(C)C"
)
print(addition["outcomes"])  # beta-amino ketone
```

In this Mannich reaction, the enol ether supplies the carbon that bonds to
the imine carbon. Its oxygen becomes the ketone oxygen after workup. The
model accepts terminal enol ethers and five- or six-membered cyclic ones.
It leaves newly formed stereocenters unspecified.

For **N-sulfinyl aldimine formation from sulfinamide and aldehyde**, use
`CC(C)(C)[S@](N)=O` and `CC=O`. The products include water. Separate and
dry the imine `CC=N[S@](=O)C(C)(C)C` before **Grignard addition to
N-sulfinyl aldimine** with `CC[Mg]Br`. The sulfur arrangement is retained;
it does not by itself establish the new carbon's configuration.

**Three inputs in two steps.** Build an intermediate before adding the
last partner. In **Reactions → Named template → Coupling**, choose
**alcohol activation with carbonyldiimidazole** using `CCO` and
`O=C(n1ccnc1)n1ccnc1` (CDI). Then choose **imidazolyl carbonate aminolysis
with a primary amine** using `CCOC(=O)n1ccnc1` and `CN`. The central
carbonyl carbon comes from CDI. To trace it in **Synthesis → Route search**,
use the same three starting materials and target `CCOC(=O)NC`.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCOC(=O)NC", ["CCO", "O=C(n1ccnc1)n1ccnc1", "CN"],
    max_steps=2, stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "inputs", "forward_product"]])
```

For a sulfur example, choose **acyl isothiocyanate formation from acyl
chloride and thiocyanate** with `CC(=O)Cl` and `N#C[S-]`. Use the
intermediate `CC(=O)N=C=S` with `CCN` in **primary amine addition to acyl
isothiocyanate**. The thiocyanate carbon becomes the carbon bonded to
sulfur. Adding the amine too early can give an amide instead.

**Which atom comes from which bottle?** In **Reactions → Named template
→ Coupling**, try these examples. The first uses a charged thiolate, so
fluoride leaves as an ion. The second uses labelled nitric acid: nitrogen-15
enters the ring substituent, and the drawing puts oxygen-18 into water.

```python
import organic_chemistry_toolkit as octk

print(octk.reaction_outcomes(
    "Fc1ccc(C#N)cc1", "activated fluorobenzene substitution with a thiolate anion", "CC[S-]"
)["outcomes"])
print(octk.reaction_outcomes(
    "c1ccccc1", "aromatic nitration with explicit nitric acid", "O=[15N+]([O-])[18OH]"
)["outcomes"])
```

The nitration drawing uses one formal oxygen assignment; it does not model
oxygen exchange. Compare the thiolate with neutral `CCS` in the thiol
example below. Separate chloride and bromide templates are also available.
For electron-poor nitrogen rings, try these pairs:

| Named template | First input | Second input |
|---|---|---|
| Activated bromoazine substitution with an alcohol | `Brc1ccncc1` | `CCO` |
| Methylsulfinyl azine substitution with a primary arylamine | `CS(=O)c1ncccn1` | `Nc1ccccc1` |
| Chloroazole substitution with a secondary dialkylamine | `Cn1nc(Cl)nc1` | `CNC` |
| Activated chloroazine substitution with ammonia | `Clc1ncc(C(=O)O)cc1` | `N` |

In the last example, excess ammonia also neutralizes the acid. Acidifying
at workup restores the carboxylic acid. An ester can react with ammonia
and is excluded from this example.

**Replacing a halogen on an aromatic ring.** In **Reactions → Named
template → Coupling**, compare these three ways to form a carbon–sulfur
or carbon–nitrogen bond:

```python
import organic_chemistry_toolkit as octk

for ring, rule, partner in [
    ("Fc1ccc(C#N)cc1", "activated fluorobenzene substitution with a thiol", "CCS"),
    ("Brc1ccccc1", "aryl bromide coupling with a primary arylamine", "Nc1ccccc1"),
    ("Fc1ccncc1", "activated fluoroazine substitution with hydrazine", "NN"),
]:
    print(octk.reaction_outcomes(ring, rule, partner)["outcomes"])
```

In the thiol example, move the cyano group to the meta position
(`Fc1cc(C#N)ccc1`). That position does not activate the substitution in
this model. The ortho and para rules also accept nitro groups, with separate
choices for chlorine and bromine. The arylamine example uses palladium
catalysis and also has an iodide option. Hydrazine can replace fluoride or
chloride next to or opposite a ring nitrogen. These net rules show the
departing halogen as HX before neutralization. For chloroazines the older
principal-product rule omits HCl; both drawings can describe the same cut.

**Changing both ends of a molecule.** In **Reactions → Named template →
Single reaction**, try the two examples below. Each aldehyde becomes a
primary alcohol, or both primary alcohols become aldehydes. The oxygen
atoms stay attached to their original carbon atoms.

```python
import organic_chemistry_toolkit as octk

print(octk.reaction_outcomes("O=CCCCC=O", "dialdehyde reduction with excess NaBH4")["outcomes"])
print(octk.reaction_outcomes("OCCCCCO", "double primary alcohol oxidation with PCC")["outcomes"])
```

For two inputs, choose **Coupling**. Try `CC(=O)Br` with `CCN` or `CNC`
for primary or secondary amine acylation. To make an anhydride, use
`CC(=O)O` with `CCC(=O)Cl` or `CCOC(=O)Cl`. For a diaryl ether, try
`Clc1ccccc1` and `Oc1ccccc1` with **aryl chloride O-arylation of a phenol**.
The displayed HBr or HCl represents acid before the base captures it.

**Opening an anhydride ring.** In **Reactions → Named template → Coupling**,
try a succinic, glutaric or phthalic anhydride with a primary amine,
secondary amine or alcohol. One carbonyl reacts; the other becomes a
carboxylic acid after workup. A primary amine can give an imide on heating,
so the mono-opening example assumes mild conditions.

```python
import organic_chemistry_toolkit as octk

opened = octk.reaction_outcomes(
    "O=C1CCC(=O)O1", "succinic anhydride mono-opening with a primary amine", "CCN"
)
print(opened["outcomes"])  # one molecule containing both an amide and an acid

exchange = octk.reaction_outcomes(
    "CCCBr", "primary alkyl bromide exchange with iodide ion", "[127I-]"
)
print(exchange["outcomes"])  # labelled propyl iodide and bromide ion
```

Substitute a methyl group on one side of the anhydride ring using
`O=C1C(C)CC(=O)O1`. Compare attack at the two different carbonyls.
For the halide exchange, use `[I-]` or a labelled iodide ion as the second
input, not neutral iodine. The chloride template accepts `CCCCl`.
The model treats sodium as a spectator and checks the incoming iodine
and departing halide separately.

**Two ways to make an ester.** In **Reactions → Named template → Coupling**,
enter the acid first. Compare where the oxygen between the two fragments
comes from:

```python
import organic_chemistry_toolkit as octk

for reaction, partner in [
    ("carboxylic acid activation with N-hydroxysuccinimide", "[18OH]N1C(=O)CCC1=O"),
    ("carboxylate SN2 ester formation with a primary alkyl bromide", "CCCBr"),
]:
    result = octk.reaction_outcomes("CCC(=O)O", reaction, partner, explain=True)
    print(result["outcomes"])
```

In the first example, use a carbodiimide such as DCC with
N-hydroxysuccinimide (NHS). Oxygen-18 from NHS joins the acid's carbonyl
carbon to nitrogen. The activated ester can hydrolyze. The drawn water
is bookkeeping: the departing acid oxygen can enter the urea byproduct.

In the second example, base forms a carboxylate. Its oxygen attacks the
carbon bearing bromine. The product is propyl propanoate. The formal HBr
is captured by base. Try the separate `carboxylate SN2 ester formation
with a primary alkyl chloride` template with `ClCc1ccccc1`. Unactivated
chlorides may react slowly. These examples show net changes, not yields.

**Trace an oxygen through ester hydrolysis.** In **Reactions → Named
template → Coupling**, use the ester first and the oxygen donor second:

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes(
    "CCC(=O)OC", "methyl ester hydrolysis with hydroxide then acid workup",
    "[18OH-]", explain=True,
)
print(result["outcomes"])  # labelled propanoic acid and methanol
```

The model puts oxygen-18 in the acid and the original ester oxygen in
methanol. The neutral acid requires the separate acid workup. Try
`ethyl ester hydrolysis with water` with `CCC(=O)OCC` and `[18OH2]`
for the reversible acid-catalyzed case. The drawings show one net atom
assignment; they do not predict oxygen exchange.

| Coupling template | First and second inputs | What to check |
| --- | --- | --- |
| `aryl chloride Suzuki coupling with an arylboronic acid` | `Clc1ccccc1` and `OB(O)c1ccccc1` | The carbons that bore chlorine and boron join. Use a catalyst suited to C–Cl activation. |
| `aryl bromide N-arylation of a secondary diarylamine` | `Brc1ccccc1` and `c1ccc(Nc2ccccc2)cc1` | Nitrogen gains a third aryl group. Iodides and carbazole have separate templates. |
| `Mitsunobu ether formation with a phenol` | `Oc1ccccc1` and `C[C@H](O)CC` | The alcohol center inverts. Phenolic oxygen enters the ether. Water is formal bookkeeping; the alcohol oxygen goes to phosphine oxide. |

**Which oxygen joins the rings?** In **Reactions → Named template → Coupling**,
try these aromatic substitutions. The phenolic oxygen stays attached to
its original ring and bonds to the carbon that loses the leaving group.

| Template | First input | Second input | What to check |
|---|---|---|---|
| `activated aryl fluoride substitution with a phenolic oxygen` | `O=Cc1ccc(F)cc1F` | `Oc1cccnc1` | Both fluorines are activated, one ortho and one para to the aldehyde. Compare both products without assuming a preferred site. |
| `methylsulfonyl azine substitution with a phenol` | `CS(=O)(=O)c1ccncc1` | `Oc1ccccc1` | The ring loses the entire methylsulfonyl group. Its methyl carbon stays with the sulfur-containing coproduct. |

```python
import organic_chemistry_toolkit as octk

report = octk.reaction_outcomes(
    "CS(=O)(=O)c1ccncc1", "methylsulfonyl azine substitution with a phenol",
    "Oc1ccccc1", explain=True
)
print(report["outcomes"])
```

The coproducts show formal acid accounting. The base and workup determine
their actual protonation. Check competing nitrogen sites and ester stability.

**Which atoms stay in the product?** In **Reactions → Named template**:

- **Coupling:** choose `C4-substituted pyrazole formation from a 1,3-diketone`.
  Use `CC(=O)C(CC)C(C)=O` and `NN`. The carbon between the two carbonyls
  becomes ring carbon 4 and keeps its ethyl group. Two waters leave.
  Different N–H positions may be tautomers, not separate preferred products.
- **Single reaction:** choose `terminal alkyne retro-Favorskii deprotection`.
  Try `CC(C)(O)C#Cc1ccccc1`. Both triple-bond carbons stay in phenylacetylene;
  the three-carbon mask leaves as acetone. Check base sensitivity.

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes(
    "CC(C)(O)C#Cc1ccccc1", "terminal alkyne retro-Favorskii deprotection"
)
print(result["outcomes"])  # [('C#Cc1ccccc1', 'CC(C)=O')]
```

**Which partner supplies the central carbon?** In **Reactions → Named template →
Coupling**, select a row below. Enter both structures in the order shown.

| Template | Starting material | Second reactant | What to look for |
|---|---|---|---|
| `dialkyl urea formation` | `CCN` | `CN=C=O` | The carbon in N=C=O ends up between two nitrogens. |
| `diaryl thiourea formation` | `Nc1ccccc1` | `S=C=Nc1ccc(F)cc1` | Sulfur stays on the central carbon. |
| `secondary amine capture of alkyl isocyanate alongside a lactam` | `CNCCC1CCC(=O)N1` | `CCN=C=O` | The free amine reacts. Strong base could change which nitrogen reacts. |
| `primary amine addition to acyl isothiocyanate` | `CCN` | `CC(=O)N=C=S` | Compare attack at N=C=S with competing acyl substitution. |
| `4-nitrophenyl ester aminolysis` | `CC(=O)Oc1ccc([N+](=O)[O-])cc1` | `CCN` | The amide and 4-nitrophenol form together. |
| `methyl ester acylation with dimethyl methylphosphonate` | `COC(=O)c1ccccc1` | `COP(C)(=O)OC` | The carbon directly bonded to P joins the ester carbonyl carbon. Methanol leaves after workup. |

For ureas and thioureas, use a dry, neutral amine. An amine salt needs
separate treatment. For the phosphonate, form the carbon nucleophile
before adding the ester. These templates show net products, not a
guaranteed major product or a complete mechanism.

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes("CCN", "dialkyl urea formation", "CN=[13C]=O")
print(result["outcomes"])  # Find the labelled carbon between the nitrogens.
```

**Where did the extra carbon come from?** In **Reactions → Named template →
Coupling**, enter these starting materials in order. Each row uses a
specific second molecule, so you can trace its atoms.

| Template | First | Second | Follow these atoms |
|---|---|---|---|
| `dithiane formation with explicit 1,3-propanedithiol` | `CC=O` | `SCCCS` | Both sulfurs and all three dithiol carbons enter the ring. |
| `oxazoline formation from an aromatic nitrile and amino alcohol` | `N#Cc1ccccc1` | `CC(C)(N)CO` | The nitrile carbon stays. Its nitrogen leaves as ammonia; the amino alcohol supplies ring N and O. |
| `alpha hydroxymethylation of a branched nitrile with formaldehyde` | `CC(C#N)c1ccccc1` | `C=O` | Formaldehyde supplies the new CH₂OH group. Deprotonation removes the original configuration at the adjacent carbon. |
| `furan alpha formylation with DMF` | `Cc1ccco1` | `CN(C)C=O` | DMF supplies the aldehyde carbon. The aldehyde oxygen comes from water during workup. |

In **Index → reaction_outcomes**, select `enumerate_faces` for the
nitrile addition. Compare the two configurations without assuming a
major product. For furan, an alpha site is a carbon next to the ring
oxygen. Try `Cc1cocc1` to see two different open alpha positions.

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "O=Cc1ccc(CCCC(=O)O)o1", ["O=C(O)CCCc1ccco1", "CCO", "CN(C)C=O"],
    max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

In **Retro → Compare routes**, use three steps and one forward level.
Ethanol temporarily protects the acid as an ester. After formylation,
hydrolysis releases the ethanol. Its carbons do not stay in the target.

**Which oxygen enters a benzoxazole?** In **Reactions → Named template →
Coupling**, try `benzoxazole formation from a carboxylic acid and ortho-aminophenol`.
Enter acetic acid `CC(=O)O` first and `Nc1ccccc1O` second. The amino
and hydroxyl groups must be neighbors. Their nitrogen and oxygen join
the acid carbonyl carbon to form the five-membered ring in `Cc1nc2ccccc2o1`.
The two waters in the result balance atoms on paper. They do not describe
the actual byproducts of the Deoxo-Fluor reagent.

In **Retro → Compare routes**, try three steps, one forward level and
full tracing. The planner first converts a methyl ester into the free acid,
then builds the ring and finally removes the Boc protecting group.

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "N1CCC(CC1)c1nc2ccccc2o1",
    ["COC(=O)C1CCN(C(=O)OC(C)(C)C)CC1", "Nc1ccccc1O"],
    max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

The one-pot step assumes the Boc group survives activation. Check for
reaction at the phenol oxygen instead of nitrogen, or an amide that
does not close into a ring.

**Which nitrogen forms the urea?** In **Reactions → Named template →
Coupling**, choose `secondary aliphatic amine addition to alkyl isocyanate`.
Try dimethylamine `CNC` with ethyl isocyanate `CCN=C=O`. The amine
nitrogen bonds to the carbon in N=C=O. The isocyanate nitrogen gains
a hydrogen, giving `CCNC(=O)N(C)C`. Use the neutral amine after any
acidic deprotection. Water can consume the isocyanate.

In **Retro → Compare routes**, try three steps, one forward level and
full carbon tracing. Here a Boc group temporarily blocks one nitrogen
while the lactam (cyclic amide) nitrogen receives an allyl group.
Removing Boc exposes the secondary amine for the last step.

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "C=CCN1CCN(C(=O)NCC)CC1=O",
    ["CC(C)(C)OC(=O)N1CCNC(=O)C1", "C=CCBr", "CCN=C=O"],
    max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product"]])
```

**Can an alkyne add to an aldehyde while keeping its ester?** In
**Reactions → Named template → Coupling**, choose `zinc-mediated methyl propiolate addition to an aldehyde`.
Enter methyl propiolate `C#CC(=O)OC` first and benzaldehyde `O=Cc1ccccc1`
second. This rule assumes a dimethylzinc (Me₂Zn) and ProPhenol premix,
followed by the aldehyde and then workup. The terminal alkyne carbon
bonds to the aldehyde carbon. The ester stays attached.

In **Index → reaction_outcomes**, check `enumerate_faces` to compare the
two possible configurations of the alcohol. Without a specified ligand
configuration, the toolkit does not choose a major enantiomer.

```python
import organic_chemistry_toolkit as octk

addition = octk.reaction_outcomes(
    "C#CC(=O)OC", "zinc-mediated methyl propiolate addition to an aldehyde",
    "O=Cc1ccccc1", enumerate_faces=True,
)
print(addition["product_outcomes"])

route = octk.plan_retrosynthesis(
    "O=C(O)C#CC(=O)c1ccccc1", ["C#CC(=O)OC", "O=Cc1ccccc1"],
    max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

In **Retro → Compare routes**, use three steps, one forward level and
full carbon tracing. Oxidation turns the alcohol into a ketone, removing
the new stereocenter. Hydrolysis releases the ester methyl group as
methanol. Three of the donor’s four carbons remain in the acid.
Check for competing methyl transfer during addition and unwanted
reaction at the triple bond during hydrolysis.

**Where do the three new ring carbons come from?** In **Reactions →
Named template → Coupling**, try `5-aminopyrazole condensation with diethyl ethoxymethylenemalonate`
with `CCn1nccc1N` and `CCOC=C(C(=O)OCC)C(=O)OCC`. The amino group
replaces the ethoxy group on the double bond, releasing ethanol.

Under **Single reaction**, use `Gould-Jacobs cyclization of a pyrazolylaminomethylenemalonate`
on `CCOC(=O)C(=CNc1ccnn1CC)C(=O)OCC`. A new six-membered ring forms
and a second ethanol leaves. Use `ester hydrolysis` on
`CCOC(=O)c1cnc2c(cnn2CC)c1O` to release the last ethanol. Only then try
`4-hydroxypyrazolopyridine-5-carboxylic acid decarboxylation` on
`CCn1ncc2c(O)c(C(=O)O)cnc21` to remove CO₂.

In **Retro → Compare routes**, choose four steps, one forward level,
competition review and full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCn1ncc2c(O)ccnc21", ["CCn1nccc1N", "CCOC=C(C(=O)OCC)C(=O)OCC"],
    max_steps=4, max_nodes=30, first_match=True, carbon_stock=True,
    review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

The donor contributes the two alkene carbons and one ester carbonyl
carbon to the ring. The other carbonyl carbon leaves as CO₂. The
4-hydroxy drawing represents one tautomer; a proton shift and changes
in double bonds give the 4-oxo form.

**Which end of an allyl group joins the ring?** In **Reactions → Named
template → Single reaction**, try `aromatic Claisen rearrangement of an allyl aryl ether`
on `C=CCOc1cc(C)ccc1`. The end farthest from oxygen bonds to the ring.
The two open positions next to oxygen give different phenols. A carbon-13
label lets you follow that end through the next ring closure:

```python
import organic_chemistry_toolkit as octk

shift = octk.reaction_outcomes(
    "[13CH2]=CCOc1ccccc1", "aromatic Claisen rearrangement of an allyl aryl ether"
)
phenol = shift["outcomes"][0][0]
print(phenol)  # C=C[13CH2]c1ccccc1O
closure = octk.reaction_outcomes(
    phenol, "ortho-allylphenol cyclization to a dihydrobenzofuran",
    enumerate_faces=True,
)
print(closure["product_outcomes"])
```

In **Index → reaction_outcomes**, select the cyclization, enter
`C=CCc1ccccc1O` and check `enumerate_faces`. The phenol oxygen closes
a five-membered ring. The two drawings show
possible configurations at the new center. The default drawing leaves
it unspecified; that is not a third stereoisomer.

In **Retro → Compare routes**, try `CC1Cc2cc(O)c(C)cc2O1` from
`CCC(=O)Oc1ccc(O)cc1C; C=CCBr`. Use four steps, one forward level,
competition review and full carbon tracing. The ester masks one phenol
until the final hydrolysis releases propionic acid. Check whether the
ester survives the heat and aluminum alkoxide used for ring closure.

**Which sulfur came from the reagent?** In **Reactions → Named template →
Coupling**, select `thiophene chlorosulfonation with chlorosulfonic acid`.
Try `CCC(=O)Nc1sccc1C` and `O=S(=O)(O)Cl`. The sulfur in the five-membered
ring stays in place. The reagent supplies a second sulfur in the new
`–SO₂Cl` group. Both open ring positions are candidates. `O` represents
water for atom balance, not an instruction to add water.

In **Retro → Compare routes**, use two steps, competition review and full
carbon tracing. The planner first turns the free amine into an amide:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCC(=O)Nc1sc(S(=O)(=O)Cl)cc1C",
    ["CCC(=O)Cl", "Cc1ccsc1N", "O=S(=O)(O)Cl"],
    max_steps=2, max_nodes=30, first_match=True, carbon_stock=True,
    review_competition=True, show=False,
)
print(route["steps"][["reaction", "inputs", "product"]])
print(route["competition"].iloc[-1].alternative_sets)
```

The acid supplies no carbon but is still required. Check whether the
amide survives the acidic conditions and whether the sulfonyl chloride
hydrolyzes. The proposed route does not establish a major product.

**Where does the methyl group go on an aminouracil?** In **Reactions →
Named template → Coupling**, try `6-aminouracil from N-alkylurea and ethyl cyanoacetate`
with `CCNC(N)=O` and `CCOC(=O)CC#N`. The ethyl group on urea stays on
ring nitrogen 1. The ester’s ethyl group leaves in ethanol. The nitrile
nitrogen becomes the amino group outside the ring.

Try `6-aminouracil N3 methylation with dimethyl sulfate` on
`CCn1c(N)cc(=O)[nH]c1=O` with `COS(=O)(=O)OC`. In **Retro → Compare
routes**, turn on competition review and carbon tracing to compare N3
with both carbonyl oxygens and the outside amino nitrogen:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCn1c(N)cc(=O)n(C)c1=O",
    ["CCNC(N)=O", "CCOC(=O)CC#N", "COS(=O)(=O)OC"],
    max_steps=2, max_nodes=30, first_match=True, carbon_stock=True,
    review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
print(route["competition"].iloc[-1].condition_alternatives)
```

Each candidate receives one methyl group. The other stays in the sulfate
fragment, drawn as methyl hydrogen sulfate for atom accounting. Finding
the requested route does not establish which product predominates.

**Which halogen stays in a quinazoline?** In **Reactions → Named
template → Coupling**, try `alkoxybenzene ring bromination with molecular
bromine` with `CCOc1ccc(C=O)c(F)c1` and `BrBr`. Two positions next to
the ethoxy group are open. The toolkit shows both possibilities without
choosing a major product. `Br` in the coproduct list means HBr here.

Select `2-aminoquinazoline from ortho-fluorobenzaldehyde and guanidine`
with `CCOc1cc(F)c(C=O)cc1Br` and `N=C(N)N`. The fluorine next to the
aldehyde leaves, and the bromine stays on the ring. Guanidine supplies
both new ring nitrogens, carbon 2 and the amino group. The aldehyde carbon
becomes carbon 4. `F` and `O` represent HF and water before neutralization.

In **Retro → Compare routes**, use three steps, one forward level,
competition review and full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCOc1cc2nc(NC(=O)CC)ncc2cc1Br",
    ["CCOc1ccc(C=O)c(F)c1", "BrBr", "N=C(N)N", "CCC(=O)OC(=O)CC"],
    max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
print(route["competition"]["alternative_sets"])
```

The last step transfers one propionyl group from the anhydride to
the amino group. The other half leaves as propionic acid.

**Which end of a fused ring becomes a ketone?** Look for `CH2` groups
directly attached to the benzene ring. They are called benzylic. In
**Reactions → Named template → Single reaction**, select `aerobic
benzylic methylene oxidation in a fused ring`. Try `c1ccc2c(c1)CCCC2`
first. Both ends give the same ketone by symmetry. Now try
`CC(=O)Nc1ccc2c(c1)CCCC2`. The substituent makes the two ends
different, so the picker shows two possible ketones.

In **Retro → Compare routes**, use two steps, one forward level,
competition review and full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CC(=O)Nc1ccc2c(c1)C(=O)CCC2",
    ["Nc1ccc2c(c1)CCCC2", "CC(=O)OC(C)=O"],
    max_steps=2, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "other_products"]])
print(route["steps"].iloc[-1]["conditions"])
```

The amine first takes an acetyl group from acetic anhydride. The
oxidation then assumes oxygen and a cobalt(II)/NHPI catalyst system.
The carbon check covers the listed starting structures. It does not
check whether you have the catalyst or guarantee that oxidation stops
at one site. Neither ketone is ranked as the major product.

To compare a mixed anhydride, use **Coupling → amine acylation with
an anhydride** with `Nc1ccccc1` and `CC(=O)OC(=O)CC`. Either acyl
group can transfer. The other one leaves as a carboxylic acid.

**Can hydroxylamine react in two places?** In **Reactions → Named
template → Coupling**, enter `COC(=O)c1ccc(C#N)cc1` and `NO`
(hydroxylamine). Compare `hydroxylamine addition to a cyanobenzoic acid
or ester` with `hydroxamate formation from a cyanobenzoate`. Addition
at the nitrile keeps the ester. Attack at the ester releases methanol
and leaves the nitrile. These are alternatives, not two products you
should combine.

In **Retro → Compare routes**, try two steps, one forward level,
competition review and full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "COC(=O)c1ccc(-c2noc(C)n2)cc1",
    ["COC(=O)c1ccc(C#N)cc1", "NO", "CC(=O)OC(C)=O"],
    max_steps=2, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
print(route["competition"]["condition_alternatives"])
```

The nitrile carbon becomes ring carbon 3. One half of acetic anhydride
supplies ring carbon 5 and its methyl group. The other half leaves as
acetic acid. The ring oxygen comes from hydroxylamine.

For the four `1,2,4-oxadiazole from …` anhydride templates, compare
`CCC(N)=NO` (amidoxime) with `CCC(=N)NO` (N-hydroxyamidine tautomer).
The hydrogen and double bond move, but the two drawings lead to the
same ring. Try acetic anhydride `CC(=O)OC(C)=O` and then propionic
anhydride `CCC(=O)OC(=O)CC`. The latter gives an ethyl group at C5.

**Which carbons survive pyrazole formation?** In **Retro → Compare
routes**, use four steps, one forward level, competition review and full
carbon tracing. Try this example:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "O=Cc1cc(-c2ccccc2)n[nH]1", ["CC(=O)c1ccccc1", "CCOC(=O)C(=O)OCC", "NN"],
    max_steps=4, max_nodes=30, forward_depth=1, first_match=True,
    carbon_stock=True, review_competition=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
print(route["competition"][["alternative_sets", "condition_alternatives"]])
```

1. In **Reactions → Named template → Coupling**, try `aryl methyl ketone
   acylation with diethyl oxalate` on the first two inputs. Ethanol
   leaves. For the dimethyl oxalate template, use `COC(=O)C(=O)OC`
   instead. Methanol leaves.
2. Use `pyrazole carboxylate from a 2,4-dioxoester` with
   `CCOC(=O)C(=O)CC(=O)c1ccccc1` and `NN` (hydrazine). Two water
   molecules leave. The two ring drawings put the N–H on different
   nitrogens. These are tautomers. Try `2,4-dioxoester hydrazinolysis`
   with the same inputs to see a competing reaction at the ester.
3. The planner reduces the ester to an alcohol and then oxidizes it to
   an aldehyde. The free N–H consumes hydride, so the route assumes
   enough reductant and an aqueous workup. One oxalate carbon is in the
   ring and the other is the aldehyde carbon. Neither ethyl group remains.

**Where do the atoms in an aminopyrimidine come from?** In **Retro →
Compare routes**, try a two-step search with full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "Nc1nc(-c2ccccc2)ccn1", ["CC(=O)c1ccccc1", "COC(OC)N(C)C", "N=C(N)N"],
    max_steps=2, max_nodes=30, first_match=True, carbon_stock=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

1. In **Reactions → Named template → Coupling**, choose `aryl methyl
   ketone condensation with DMF-DMA`. Enter the first two stock structures
   above. DMF-DMA supplies one carbon to the chain. Two methanol molecules
   leave. Compare the E and Z drawings of the intermediate (an enaminone).
2. Choose `enaminone cyclization with guanidine`. Use either intermediate
   and `N=C(N)N`. Both drawings lead to the same ring. Guanidine supplies
   the carbon between the two ring nitrogens and all three nitrogen atoms.
   Dimethylamine and water leave.

**Which partner supplies the urea carbon?** Try `aryl amine addition to
alkyl isocyanate` on `Nc1ccccc1` and `CCN=[13C]=O`. The labelled carbon
stays between the two nitrogens. For a two-step example, use **Retro**
with `CCNC(=O)Nc1ccc(C(N)=O)cc1` from `COC(=O)c1ccc(N)cc1; CCN=C=O; N`.
Form the urea under dry conditions before adding ammonia to convert the
ester to an amide. This assumes the urea survives that second step.

**Which sulfur reagent do I need?** In **Reactions → Named template →
Coupling**, try `aryl bromide methylthiolation with dimethyl disulfide`
on `Brc1ccc(OC)cc1` and `CSSC`. One methyl group and its sulfur replace
bromine. The other arm is shown as `CSO` for atom accounting, not as an
isolated product. `KOH` supplies the potassium and hydroxide. Switch to
the iodide template with `Ic1ccc(OC)cc1` to compare the salt coproduct.

For an aldehyde, try **Retro → Compare routes** with three steps,
protection enabled and full carbon tracing:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CSc1ccc(C=O)cc1", ["Brc1ccc(C=O)cc1", "CSSC"],
    max_steps=3, max_nodes=30, first_match=True, carbon_stock=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

The planner protects the aldehyde as an acetal before the hot, basic
copper reaction and restores it afterward. Only the methyl carbon of
one disulfide arm enters the target. The route assumes compatible
protection and workup conditions.

For a different reaction, choose `aromatic aldehyde condensation with
FAMSO` on `O=Cc1ccccc1` and `CSCS(C)=O`. This time the carbon between
the sulfur atoms forms a double bond to the aldehyde carbon. Both sulfur
atoms stay in the product. Compare the two unranked E/Z drawings. Water
forms alongside each product.

**Where does the new carbon come from?** In **Retro → Compare routes**,
enter `NCc1ccccc1CO` and stock `OCc1ccccc1; CN(C)C=O; CON`. Set **Total
steps** to 3 and **Forward levels** to 1. Enable **Only from stock**,
**Trace all target carbon to stock** and **Stop at first exact stock match**.

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "NCc1ccccc1CO", ["OCc1ccccc1", "CN(C)C=O", "CON"],
    max_steps=3, forward_depth=1, stock_only=True, carbon_stock=True,
    first_match=True, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
print(route["steps"].iloc[-1]["route_origins"])
```

The planner first assumes that the alcohol is converted to an alkoxide
and that a strong base removes the neighboring ring hydrogen. DMF then
supplies the aldehyde carbon. The open aldehyde can also form a cyclic
hemiacetal. Methoxyamine (`CON`) supplies nitrogen through an oxime ether.
After reduction and aqueous workup its methyl group leaves in methanol.
Try `O=CN1CCCCC1` instead of DMF and `CCON` instead of `CON`. Look for
piperidine and ethanol among the coproducts. Neither oxime geometry is
ranked. These are conditional net reactions.

In **Reactions → Named template → Coupling**, try these other transfers:

- `N-alkylimidazole C2 formylation with DMF`: use `Cn1cncc1` and
  `CN(C)[13CH]=O`. The carbon-13 label is in the aldehyde attached to
  the ring carbon between the two nitrogens. This assumes prior metalation.
- `N-alkylindole C3 trifluoroacetylation with trifluoroacetic anhydride`:
  use `Cn1ccc2ccccc21` and `O=C(OC(=O)C(F)(F)F)C(F)(F)F`. Transfer the ketone
  to **Single reaction → base hydrolysis of an aryl trifluoromethyl ketone**.
  After acidification, the carbonyl carbon remains in the acid and the
  trifluoromethyl carbon leaves in fluoroform.
- `Corey-Chaykovsky epoxidation with dimethylsulfonium methylide`:
  use `CC=O` and `[13CH2-][S+](C)C`. The labeled methylene enters the
  epoxide. The sulfoxonium version needs `[13CH2-][S+](C)(C)=O` instead.
  A solvent such as THF cannot replace the donor. For `terminal epoxide
  opening by pyrrole or azole (drawn NH)`, try `CC1CO1` and `Cc1cc[nH]n1`.
  Compare the adjacent N entry. Attack at the terminal carbon keeps
  the other carbon bonded to oxygen.

**Which nitrogen reacts?** In **Retro → Compare routes**, enable **Only
from stock** and **Review competing products**. Ask for `CCn1cc(C#N)c(N)n1` from
`Nc1c(C#N)c[nH]n1` and `CCBr`. The pyrazole has two ring nitrogens and an
amino group outside the ring. Find the requested product and compare
the other two possibilities:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCn1cc(C#N)c(N)n1", ["Nc1c(C#N)c[nH]n1", "CCBr"], max_steps=1,
    stock_only=True, carbon_stock=True, review_competition=True,
    first_match=True, show=False,
)
step = route["steps"].iloc[0]
print(step["product"], step["other_products"], step["selectivity"])
```

The adjacent nitrile withdraws electron density and may reduce amino
attack. Without a conjugated electron-withdrawing group, the planner
requires an amine mask for this ring substitution. An unranked answer
means the model does not choose a major site.
Each tuple in `other_products` is a separate possibility. `Br` in a
ring substitution tuple represents the acid trapped by the base.

**Two more comparisons in Coupling:**

- Try `benzimidazolinone N-arylation with activated chloroazine` on
  `Clc1ccncc1` and `Cn1c(=O)[nH]c2ccccc21`. Repeat with the O-arylation
  entry. Nitrogen attack keeps the carbonyl; oxygen attack changes it
  into an ether linkage. The fluoroazine entries use `Fc1ccncc1`.
- Choose `double Friedel-Crafts annulation with a 1,3-dichloride` on
  `c1ccccc1` and `CC(C)(Cl)CC(C)(C)Cl`. The new ring has five atoms.
  Change to the 1,4-dichloride entry and `CC(C)(Cl)CCC(C)(C)Cl` to
  make a six-membered ring. Elimination and rearrangement can compete.

**What if a reaction has no reverse rule?** In **Retro → Compare routes**,
try `CCNC(C)=CC(C)=O` with `CC(=O)CC(C)=O; CCN`. Choose **Search order →
bidirectional**, one step and **Trace all target carbon to stock**. The
planner checks whether the pieces on opposite sides of a target bond
match available reactants. Here the two carbons of ethylamine join the
five-carbon diketone through nitrogen.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("CCNC(C)=CC(C)=O", ["CC(=O)CC(C)=O", "CCN"],
    search="bidirectional", max_steps=1, max_nodes=30, carbon_stock=True,
    review_competition=True, show=False)
print(r["steps"][["reaction", "input_portions", "traced_portions"]])
print(r["steps"].iloc[0].mapped_edits)
```

This experimental search requires exact stereo and one stock entry per
structural portion. Repeat identical inputs in the list. `input_portions`
uses zero-based stock positions, with `None` for a prepared molecule.
`traced_portions` pairs each traced product carbon with its stock position
and atom index. Turn on full tracing to reject untraced target carbons.
The stock-side search and reverse search share the node limit. A local
graph model helps order cuts; the actual forward reaction has to work.

In `mapped_edits`, `product_sites` uses zero-based product indices.
`bonds` lists the two atom map numbers, old order and new order; zero
means absent. Maps count from **one** across the step inputs in order.
`charge_h` records changes in charge and hydrogen count. `omitted` means
absent from this main product, not destroyed. An incomplete atom map
leaves the edit report empty. These net changes are not a mechanism.

**Try a salt.** Enter `CCOCCC` from `CC[O-].[Na+]; CCCBr`. Keep
the sodium ion in the same stock entry as ethoxide. Check the ether,
the expelled bromide and the sodium ion. Propene is a possible competing
elimination product, not another product formed alongside the ether.
The same search accepts simple primary alkoxides or acetylides with
Na/K and accessible primary or methyl halides and sulfonates.

**Why repeat a stock entry?** Compare these two searches:

```python
import organic_chemistry_toolkit as octk

for copies in (1, 2):
    r = octk.plan_retrosynthesis("CCC(O)(CC)CCC",
        ["CCCC(=O)O", "CO"] + ["CCBr"] * copies, search="bidirectional",
        max_steps=4, max_nodes=30, first_match=True, carbon_stock=True, show=False)
    print(copies, r["found"], r["limited"])
    if r["found"]:
        print(r["steps"][["reaction", "portion_batches"]])
```

Prepare the ester and the Grignard reagent separately. The first ethyl
group replaces methoxy; the second adds to the resulting ketone before
workup. `portion_batches` records both ethyl bromide entries in one
preparation. `input_portions` and `traced_portions` describe its first
portion; the final alcohol traces the two ethyl groups separately.
Freeform expands repeated preparations into separate editable arrows.
After editing the scheme, rerun the planner to check quantities again.

**Join two prepared fragments.** Try `CCN1CCC(CC)CC1` from
`OC(C)C1CCNCC1; CCO` with four operations. One branch dehydrates the
amino alcohol; the other converts ethanol to a leaving-group partner.
Inspect the two parents of the amine alkylation. Hydrogenation then
removes the remaining alkene. Check the notes about protonation during
dehydration, possible further alkylation and nitrogen binding the catalyst.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("CCN1CCC(CC)CC1", ["OC(C)C1CCNCC1", "CCO"],
    search="bidirectional", max_steps=4, max_nodes=30, first_match=True,
    carbon_stock=True, review_competition=True, show=False)
print(r["steps"][["reaction", "depends_on", "cautions"]])
```

**Which bond should I disconnect?** Try **Search order → hybrid** in
the same panel. This experimental option uses a small graph model trained
on patent reactions. It looks at the product to prioritize bonds that
chemists formed or changed in similar molecules. A proposal still has
to pass the toolkit's forward checks.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCOC(C)=O", ["CCBr", "CC#N"], search="hybrid",
    max_steps=3, max_nodes=50, carbon_stock=True, show=False,
)
print(plan["status"])
if plan["found"]:
    print(plan["steps"][["reaction", "forward_product", "product_bond_edits"]])
```

`product_bond_edits` lists zero-based pairs of atoms in `forward_product`
whose mapped bond was formed or changed order. A removed group can leave
no such pair. The scores order proposals, not yields or product preferences.
Guided search remains the default. See the
[Phase 3 evaluation](benchmarks/v1120/disconnect/README.md).

**Can I tell where a new carbon came from?** In **Retro → Compare routes**,
set four steps, 30 nodes and one forward level. Turn on **Stop at first
exact stock match**. Try this example first without requiring full carbon
tracing:

```python
import organic_chemistry_toolkit as octk

stock = ["c1ccc2[nH]ccc2c1", "CCCBr", "NN", "O=C(OC(=O)C(F)(F)F)C(F)(F)F"]
route = octk.plan_retrosynthesis(
    "CCCn1cc(C(=O)NN)c2ccccc21", stock, max_steps=4, max_nodes=30,
    forward_depth=1, first_match=True, carbon_stock=False, show=False,
)
print(route["routes"][["stock_carbons", "outside_stock"]])
print(route["steps"][["reaction", "product", "coproducts"]])
```

The planner recognizes that part of the anhydride can attach to an
indole prepared from the other ingredients. Hydrolysis then removes the
trifluoromethyl group. The carbonyl carbon stays in the final product.
Look for **12 stock carbons and zero outside stock**.

Remove the last ingredient and try again. A structural match can still
use a named reagent that supplies an extra carbon. Set `carbon_stock=True`
to require every target carbon to come from the listed structures.
Search order alone does not guarantee that.

**Why try a temporary group?** In **Retro → Compare routes**, a stock
molecule can help even when none of its carbons appear in the target.
Try the example below with **Total steps** set to 4 and **Forward levels**
to 1. The planner can recognize a stock partner attached through nitrogen,
oxygen or sulfur and check whether the remaining carbon skeleton can be
prepared from inventory.

```python
import organic_chemistry_toolkit as octk

stock = ["Cc1ccccn1", "O=C1NC(=O)c2ccccc21", "O=Cc1cccc(F)c1"]
for mode in ("guided", "hybrid"):
    route = octk.plan_retrosynthesis(
        "NC(Cc1ccccn1)c1cccc(F)c1", stock, search=mode,
        max_steps=4, max_nodes=30, forward_depth=1, first_match=True,
        carbon_stock=True, review_competition=True, show=False,
    )
    print(mode, route["expanded"], route["steps"]["reaction"].tolist())
    print(route["steps"].iloc[-1]["route_origins"])
```

The first step makes an alcohol. Phthalimide then supplies nitrogen.
The last step releases the amine, leaving the phthalimide carbons out
of the target. The target leaves stereochemistry unspecified. The first
verified route need not be the shortest possible route.

**From a route to a predicted spectrum.** In the
[N-benzylpyrrole example](benchmarks/v1120/benzyl417/route_spectrum.py),
hybrid search finds the bond between pyrrole nitrogen and the benzyl
carbon. The planner checks the forward product and traces all 11 carbons
to pyrrole and benzyl bromide. The example sends that checked structure
to `predict_h_nmr` for a CDCl₃ prediction. Pass `--shift-model` with a
local V2 JSON to use fitted shifts. The default rules group this CH₂
with ordinary benzylic protons and can miss the extra effect of nitrogen.
A predicted spectrum alone cannot establish which product formed.

The planner also accepts primary benzyl chloride or iodide and indole
donors. It assumes prior deprotonation with sodium hydride. The neutral
HX in the two-input template balances atoms; with NaH the coproducts
are hydrogen gas and sodium halide. Carbon alkylation may compete.

**Need just one route?** Under **Search limits & strategy**, check
**Stop at first exact stock match**. This works with any search order.
For example, compare the first route with the usual search:

```python
import organic_chemistry_toolkit as octk

for quick in (False, True):
    r = octk.plan_retrosynthesis(
        "CCC=O", ["CCCOC(C)=O"], first_match=quick, max_steps=3,
        max_nodes=30, carbon_stock=True, review_competition=True, show=False,
    )
    print(quick, r["status"], r["found"], r["expanded"])
```

`first_match=True` requires inventory and exact stereochemistry. Use
`carbon_stock=True` to require all target carbons to come from stock.
The first route may be longer or have more competition than a later one.
Use `top=1` instead to compare routes and display only the best ranked one.

**How can Retro change just one of two amines?** Try this example with
protection and carbon tracing enabled. Cbz and Boc temporarily block
different nitrogens. Hydrogenolysis removes Cbz first. The exposed ring
nitrogen reacts with formaldehyde, then acid removes Boc. A basic workup
gives the neutral drawing. The methyl carbon comes from formaldehyde.

```python
import organic_chemistry_toolkit as octk

stock = ["O=C(OCc1ccccc1)N1CC[C@H](NC(=O)OC(C)(C)C)C1", "[13CH2]=O"]
plan = octk.plan_retrosynthesis(
    "[13CH3]N1CC[C@H](N)C1", stock, max_steps=3, max_nodes=40,
    forward_depth=1, top=1, stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "product", "route_origins"]])
```

**Where does a nitrile carbon come from?** In **Retro**, try target
`CCC[13C]#N` with stock `CCCCl` and `[13C-]#N` and require stock carbon.
The carbon-13 label marks the carbon supplied by cyanide. Change the donor
to `[13CH]#N` (neutral HCN) and allow two steps. The first step now
accounts for loss of a proton. A one-step search cannot skip it.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCC[13C]#N", ["CCCCl", "[13CH]#N"], max_steps=2,
    stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "inputs", "route_origins"]])
```

In **Reactions → Named template → Coupling**, select **alkyl halide
cyanation with cyanide ion** for `CCCCl` or **aryl halide cyanation with
cyanide ion** for `Brc1ccccc1`. Enter `[C-]#N` as the second reactant.
The model also accepts `[Na+].[C-]#N` or `[K+].[C-]#N` and records the
actual salt. The alkyl case models backside substitution. The aryl case
assumes metal-mediated coupling. **HCN deprotonation** is a separate
**Single reaction**. These net models omit spectator ions and do not
establish operating conditions or selectivity.

The [Chemistry Steps report](benchmarks/chemistry_steps/README.md) separates exact matches from
candidate products that specify more stereochemistry than the question.

**Updated in 1.7.1:** [Try the NMR and reaction examples](#worked-examples-for-171),
[save a drawing project](#dashboard-tour) or inspect the
[experimental comparisons](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.7.1/benchmarks/v170/README.md).

**New in 1.6.0:** [Dashboard tour](#dashboard-tour), [autonomous synthesis examples](#autonomous-synthesis)
and [before/after benchmarks](benchmarks/phase5/README.md).

## Install from PyPI

Use Python 3.11 or later on Windows, macOS or Linux. **Starting without
Jupyter?** Run both commands in a terminal in your Python environment:

```sh
python -m pip install "organic-chemistry-toolkit[dashboard]" "jupyterlab>=4,<5"
python -m jupyterlab
```

In the browser, choose **Notebook → Python 3**. Run this cell with **Shift+Enter**:

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

**Already have Jupyter?** To upgrade in its environment, run in a terminal:

```sh
python -m pip install --upgrade "organic-chemistry-toolkit[dashboard]"
```

In Jupyter, use `%pip install --upgrade "organic-chemistry-toolkit[dashboard]"`
in a cell. Restart the kernel after installation or updates.
Use `[all]` for the dashboard and PySCF, `[quantum]` for PySCF and 3D visualization,
or omit the brackets for core tools. PySCF requires a compatible platform build.

**Android:** [Install with Termux and Ubuntu](#android-with-termux-and-ubuntu)
and open JupyterLab in your phone's browser.

**Windows:** If importing `rdBase` fails with **“An Application Control
policy has blocked this file”**, see [Run JupyterLab in Ubuntu on Windows](#run-jupyterlab-in-ubuntu-on-windows).
Already installed it? [Restart JupyterLab](#restart-jupyterlab).

If Application Control blocks only `rdFMCS.pyd`, upgrade to 1.8.1
or later and restart the kernel. Only `common_structure` and
`structure_difference` need that extension. They remain unavailable while
it is blocked; the dashboard can start without it.

### Android with Termux and Ubuntu

This route targets **64-bit ARM Android**. It runs Ubuntu 24.04 inside
Termux without rooting the phone. Ubuntu provides the Linux environment
needed by RDKit. Install the Python packages **inside Ubuntu**, not in
the original Termux shell. Use Wi-Fi and allow several GB of free space.
These steps have not been tested on a physical Android device.

**1. In Termux.** Install [Termux from F-Droid](https://f-droid.org/packages/com.termux/).
Open it and run one line at a time. `uname -m` should print `aarch64`.

```sh
uname -m
pkg update
pkg upgrade
pkg install proot-distro
proot-distro install ubuntu:24.04
proot-distro login ubuntu
```

The version tag selects Ubuntu 24.04; its login name is `ubuntu`.
If the tag isn't recognized, update Termux packages and check the
[current PRoot-Distro instructions](https://github.com/termux/proot-distro).
If you already have Ubuntu, log in instead of installing it again.

**2. Inside Ubuntu.** The prompt normally ends in `#`. Run these commands
without `sudo`. `python3 --version` should show Python 3.12 on Ubuntu 24.04.

```bash
apt update
apt install -y python3 python3-venv ca-certificates libxrender1 libxext6
apt install -y libsm6 libgl1 libglib2.0-0t64 libgomp1 fonts-dejavu-core
python3 --version
python3 -m venv ~/chemistry
source ~/chemistry/bin/activate
python -m pip install --upgrade pip
python -m pip install "organic-chemistry-toolkit[dashboard]" "jupyterlab>=4,<5"
python -c "from rdkit import Chem; print(Chem.MolFromSmiles('CCO').GetNumAtoms())"
```

The last command should print `3`. If pip cannot find RDKit, check
`dpkg --print-architecture` (expected `arm64`) and `which python`
(expected a path ending in `/chemistry/bin/python`). Use the Ubuntu
home folder for the environment, not Android shared storage.

**3. Start JupyterLab in Ubuntu.** The default Ubuntu session uses a
simulated root account, so Jupyter needs `--allow-root`. Keep it local.

```bash
mkdir -p ~/notebooks
cd ~/notebooks
jupyter lab --allow-root --no-browser --ip=127.0.0.1
```

Leave Termux running. Copy the full `http://127.0.0.1:…/lab?token=…`
address into the **same phone's browser**, including the private token.
Try landscape and **Desktop site** for more drawing space. Choose
**Notebook → Python 3 (ipykernel)**, enter this cell and tap **Run** (▶):

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

**Draw with a finger or stylus.** In **Draw & name**, tap **Clear**, then
**Single**. Drag on the white canvas to draw a bond. Tap an end carbon to
extend the chain. Tap **O**, then the new end carbon, to make ethanol.
Choose **Use drawing → Name structure**. The expected name is **ethanol**.
Swipe the touch toolbar sideways for more tools. Use **+ / −** to zoom,
**Pan** to move the view and **Undo** to reverse an edit. Scroll the
notebook outside the white canvas.

Touch controls are included in **1.11.8**. After upgrading, restart the
kernel and run the dashboard cell again.

**4. Save and restart.** Save the notebook. To stop, return to Termux,
press **Ctrl+C** and confirm, then type `exit` to leave Ubuntu. Next time
start in Termux with the first line below; the rest run inside Ubuntu.

```bash
proot-distro login ubuntu
source ~/chemistry/bin/activate
cd ~/notebooks
jupyter lab --allow-root --no-browser --ip=127.0.0.1
```

Open the new token URL and rerun your notebook cells. If Android stops
the server when you switch apps, allow Termux to run in the background.
Download important notebooks from JupyterLab before clearing Termux data.

**5. Optional: add a Chemistry shortcut.** After stopping JupyterLab
and typing `exit` to return to **Termux** (not Ubuntu), paste this
whole block once. It creates a launcher named `chemistry`. If you
already use that name for another script, choose a different name.

```bash
mkdir -p ~/.shortcuts
chmod 700 ~/.shortcuts
cat > ~/.shortcuts/chemistry <<'EOF'
#!/data/data/com.termux/files/usr/bin/bash
exec proot-distro login ubuntu -- /bin/bash -c '
  cd ~/notebooks || exit 1
  source ~/chemistry/bin/activate || exit 1
  exec jupyter lab --allow-root --no-browser --ip=127.0.0.1
'
EOF
chmod 700 ~/.shortcuts/chemistry
ln -s ~/.shortcuts/chemistry "$PREFIX/bin/chemistry"
```

Now type `chemistry` in Termux instead of repeating step 4. For a
home-screen button, install [Termux:Widget from F-Droid](https://f-droid.org/packages/com.termux.widget/)
from the **same source** as Termux. Open it once. Long-press an empty
area of your Android home screen, choose **Widgets → Termux:Widget**
and add the widget. Refresh its list if needed and tap **chemistry**.
This opens the server in Termux. Open the new token URL in your browser;
don't save an old token in a shortcut. If the server is already running,
just reopen its browser tab.

### Run JupyterLab in Ubuntu on Windows

Windows Smart App Control can block `rdBase.pyd` or an `RDKitRDBoost` DLL
even after pip reports a successful installation. RDKit needs these files
to start. On Windows 11, [Windows Subsystem for Linux (WSL)](https://learn.microsoft.com/windows/wsl/install)
lets you run the Linux version locally while keeping Smart App Control on.
You'll use your usual Windows browser.

**1. In PowerShell (Run as administrator)**, install Ubuntu once:

```powershell
wsl --install -d Ubuntu
```

Restart Windows if prompted, then open **Ubuntu** from Start. Create a Linux
username and password. **Nothing appears as you type a password**, not even
asterisks. Press Enter, type it again and press Enter. Use this password
when `sudo` asks for it.

**2. In Ubuntu**, run these commands one line at a time. Check that Python
is 3.11 or newer. This creates a Linux environment separate from Windows Python.

```bash
python3 --version
sudo apt update
sudo apt install -y python3-venv
python3 -m venv ~/chemistry
source ~/chemistry/bin/activate
python -m pip install "organic-chemistry-toolkit[dashboard]" jupyterlab
python -c "from rdkit import Chem; print(Chem.MolToSmiles(Chem.MolFromSmiles('CCO')))"
```

If the last line prints `CCO`, RDKit loaded. Start JupyterLab:

```bash
cd ~
jupyter lab --no-browser
```

**3. In your Windows browser**, paste the full `http://localhost:…/lab?token=…`
URL printed in Ubuntu. Keep the token private and the Ubuntu terminal open.
Choose **Python 3 (ipykernel)** under **Notebook**, then run this cell with
**Shift+Enter**:

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

### Restart JupyterLab

If you closed the terminal, stopped the server or restarted Windows, open
**Ubuntu** from Start (or run `wsl -d Ubuntu` in PowerShell). In Ubuntu:

```bash
cd ~
source ~/chemistry/bin/activate
jupyter lab --no-browser
```

Use the **new URL** printed in the terminal. Open your saved `.ipynb` file
and rerun its cells. You don't need to reinstall anything. If you only closed
the browser tab, run `jupyter server list` in a second Ubuntu terminal after
activating the environment to find the running server.

**Notebook missing?** Jupyter starts in the folder you launch it from.
`cd ~` opens your Linux home. If you previously saved a notebook in your
Windows user folder, replace `cd ~` with `cd "/mnt/c/Users/YourName"` using
your Windows folder name, or use JupyterLab's **Upload Files** button.
Save with **Ctrl+S** before stopping the server with **Ctrl+C** in Ubuntu.

### Draw & name shows a preview but no drawing canvas

The published **1.10.0** wheel expects a separate local Ketcher build.
If **Load into editor** is disabled and you see “build the local Ketcher
editor”, reinstalling the same wheel won't supply the missing files.
Version **1.11.8** bundles the editor and starts it when you
open **Draw & name**. Use the `[dashboard]` extra for `anywidget`.

To repair 1.10.0 with the [editor bundle from this checkout](src/organic_chemistry_toolkit/ketcher.zip),
copy `ketcher.zip` to the PC running Jupyter. Use **Upload Files** to place
it next to your notebook. Run this once in that notebook so the files go
into the correct home directory, including when the kernel runs in Ubuntu:

```python
from pathlib import Path
from zipfile import ZipFile

with ZipFile("ketcher.zip") as bundle:
    bundle.extractall(Path.home() / "ketcher-dev")
```

Restart the kernel, rerun the dashboard and click **Draw & name**. Draw a
structure and choose **Use drawing**. Check that **Active SMILES** changes.
For a source build, see [local editor instructions](tools/RETROSYNTHESIS.md#draw-a-target-locally).

## First use

```python
import organic_chemistry_toolkit as octk

print(octk.__version__)
print(octk.reaction_outcomes("CC=C", "alkene hydrogenation")["outcomes"])
print(octk.tool_index("nmr", examples=True))
```

In Jupyter, run `octk.dashboard("CHMC42")` as the last line of a cell.
Choose a topic, select a function and click **Run tool**. For the complete
catalogue, use `octk.dashboard("Index")`. The Index shows examples with bare
function names; prefix toolkit functions with `octk.` when using this import style.
SMILES work offline. PubChem names and CIDs require a connection.

Try `octk.course_checks()` for practice checks or open the
[starter notebook](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/examples/Toolkit_Starter.ipynb).

## Dashboard tour

**New in 1.8.0:** Restart the notebook kernel, open
`octk.dashboard("Spectroscopy")` and choose **Coupled CH₂ → Simulate fragment**.
Change **Field (MHz)** from 100 to 600 and rerun. A and B are two different
hydrogens on the same carbon. X is a proton on the neighboring carbon.
The three input positions stay fixed in ppm; coupling spacings in ppm
change with field. Use **Export HTML** to save the parameters and plot.
See the [experimental example and assumptions](benchmarks/v180/README.md).
To simulate a fitted system instead, enter a local GISSMO `spin_simulation.xml`
path. A single, unsplit 1–8 proton matrix replaces the A/B/X inputs.

**PubChem spectra** (online): enter `Ethanol` or its CID `702` and click **Fetch
and plot**. Select a different record and run again to compare solvents.
The plot uses the reported peak list. Heights are not proton counts;
positions without intensities use equal sticks. MS lists show only the
reported top peaks. See the source and conditions above the graph.
Check **Compare 1D NMR with prediction** for a mirror plot using the same CID.
The comparison uses individual lines; a multiplet can supply several lines.

**Overlay** (offline with SMILES): try `CCO`, **1H**, `1.17, 3.64` and
**Compare positions**. Estimates appear above the axis and observations below.
Set **Highlight row** to `1` and run again to see the corresponding atoms.
Change the tolerance to see which positions stay paired. Exchangeable protons
are shown but left unpaired. The mean distance covers paired positions only;
these provisional matches do not establish experimental assignments.
For optional environment estimates load a [local shift model](benchmarks/v180/README.md)
or leave the JSON field empty for the standard rules. A local model may show
two different positions for a CH₂ group. It cannot label which H is which.

Choose **IR** or **EI** and enter bands in cm⁻¹ or peaks in m/z. Alternatively
leave positions blank and enter a local plain JCAMP-DX file (IR `XYDATA`
or EI `PEAK TABLE`). Check identity, phase and ionization. IR uses a 5%
prominence threshold; EI shows possible nominal ions, not predicted abundance.
After **Reactions → Named template → Run template**, select a **Product or intermediate** and click
**Predict spectra** to open Overlay with that structure.

On panels with **Export HTML**, run the calculation first, then click the
button and open the file link. The report saves the result, including
tables and figures. Choose the route comparison or quiz question you want
before exporting: the report captures the current selection. Interactive
3D views require internet access for 3Dmol.js and a WebGL-capable browser.
For a PDF, open the downloaded report in a browser, click **Print / Save PDF**
and choose **Save as PDF**. Check the preview for wide tables. A PDF cannot
rotate a 3D model.

In **Draw & name**, choose **Use drawing** to update the active structure.
**Save structure** adds it to your library. Expand **Structure projects**,
add notes, then **Save project → Download project (.json)**. **Open file**
accepts that JSON or a single `.mol` drawing. Opening a project merges
the library and replaces your active molecule and notes. It does not store
exam answers, calculations or the editor layout.

### Worked examples for 1.7.1

Try ethanol (`CCO`) in **Spectra → Predict from structure**. Compare the
CH₂ quartet with the unsplit OH. Rapid exchange is the default;
if coupling is resolved, use **Tool index → predict_h_nmr**. Enter `CCO`
and `[(0,1,7),(1,2,5)]` in **couplings**, leaving **equal_j** off.
The two spacings in the CH₂ expansion now use your J values. The **¹³C NMR ·
drawing + shifts** option shows two carbon environments. Plotted positions
are estimates, not measured shifts.

**Aromatic example:** In **Spectra → Predict
from structure**, choose **¹H NMR · drawing + shifts** and enter
`c1ccc2c(c1)Oc1ccccc1O2`. The overview counts two sets of four hydrogens.
The trace below shows how coupling can change line spacing and intensity.
It treats the two rings independently at 400 MHz, with illustrative
ortho/meta/para couplings of 8, 2 and 0.5 Hz. This is a simulation, not an
experimental spectrum. Supplied couplings take priority over this model.

Supported benzene rings use rounded substituent corrections relative to
7.36 ppm, following the [additive approach discussed by UW–Madison](https://www2.chem.wisc.edu/deptfiles/OrgLab/handouts/Estimating%20the%201H%20shifts%20of%20aryl%20H-atoms.pdf).
An aryloxy group is approximated as alkoxy. The offline predictor also
distinguishes local groups such as amines, amides, alcohols, phenols,
ethers, esters and several kinds of methyl. Remaining sites, including
unsupported aromatic systems, use range midpoints.
When estimates coincide, check the contributions in the label and table:
overlap does not establish chemical equivalence.

```python
import organic_chemistry_toolkit as octk

for smiles in ("CCN", "Cc1ccc(N)cc1", "CC(=O)NC", "CCOC(C)=O"):
    print(octk.predict_h_nmr(smiles))
```

Compare the nitrogen-bound protons in the first three tables. An amide
typically appears farther downfield (higher ppm) than an alkyl amine.
`ppm` is an illustrative position, and `ppm_range` is a rough guide,
not a confidence interval. Solvent, concentration, temperature and
hydrogen bonding can move NH and OH signals or make them disappear
through exchange.

### How to choose an NMR solvent

In **Spectra → Predict from structure**, choose **¹H NMR · drawing +
shifts** and set **Prediction solvent** to the solvent used in your
experiment. Try phenol (`Oc1ccccc1`) in CDCl3 and DMSO-d6. DMSO can
accept a hydrogen bond from OH, often moving its peak downfield.

```python
import organic_chemistry_toolkit as octk

for medium in ("CDCl3", "DMSO-d6", "D2O"):
    print(octk.predict_h_nmr("Oc1ccccc1", solvent=medium))
```

The built-in CDCl3 and DMSO-d6 estimates cover selected NH and OH
groups. In D2O and CD3OD the plot omits signals flagged `exchange_risk`;
the table keeps their structural H counts and reference positions.
Exchange may be incomplete. Blank solvent means unspecified.

For more environments, enter an optional **Proton model JSON** path or
click **Load neighbor model** if your [local model](benchmarks/v1120/solvent_shifts.md)
is detected. This includes the NH/OH model plus corrections from nearby
atoms. In Python use `shift_model=path` with `predict_h_nmr`.
Check `method`: a named solvent indicates a correction for that group;
pooled values use related structures across conditions. `support` reports
training support, not confidence. `ppm_range` still describes the rule.
This view retains group centers and supplied couplings. Use **Overlay**
for optional estimates of separate CH₂ positions.

Run `python benchmarks/synthesis_nmr.py` to stress-test the plots with
generated synthesis intermediates, products and archived targets. The
audit checks atom counts, integration and label placement, and reports
unplaced nuclei separately. It does not score experimental accuracy.

```python
import organic_chemistry_toolkit as octk

# Illustrative slow exchange: CH₂ couples to CH₃ and OH.
print(octk.predict_h_nmr("CCO", couplings=[(0, 1, 7), (1, 2, 5)]))

# Introductory approximation: resolve only the two ortho proton pairs.
# The illustrative 8 Hz spacing gives two apparent aromatic doublets.
print(octk.predict_h_nmr("CC(C)c1ccc(OCC)cc1", couplings=[(4, 5, 8), (10, 11, 8)]))

# Change solvent to water to compare halohydrin and haloether formation.
flow = octk.generate_mechanism("CC=C", "Br2", solvent="MeOH", show=False)
print(flow["steps"][["path", "action", "arrow_guide"]])

route = octk.plan_retrosynthesis("CO[C@@H](C)[C@@H](C)Br", ["C/C=C/C"],
                                max_steps=1, stock_only=True, show=False)
print(route["steps"][["inputs", "reaction", "check"]])
```

In **Reactions**, set **Reagent** to `Br2`, **Substrate** to `CC=C` and
**Solvent** to `MeOH`. Compare the two favored mirror images with halide
capture. The numbered arrows move electron pairs together within each step.
In **Compare routes**, load **Recover alkene from a bromoether**. Try
changing the stock to `C/C=C\C`: opposite geometry gives different relative
stereochemistry. Methanol supplies one carbon, so tracing **all** target
carbon to alkene stock excludes this route.

In a Jupyter cell with the dashboard extra installed, run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

![Home screen in dark mode](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/dashboard-home.jpg)

**Menu** shows or hides navigation. It starts closed in narrow notebooks.
Type `ester` in **Find**, choose a match and press **Open**. **Index** still
has editable forms for all 189 functions. Use **Favorite** to pin the current
tool to Home. **Settings** switches between Light and Dark. Beginner mode
shows tips; Advanced opens **Search limits & strategy** in Retro. Both
modes use the same chemistry and scoring.

In **Quantum**, select **Hückel diagram** and click **Run**. The diagram
appears in the results and is included in **Export HTML**. Dashboard plots
do not require a `%matplotlib` command or a separate desktop window.

1. **Reactions:** Choose a reagent, click **Load example** and then
   **Predict reaction**. Select a product to inspect competing paths.
   **Show mechanisms** replays the supported paths; match path numbers
   to the product list. An unranked list does not imply an order of preference.
2. **Draw or recall:** In a structure field, open the picker. Use a saved
   structure or draw with [local Ketcher](tools/RETROSYNTHESIS.md#draw-a-target-locally)
   and click **Use drawing**. SMILES and offline name, formula and mass
   previews work without the editor. **Use as substrate** starts another
   reaction. **Save to library** keeps the selected product. The other
   buttons send it to **Workspace**, **3D** or the **Spectroscopy** candidate
   list. Check the formula and observed data before comparing a new candidate.
3. **Retro → Compare routes:** Choose **Share an intermediate**, load it and
   run the comparison. With **Draw routes** on, inspect the molecular tree.
   Choose a **Step** to check its conditions, carbon sources, bond changes
   and cautions. **Use structure** opens the selected drawing. For multiple
   solutions, enable **Compare two routes** and choose each route independently.
4. **Spectra → Compare unknowns:** Run the ester example. Choose an atom or
   assignment and compare supplied and estimated NMR peaks on the same scale.
   Predicted positions use estimated shifts. Select a **2D peak** for a
   correlation map. Clicks need `anywidget`; use the dropdowns for overlapping
   peaks or turn off **Enable plot and atom clicks** for static diagrams.
   In **Peak viewer**, zoom around a row. Purple steps sum entered H counts.
   J₁, J₂ and linewidth in Hz illustrate splitting, not fitted measurements.

**Saving between sessions:** By default, state lasts for one dashboard.
Enable **Settings → Remember on this computer** to save favorites, recent tools,
saved structures, settings and completed exam progress in
`~/.octk/dashboard.json` on the kernel computer. Active sessions and raw
answers are not restored. Turning it off deletes the profile file and keeps
your current session. Use one dashboard at a time for saved progress.

## Course hubs

Open one dashboard and switch courses with the
book buttons in **Menu**. Each topic has a principle, a worked example,
a review question and a link to that course's exam bank.

```python
import organic_chemistry_toolkit as octk
octk.dashboard("CHMB41")  # or "CHMB42" or "CHMC42"
```

| Course | Where to start |
| --- | --- |
| CHMB41 · 23 examples | Chapters 1–10 and final review. Try **9 · Substitution and elimination** and compare the SN2 and E2 candidates. |
| CHMB42 · 27 examples | Lectures 1–11 and midterm review. Try **Midterm review · Spectral unknowns → 2013 Q11**. Predict how many distinct ethyl groups the spectrum shows. |
| CHMC42 | Choose a course topic and function, or use **Practice → Quick quizzes → CHMC42** for a scored quiz. |

Open **CHMB41** or **CHMB42** and choose a **Lecture mechanism**. The
**Reaction** tab shows the starting material, reagents and product. Select
**Full mechanism** for the steps.
Choose **Animate electrons → Play transfer** or scrub the slider. Turn on
**Predict first** before advancing to hide the next answer. Tap the electron
source and destination, then **Check prediction**. Try **Ch. 7 · Dissolving-metal
reduction** to see fishhooks alternate with paired arrows. **Watch path video**
appears when the matching local movie is available. See the
[setup instructions](examples/animations/README.md).
Try **Ch. 6 · 1,2-Hydride shift** or
**L. 9 · Aldol condensation by E1cb**. Read the reagents above the straight
reaction arrow. **Gold** highlights the reaction site. In playback it follows
electron sources and destinations, including the moving H or methyl group in
a rearrangement. **Replay path** updates the product drawing. In illustrated
walkthroughs, follow the labels between structures. Scroll through the steps and final
state, or use **Next step** to inspect one transfer. The [course guide](COURSE_STUDIO.md)
explains the difference between arrow playback and illustrated walkthroughs.
Try the [paired mechanisms](COURSE_STUDIO.md#compare-two-mechanisms):
compare the two **1-Butene** examples in CHMB41 Chapter 6 or the two
**Propanal** examples in CHMB42 Lecture 9.

For **ortho, meta and para directing groups**, try **CHMB42 → Lecture
mechanism → L. 2 · Halogen exception · chlorobenzene**. Switch **Replay
path** to compare attack sites. The [Lecture 2 practice guide](COURSE_STUDIO.md#chmb42-lecture-2-ortho-meta-or-para)
also covers bulky groups and competing directors.

To compare with your slides, click **View lecture page → Choose PDF**.
Select your own PDF from any folder. The dashboard opens the cited page.
Course PDFs are optional and are not included in the package.

For the other CHMB41 and CHMB42 exercises, choose **Course topic → Example → Run tool**.
Open **Check your reasoning** for an explanation of the original example.
Change a field and rerun to compare, or click **Restore example**. Expand
**Python example** to copy the original call. These exercises work offline.

### Practice and timed exams

Run `octk.dashboard("Practice")` and open **Question library**. Filter the
152 questions by course, chapter or paper, topic and difficulty. Pick a
question or click **Random question** to favor unseen ones. The library
includes 40 exam reactions, 8 Clayden reactions, 68 Clayden concept exercises
and the 36 course questions also available in Exams.

1. Try **Clayden → Acidity → 8.5**. Read the drawings labelled A and B.
   Type your ranking using `>` with the strongest acid first and click
   **Check answer**. **Show solution** explains the reference and runs the
   calculation separately. Try `CC(=O)O; CCO` in **Try other structures**
   and click **Calculate**. Midpoint comparisons are estimates; use
   **Problems → Acidity** to check for overlapping ranges.
2. For **Fall 2016 2b**, enter both product SMILES separated by a semicolon.
   Order does not matter. Missing stereoisomers and incorrect configurations
   count as errors. **Run in Reactions** opens the editable live prediction.
3. The first scored answer counts once. Revealing a solution or running the
   reaction before checking makes that question unscored. Changing filters
   keeps your score until **Reset score** or a new dashboard. **Quick quizzes**
   opens the original quiz modes.

Run `octk.dashboard("Exams")` or click **Exams** beside the course buttons.
Choose CHMB41, CHMB42 or CHMC42, then filter by chapter and difficulty.
Each course has 12 original questions. **Start session** draws up to the
requested number without repeats.

- **Practice:** Try CHMC42 → chapter 28 → Intermediate. Fill in the missing
  intermediate. Use **Hint** if needed, then **Submit answer** for an explanation.
- **Structures:** Enter SMILES or click **Draw answer** in a kernel with the
  [local editor](tools/RETROSYNTHESIS.md#draw-a-target-locally). Click **Use drawing**
  before submitting. Equivalent SMILES are accepted; stereochemistry must match.
- **Timed exam:** Set minutes and submit each answer. Use **Question navigator**
  to jump between drafts and **Flag question** to keep the session open for review.
  Resubmit edits before finishing. **Focus mode** hides navigation. The clock
  continues across workspaces. Time expiry grades the set, including blanks.
- **Review:** Finish the session to update chapter scores. **Retry missed**
  starts untimed practice under the current filters. A correct retry removes the
  question from the retry list. **Review missed** shows solutions. Home counts
  distinct questions by latest result; cumulative topic scores count attempts.
  Matching connectivity with incorrect stereo earns feedback but no points.

## Compare carbon donors (1.5.0+)

In **Predict reaction**, select **Gilman** or **Grignard** first. This loads an
editable example. Set `substrate` to `CCC(=O)Cl` and `second` to the corresponding
partner below. Run each example to see why the products differ.

```python
import organic_chemistry_toolkit as octk

for reagent, partner in [("Gilman", "C[Cu-]C"), ("Grignard", "C[Mg]Br")]:
    result = octk.predict_reaction("CCC(=O)Cl", reagent, second=partner)
    print(reagent, result["candidates"][["products", "mechanism"]])
```

The cuprate gives a ketone. The Grignard profile assumes excess reagent:
the ketone reacts again, giving a tertiary alcohol after workup. Its `changes`
field includes the intermediate and two separate bond-change records.
With a nitrile, the ketone appears only during hydrolysis, after the reagent is quenched.

Try `Br2/hv` and `Cl2/hv` on `CC(C)C` to compare radical selectivity. The
model weighs the number of equivalent hydrogens against their reactivity.
These scores apply to simple alkanes and do not predict experimental yields.
See the [Chemistry Steps comparison](benchmarks/chemistry_steps/README.md).

## Choose a sugar in the dashboard

Open **Index → Function → carbohydrate**. Choose a **Sugar** such
as **Lactose** or **D-Ribose**, leave **ring** on **auto**, and click
**Run tool**. The menu offers only ring sizes available for that sugar.
Choose **Custom input** to paste an open-chain SMILES or use the drawing
workspace. The same lactose example in Python is `octk.carbohydrate("Lactose")`.

## Disaccharide projections

Open **Stereo → Stereo studio → Disaccharides**, choose a sugar and click
**Update stereo**. In **Haworth**, follow the blue oxygen between the
numbered rings. The arrow gives the linked carbons. A double arrow means
that both anomeric carbons are involved.

| Sugar | Residues | Linkage | Free reducing end |
|---|---|---|---|
| Sucrose | glucose and fructose | α(1↔2)β | None |
| Lactose | galactose and glucose | β(1→4) | Glucose C1 |
| Maltose | glucose and glucose | α(1→4) | Glucose C1 |
| Cellobiose | glucose and glucose | β(1→4) | Glucose C1 |
| Trehalose | glucose and glucose | α(1↔1)α | None |

Switch **Free C1** between alpha and beta for the three reducing sugars.
The linkage stays fixed. **Fischer** opens just the glucose reducing end;
its C4 oxygen remains bonded to the other ring. For sucrose and trehalose
neither ring can open without breaking the linkage, so the Fischer view
shows the **separate products after hydrolysis**. Choose **After hydrolysis**
for any of the five sugars to see both Fischer projections. For lactose
this gives D-galactose and D-glucose. In intact lactose the galactose C1
is bonded through oxygen to glucose C4, so the galactose ring stays closed.
Leave `ring="auto"`.

```python
import organic_chemistry_toolkit as octk

octk.haworth_projection("sucrose")
octk.compare_anomers("lactose")
octk.fischer_projection("lactose", hydrolyze=True)  # two separate Fischer projections
octk.fischer_projection("maltose")
octk.carbohydrate("cellobiose")
octk.carbohydrate("trehalose")
```

## Monosaccharide Fischer and Haworth projections

All 15 aldoses and eight 2-ketoses from three through six carbons
have named Fischer views. Choose D or L for any chiral sugar.
Dihydroxyacetone has no stereocenter, so enter it without a prefix.

| Sugars | Available Haworth rings |
|---|---|
| Glyceraldehyde, dihydroxyacetone, erythrulose | No five- or six-membered ring |
| Erythrose, threose, ribulose, xylulose | Furanose |
| Ribose, arabinose, xylose, lyxose | Furanose and pyranose |
| All eight aldohexoses and four ketohexoses | Furanose and pyranose |

For D-glucose or D-galactose select **View → Both rings** to compare
the C4 and C5 closures. In the five-membered ring the C5–C6 side chain
points up for D-glucose and down for D-galactose because they differ at
C4. The label at C5 gives its absolute configuration.

Open **Stereo → Stereo studio → Haworth and chair**. Choose **D-fructose**
under **Sugar** and switch **Anomer** between alpha and beta. Compare
the open chain, five-membered furanose and six-membered pyranose side by
side. Try either D or L fructose, allulose (also called psicose), sorbose
or tagatose. The letters in `LRR` mean left, right, right for the OH
groups at C3, C4 and C5 of D-fructose.

The ketone at **C2** becomes the anomeric carbon. The oxygen from C5
closes the five-membered ring; the oxygen from C6 closes the six-membered
ring. In these D-sugar drawings the alpha OH points down and the beta OH
points up. For L sugars those directions reverse. The C1 CH₂OH group
always points opposite the C2 OH.

```python
import organic_chemistry_toolkit as octk

octk.fischer_projection("dihydroxyacetone")
octk.fischer_projection("L-Erythrulose")
octk.compare_anomers("D-Ribulose")
octk.haworth_projection("D-Xylulose", "beta")
octk.haworth_projection("D-Ribose", ring="pyranose")
octk.haworth_projection("D-Galactose", ring="furanose")
octk.fischer_projection("D-Fructose")
octk.haworth_projection("D-Fructose", "beta")  # furanose by default
octk.compare_anomers("L-Tagatose", ring="pyranose")
octk.carbohydrate("D-Allulose", ring="furanose")  # Fischer and both anomers
octk.haworth_projection("OCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO", "alpha")
```

Use **Index → haworth_projection** for a single drawing. Enter a name or
fully specified open-chain aldose or 2-ketose SMILES. Choose the ring size
explicitly if needed. The default is a drawing convention, not a prediction
of which ring predominates in solution.

## Fischer projections beyond sugars

Open **Stereo → Analysis → Fischer projection**. Draw a molecule or paste
isomeric SMILES and click **Run**. The highlighted chain runs from top to
bottom. Horizontal bonds point toward you; vertical bonds point away.
For your own orientation, use **Molecules → Atom numbers**, then enter a
list of bonded indices in **Index → fischer_projection → backbone**.

```python
import organic_chemistry_toolkit as octk

octk.fischer_projection("D-Glucose")
alanine = octk.fischer_projection("N[C@@H](C)C(=O)O", backbone=[3, 1, 2])
print(alanine["rows"][0]["left"])  # NH2, with COOH above and CH3 below
octk.fischer_projection("CC(O)C(=O)O")  # no configuration supplied
```

Indices start at zero. A label such as `C[5]` identifies the attachment
atom in the companion drawing. Unspecified groups appear unordered. For
ring interiors, mixtures or an unsupported geometry, read the explanation
beside the structure. A single Fischer cross would be misleading there.

### Reading synthesis results

In **Synthesis → Compare reactions**, try `CC(O)CC` with the two default
reactions. Set **Product sets per reaction** to **4** and run again to see
the terminal alkene. The limit affects the illustrations, not the table.
`CC=CC` without E/Z is a replay representation of but-2-ene, not a third
geometric isomer.

```python
import organic_chemistry_toolkit as octk

table = octk.compare_reactions("CC(O)CC",
    ["secondary alcohol to ketone", "alcohol dehydration"], max_display=4)
print(table[["Reaction", "Products", "Preference"]])
```

**Plan a route** numbers the returned routes and their steps together.
The drawing follows route 1. `octk.synthesis_route_table(graph, path)`
instead shows every reaction option along a path. A budget warning means
more routes may exist.

**Compatibility & classification** checks listed restrictions separately
from matching sites. For example, ethanol has no secondary alcohol to
oxidize. An incomplete multistep report can be exported to review where
it stopped; the last molecule is not a successful final result.

In **Reactive sites & elimination**, alpha and beta are measured from a
carbonyl. For `CC(Br)CC`, choose **Elimination products** instead. The
substitution ranking alone does not decide E/Z.

## Synthesis Studio

Open **Synthesis → Workflow → Synthesis Studio**. Under **Example collection**
choose **General** (21 projects), **CHMB41** (12) or **CHMB42** (15), then choose a
**Studio example**. **Run example** loads and solves it in one click.
Use **Load example** to edit first, then **Run synthesis** to solve the
current project. Loading an example replaces the scheme; **Undo** restores it.

You can also start from a **CHMB41** or **CHMB42** course topic and click
**Open topic in Synthesis Studio**. See the [chapter and lecture projects with worked checks](COURSE_STUDIO.md).

Use [Reasoning](REASONING.md) to inspect charge and orbital evidence, explore
[electron movements](DISCOVERY.md) from a mixture, or compare energy data.
The predictor can now show [checked polar paths and 3D observations](REASONING.md#inside-a-reaction-prediction).
Try a [five-step dithiane route](ROUTE_BRIDGES.md) or explore the separate
[Suzuki ligand screen](EXPERIMENTAL_RANK.md) under Reasoning.
Try [Approach](APPROACH.md) for 3D access, [Stereo](STEREO_ANALYSIS.md)
for Newman projections and carbonyl faces, or [Elucidation](ELUCIDATION.md)
to generate structures from a formula. In **Retro → Compare routes**, choose **Route
priority** to compare step count, protection, traced stock carbon or the longest
chain of dependent steps (**convergent**). This
reorders the routes found within the search budget. For example:

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"],
                              stock_only=True, max_steps=2,
                              route_priority="stock carbon", show=False)
print(plan["routes"][["stock_carbons", "target_cuts", "mask_steps"]])
```

`target_cuts` links each known new carbon–carbon connection in the target
to the step that made it. Missing atom mappings are not evidence that a
bond was never formed. The two atom numbers refer to `plan["target"]`,
counting from zero.

| Try these examples | What to look for |
| --- | --- |
| Fill two gaps · Find the starting material · Formula clue | Missing reagents and structures, candidate starts and molecular formulas |
| Convergent ester · One alcohol, two products | Two routes joining or one intermediate feeding two arrows |
| Two reducing agents · Substitution or elimination | Different reagents giving the same product, or competing products from one reagent |
| SN2 inversion · Epoxide opening | Which centre changes configuration and which one retains it |
| Grignard addition · Nitrile chain extension | Carbon contributed by a partner or reagent |
| Hydroboration and oxidation · Protect a carbonyl | Alcohol placement and acetal formation |
| Beckmann rearrangement · Baeyer–Villiger migration | Ring expansion and alternative migrating groups |
| Advanced · E/Z fork | Alkylate twice and choose different reductions for the two hex-3-ene geometries |
| Advanced · Double Grignard | Protect an OH and follow both additions to an ester through the transient ketone |
| Advanced · Protect and extend | Mask a ketone, form an aryl Grignard, open an epoxide and unmask |
| Advanced · Masked aldehyde | Prepare the organometallic partner without consuming its aldehyde |
| Advanced · Build a biaryl | Prepare the boronate before Suzuki coupling |
| Advanced · Convergent ketone | Make the aldehyde and Grignard separately, join and oxidize in five arrows |

In **Advanced · Double Grignard**, click **Run example**. Select **A2**
under **Inspect** and click **Replay arrow**. Look for ester addition and
loss of methoxide. The ketone is transient. Replay **A3** to see the
second methyl addition and workup to a tertiary alcohol. Each arrow has
its own local numbering. Keep acid out until both additions are done.
The model assumes the TBS ether survives a brief mild workup.

All schemes open on the Freeform board, including older Linear projects.
Each M number identifies one shared structure. **Save project** includes
drag positions, conditions and clues.
From Draw, send a structure to **Synthesis · Studio node** to replace the
selected molecule. For reagent profiles, enter solvent and °C, then click
**Set arrow**. Fixed templates use their own conditions.

Choose **Convergent ester → Run example**, then **Apply scheme**.
The two branches make ethanol and acetic acid before
they join to make ethyl acetate. Drag molecules or change X and Y. Select a
node to enter SMILES or draw. Choose **New** or an existing arrow, set its
inputs, product and operation, then click **Set arrow**. Use `?` for a gap
or `formula:C2H6O` for an intermediate clue. For one unknown start, enter
candidate SMILES separated by semicolons in **Starts**.
Every branch must agree on the exact identity of a shared intermediate.
**Save project** gives a JSON download for **Open project**.

Select the product and click **Suggest routes to node** to search from the
starting nodes independently of the drawn arrows. Compare steps, competing
outcomes and cautions. **Open in Studio** replaces the scheme; **Undo**
restores it. In **Retro**, try **Diversify final cuts** to see different
last operations or precursor sets before repeats within the same stereo and
inventory tier. Compare protection on and off. **Make intermediate** requires
a structure made and consumed along the route; omit it from stock.

```python
import organic_chemistry_toolkit as octk

routes = octk.plan_retrosynthesis(
    "CCOC(C)=O", ["CCBr", "CC#N"], stock_only=True, via="CCO",
    final_reaction="esterification", diverse_cuts=True, show=False)
print(routes["steps"])
result = octk.solve_spectra("C3H8O", candidates=["CCCO", "CC(C)O"],
                            mass=60.057515, ir=[3350], ei_mz=[31])
print(result["leaders"])
```

### Related practice

- **Spectra → Compare unknowns**: try the EI alcohol example. Change 31 to
  45 and compare the tie. Enter nominal EI fragments without isotope or
  molecular peaks alongside NMR, DEPT, COSY, HSQC, HMBC, IR and neutral mass.
  Formal single cleavages only break ties. An unmatched peak is inconclusive.
- **Stereo → Stereo studio**: click **Update stereo** for anti butane,
  then change the angle to 60°. Rotate the alanine Fischer projection by
  180°. In Haworth and chair, switch beta D-glucose from 4C1 to 1C4:
  the C1 OH stays up but becomes axial. Sampled conformer energies are estimates.
- **Reactions → Mechanism editor**: for `CCBr` and `NaOH`, path 1, click
  atom 3 then 1, then bond 1–2 and atom 2. Alternatively type `3>1; 1-2>2`.
  **Check step**, then compare `CCO`. For [course practice](COURSE_STUDIO.md#practice-in-the-mechanism-editor),
  choose **CHMB41** or **CHMB42** under **Practice**. Use **Edit step**
  to save arrows on each intermediate and **Check mechanism** to grade
  the entire selected path. The editor checks indexed electron movements
  against that path, not every possible mechanism.
- **Exams → Adaptive tutor**: start a session, click **Hint** twice for
  progressively more help and retry a mistake. Only the first attempt counts.
  Missed cards come before unseen cards in the next session.

See the [blind assessment](benchmarks/v1120/holdout/README.md) for
product-set, preference and stereochemical results and unsupported cases.

### Editing a scheme in Studio

Choose **Fill two gaps → Load example**. The example starts
with bromoethane and ends with ethanal. Click **Run synthesis** to find
ethanol at M2 and PCC at A2. **Replay arrow** shows the matching electron
flow where available. **Apply scheme** copies only the gaps. Run again
after editing, then **Build route PDF** and follow the download link,
or use **Export HTML** for the selected route and visible replay.

- **New scheme** starts with M1. Type SMILES or click **Draw node**.
  Click **Add arrow** to extend the selected molecule. Enter an **Operation**
  and click **Set arrow**. For a second reactant, use **Add node**, enter
  its structure, then choose its M number under **Partner** on the arrow.
  **Insert arrow** inserts before the selected step. **Remove arrow** keeps
  both nodes; **Delete arrow** bypasses the output node.
- Use `?` for an unknown structure or reagent, `formula:C2H4O` for a
  molecular formula, and semicolons between **Choices** or candidate
  **Starts**. The search checks up to 500 predictions and shows up to ten
  paths. Inspect the other product sets: the first match need not be favored.

```python
import organic_chemistry_toolkit as octk
route = octk.solve_synthesis_puzzle(
    ["CCBr", "?", "CC=O"], ["NaOH", "?"], choices=["NaBH4", "PCC"])
print(route["answers"])
```

In **Generate mechanism**, try `Beckmann`, `Curtius` or `Baeyer-Villiger`.
The [worked checks](benchmarks/v1120/phase1011.md) distinguish a migrating
group's spatial retention from a change in its CIP label. For chair effects,
compare the two faces of `O=C1CCC(C(C)(C)C)CC1` with `NaBH4`.

In **Spectroscopy**, **Load path model** selects a separately fitted local
NMR file. See [training and held-out results](benchmarks/v1120/validation.md).
The standard rule estimates work without that file.

## Plan a synthesis from a target (1.4.0+)

### Edit a route and check its reagents

1. In **Retro → Compare routes**, load **Protect an aldehyde**. Open
   **Starting material & available reagents**. The selected profiles require
   a matching forward prediction at every step. Clear the selection to
   search all templates. Solvents and workup supplies are assumed.
2. Click **Compare routes**. Select **Step** and **Replay arrows**. Inspect
   both possible protection sites. A matched pathway does not establish
   selective isolation. A schematic guide alone is not an arrow replay.
3. Choose an intermediate or alternative in **Structure → Edit & replan**.
   Edit **Required start** or draw a replacement. Click **Compare routes**
   again to search from that structure plus your stock. This replaces the
   earlier plan; the new start is assumed available.
4. Use **Export HTML** to save the illustrated routes and current step,
   including its open replay. Use **Print / Save PDF** for a static copy.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CC(O)CCC=O", ["CC(=O)CCC=O"], required_start="CC(=O)CCC=O",
    reagents=["ethylene glycol/H+", "NaBH4", "H2O/H+"], stock_only=True,
)
print(plan["steps"][["reaction", "conditions", "forward_product"]])
```

In Python, include `required_start` in inventory. Use names from
`octk.reagent_reference()`. The open hydroxyaldehyde can also form a cyclic
hemiacetal. The route does not assign its equilibrium composition.

In **Reactions → Predict**, put the starting
SMILES in **Substrate**. Choose a reagent, and use **Partner** for a second
reacting molecule. Leave it blank for an intramolecular reaction. For example:

```python
import organic_chemistry_toolkit as octk

for reagent in ("I2/NaOH", "I2/NaOH then H3O+"):
    result = octk.predict_reaction("CC(=O)c1ccccc1", reagent)
    print(reagent, result["candidates"].products.tolist())

addition = octk.generate_mechanism("C=CC=C", "Diels-Alder", second="C/C=C/C", show=False)
print(addition["steps"][["path", "action", "independent_electrons"]])
closure = octk.predict_reaction("C=CCCCC=C", "Grubbs II", solvent="toluene")
print(closure["candidates"].products.tolist())
```

- Iodine in base gives benzoate and iodoform. Adding acid **after** cleavage
  gives benzoic acid. The prediction lists the acyl product and records
  iodoform in `changes["coproducts"]`. The named `haloform cleavage` template
  assumes acid workup and lists both organic fragments together.
- For **Diels-Alder**, supply the conjugated diene first and the alkene second.
  The diene must be able to bend into an s-cis arrangement. The two faces can
  give different products; the model does not assign a ratio.
- **Grubbs II** joins terminal alkenes to make five- to seven-membered rings.
  With four vinyl groups, compare partial and complete closure. Choose
  `Grubbs II double RCM` to request two rings. Each closure releases ethylene.
- **Zn** takes a simple aldehyde or ketone and an allylic bromide or iodide
  such as `C=CCBr`. **CrCl2/NiCl2** requires the vinyl halide and carbonyl in
  one molecule, such as `O=CCC/C=C\I`. These couplings assume later workup.
  The metal profiles above check net products without modeling a catalytic cycle.
- For **RLi** and **LiAlH4**, water or acid in the arrow display represents
  later workup. An ester takes two hydride transfers; the transient aldehyde
  is not the final alcohol. In retrosynthesis, a dehydration → hydration →
  dehydration sequence may reach a **minor** alkene. Use `avoid_minor=True`
  to exclude routes that rely on that outcome.
- **Alcohol to chloride** assumes `SOCl2/pyridine`. Chloride attacks from
  the back at a primary or secondary carbon. The reacting center inverts;
  the neighboring centers keep their spatial arrangement. Reassign R/S
  after the change. For HCl, choose the reagent profile instead.

For a major-product question, look at the **favored products**. Two paths
can give the same answer. Try `C1=CC=CCC1` with `HCl`: capture at either
end of the allylic cation gives the same connectivity. With `CCCBr` and
`NaCCH`, leaving Solvent blank assumes dry conditions. Backside attack
favors pent-1-yne; propene remains a possible minor product. Entering
heat can change that competition. For aromatic substitution, a site
between two substituents can be less accessible than an open directed site.

If the question asks for the **major alkene**, select **Major product
requested** in Predict. For `CC(C)C(C)(Br)CC` with `HOAc`, the heading
**Preferred within elimination only** compares alkenes. It does not tell
you whether elimination beats substitution.

In Named template, try `CC=O` with `Wittig ethylidenation`. E and Z are
two different products. **Replay only** means a drawing leaves geometry
open for matching a synthesis target. It is not a third product. In Python:

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes("CC=O", "Wittig ethylidenation")
print(result["product_outcomes"])  # E and Z
print(result["outcomes"])          # also includes the unspecified drawing
```

In **Reactions → Named template → Coupling**, try these two ring examples.
Use the first SMILES as the substrate and the second as the partner.

| Template | Substrate | Partner | What to look for |
|---|---|---|---|
| Hantzsch 2-aminothiazole formation | `CC(=O)CBr` | `NC(N)=S` | The carbon between the two nitrogens in thiourea becomes C2. The carbonyl carbon becomes C4 and the carbon that lost bromine becomes C5. |
| lactam N-alkylation | `O=C1CCCN1` | `CCBr` | The five-membered cyclic amide keeps its carbonyl. The ethyl group attaches to nitrogen. Competing sites remain possible. |

```python
import organic_chemistry_toolkit as octk

report = octk.reaction_outcomes(
    "CC(=O)CBr", "Hantzsch 2-aminothiazole formation", "NC(N)=S", explain=True,
)
print(report["outcomes"])
print(report["ranked_outcomes"][0]["why"]["changes"]["product_origins"])
print(octk.reaction_outcomes("O=C1CCCN1", "lactam N-alkylation", "CCBr")["outcomes"])
```

These are net transformations. The aminothiazole drawing assumes a basic
workup and omits water and hydrogen halide. In **Retro**, supply both
starting structures to check which carbon atoms each contributes.

For **Named template → Single reaction**, try closing a five-membered
ring or removing benzyl groups from nitrogen:

```python
import organic_chemistry_toolkit as octk

for substrate, reaction in [
    ("CC(=O)NNC(=O)CC", "1,3,4-oxadiazole cyclodehydration"),
    ("CCNCc1ccccc1", "N-benzyl amine deprotection"),
    ("CCN(Cc1ccccc1)Cc1ccccc1", "N,N-dibenzyl amine deprotection"),
]:
    print(octk.reaction_outcomes(substrate, reaction)["outcomes"])
```

The two carbonyl carbons and both nitrogens enter the oxadiazole ring.
Only one oxygen remains. Label one carbonyl oxygen `[18O]` to compare
both possible outcomes. The other two examples each give ethylamine.
The dibenzyl template models complete removal; it does not promise
selective removal of just one group. Check for other reducible groups.

**How does a five-membered ring form?** Under **Reactions → Named template
→ Coupling**, try `methyl ketone enolate acylation with an ester` on
`CC(=O)c1ccccc1` and `CCOC(C)=O`. The methyl carbon becomes the carbon
between the two carbonyl groups. Follow it into the pyrazole ring:

```python
import organic_chemistry_toolkit as octk

report = octk.reaction_outcomes(
    "CC(=O)CC(=O)c1ccccc1", "pyrazole formation from a 1,3-diketone", "NN"
)
print(report["outcomes"])
```

Both oxygens leave in water. The two N–H positions can represent
tautomers of the same compound. Compare `aminopyrazole formation from an
alkoxymethylenemalononitrile` with `COC=C(C#N)C#N` and `CNN`. Here the
N-methyl group fixes the nitrogen identity, so moving the amino group
relative to it gives a different regioisomer. No preference is assigned.

**Try two ways to build an isoindoline.** In **Coupling**, use
`isoindoline formation by double benzylic substitution` with
`BrCc1ccccc1CBr` and `CCN`. Check that the ethyl group stays on nitrogen.
For the N–H ring, compare this three-step sequence:

1. **Single reaction** → `phthalic anhydride cyclodehydration` on `O=C(O)c1ccccc1C(=O)O`.
2. **Coupling** → `phthalimide formation with formamide` using the anhydride and `NC=O`. Only the formamide nitrogen enters the ring.
3. **Single reaction** → `phthalimide reduction to isoindoline` on `O=C1NC(=O)c2ccccc21`. Both carbonyl carbons become CH₂ groups.

**Where does the bromine go?** In **Reactions → Named template → Coupling**,
try the same two inputs under two different sets of conditions:

```python
import organic_chemistry_toolkit as octk

for reaction in ("thiophene ring bromination with NBS",
                 "benzylic methyl bromination with NBS"):
    result = octk.reaction_outcomes("Cc1cccs1", reaction, "O=C1CCC(=O)N1Br")
    print(reaction, result["outcomes"])
```

The electrophilic model gives three possible ring sites. The radical model
replaces a hydrogen on the methyl group. Each tuple includes succinimide.
The three ring candidates do not imply equal amounts or one preferred site.

| Try in **Coupling** | Starting material + second reactant | What to follow |
| --- | --- | --- |
| `hydroxypyrimidine formation with an amidine` | `NC=N` + `COC(=O)CC(C)=O` | The amidine supplies both ring nitrogens. Use the hydroxy drawing for the next step. |
| `4-hydroxypyrimidine C5 iodination with iodine` | `Cc1cc(O)ncn1` + `II` | Find iodine on the carbon next to the OH-bearing carbon. |
| `Hantzsch thiazole formation with a thioamide` | `CC(=O)CBr` + `CCC(N)=S` | The ethyl group stays on the thioamide carbon, now C2. |
| `primary alcohol chlorination with thionyl chloride` | `CC[18OH]` + `O=S(Cl)Cl` | Find the oxygen label in sulfur dioxide. |
| `alkanethiol alkylation with a primary halide` | `[13CH3]S` + `CCCl` | The labelled methyl group stays attached to sulfur. |
| `amine acylation with an anhydride` | `CCN` + `CC(=O)OC(=O)CC` | Each possible amide comes with its own acid coproduct. |

In **Single reaction**, try `thiophene annulation of an arylthio ketone`
on `CC(=O)CSc1ccccc1`. A new carbon–carbon bond closes a five-membered
ring and the ketone oxygen leaves in water. These examples show net changes.

**Which nitrogen ends up in the ring?** In **Reactions → Named template →
Coupling**, try `oxidative aminobenzothiazole formation with thiocyanate`.
Use `Cc1ccc([15NH2])cc1` and `N#C[S-]`. The labelled aniline nitrogen
becomes part of the new ring. Repeat with the label on the thiocyanate:

```python
import organic_chemistry_toolkit as octk

reaction = "oxidative aminobenzothiazole formation with thiocyanate"
print(octk.reaction_outcomes("Cc1ccc(N)cc1", reaction, "[15N]#C[S-]")["outcomes"])
```

Now the labelled nitrogen is in the amino group **outside** the ring.
The position opposite the amino group must be occupied in this model.
If starting from `N#CS`, first run `thiocyanic acid deprotonation` under
**Single reaction**. The planner needs room for both steps.

**Try a sulfur-containing ring without nitrogen.** Under **Coupling**,
use `arenethiol alkylation with a primary halide` on `Sc1ccccc1` and
`COC(CBr)OC`. Send the organic product to **Single reaction** →
`benzothiophene cyclization of an arylthio acetal`. Both acetal backbone
carbons enter the ring; the two methoxy groups leave as methanol.

```python
plan = octk.plan_retrosynthesis(
    "c1ccc2sccc2c1", ["Sc1ccccc1", "COC(CBr)OC"],
    max_steps=2, forward_depth=2, stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "product", "coproducts"]])
```

Here `forward_depth=2` lets the planner build the acetal and then close
the ring. The default of one can miss this route. For a methyl-substituted
arene, compare `benzylic methyl bromination with NBS` on `Cc1ccccc1` and
`O=C1CCC(=O)N1Br` under radical conditions with electrophilic ring
bromination. These are different reaction sites.

**Follow a protecting group or a transferred group.** Try these editable
examples in **Coupling**:

| Reaction | Inputs | What to check |
| --- | --- | --- |
| `2,5-dimethylpyrrole amine protection` | `CC[15NH2]` + `CC(=O)CCC(C)=O` | The labelled nitrogen enters the mask. Use `2,5-dimethylpyrrole amine deprotection` under **Single reaction** to recover the amine. |
| `O-sulfamoylation with sulfamoyl chloride` | `C[C@H]([18OH])CC` + `NS(=O)(=O)Cl` | The alcohol retains its oxygen and spatial arrangement. |
| `alcohol sulfamoylation with an activated aryl sulfamate` | `CCO` + `NS(=O)(=O)Oc1c(F)c(F)c(F)c1F` | The donor oxygen leaves in the phenol. Plain phenyl sulfamate is outside this model. |
| `aminopyrazole C4 chlorination with sulfuryl chloride` | `Cn1nc(N)cc1` + `O=S(=O)(Cl)Cl` | C4 is between the other two ring carbons. Compare possible nitrogen chlorination. |
| `uracil ring N-alkylation` | `Nc1cc(=O)[nH]c(=O)[nH]1` + `CI` | Compare both ring nitrogens. One drawn product does not establish selective isolation. |
| `6-aminouracil C5 nitrosation` | `Cn1c(=O)cc(N)n(C)c1=O` + `O[15N]=O` | Use `5-nitroso-6-aminouracil reduction` under **Single reaction**. The incoming nitrogen becomes the second amino group. |

These are net transformations. See the literature on [activated sulfamates](https://doi.org/10.1021/acs.orglett.9b04119),
[dimethylpyrrole masks](https://doi.org/10.1021/jo401778e) and
[aminouracil derivatives](https://doi.org/10.1016/S0022-2860(97)00170-1).

**Which chlorine can be removed?** In **Reactions → Named template →
Single reaction**, try `benzylic chloride hydrogenolysis` with
`ClCc1ccccc1`. The chlorine is on a carbon next to the ring. Compare
`Clc1ccccc1`, where chlorine is directly on the ring, outside this rule.

```python
import organic_chemistry_toolkit as octk

print(octk.reaction_outcomes("FC(F)(Cl)c1ccccc1", "benzylic chloride hydrogenolysis")["outcomes"])
```

Both fluorines remain. `Cl` represents the HCl equivalent before workup.
The planner checks for other reducible groups, including aryl bromides.

**Which carbon becomes the new methyl group?** In **Reactions → Named
template → Coupling**, choose `aniline ortho methylthiomethylation`.
Try `Nc1ccccc1` and `CSC` (dimethyl sulfide). The new side chain attaches
next to the amino group. Under **Single reaction**, use `benzyl methyl
sulfide desulfurization` on the result. The carbon next to the ring stays;
the other carbon is shown as methane for bookkeeping.

```python
import organic_chemistry_toolkit as octk

paths = octk.reaction_outcomes("Nc1ccccc1", "aniline ortho methylthiomethylation", "[13CH3]SC")
for intermediate, in paths["outcomes"]:
    print(octk.reaction_outcomes(intermediate, "benzyl methyl sulfide desulfurization")["outcomes"])
```

Either methyl group can supply the ring-bound carbon. These are net
transformations; the first assumes nitrogen activation and rearrangement,
the second uses Raney nickel. See the [checked ester example](https://doi.org/10.15227/orgsyn.056.0015).

**Where does the chiral auxiliary go?** In **Reactions → Named template →
Coupling**, choose `enolate alkylation`. Try `CCC(=O)N1C(=O)OC[C@H]1C`
with `CCI`. The attached ring makes the two faces different. The model
shows both products without predicting which will dominate. Switch to
**Single reaction** and use `N-acyl oxazolidinone reductive cleavage`
on either product. The ring leaves intact and the external carbonyl
becomes a primary alcohol. Follow the oxygen label here:

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes(
    "CC[C@H](C)C(=[18O])N1C(=O)OC[C@H]1C",
    "N-acyl oxazolidinone reductive cleavage",
)
print(result["outcomes"])  # labelled alcohol and recovered auxiliary together
```

For a removable amine mask, try `N-benzhydryl amine deprotection` with
`CCN(C)C(c1ccccc1)c1ccccc1`. Hydrogenolysis releases the amine and
diphenylmethane. Check for other groups that can react with hydrogen.

**Which fluorine can an alcohol replace?** In **Reactions → Named template
→ Coupling**, choose `activated aryl fluoride substitution with an alcohol`.
Try `Fc1ccc(C#N)cc1F` and `CCO`. The nitrile is opposite one fluorine
(para) but meta to the other. The first site is activated in this model.
Move the nitrile so it is ortho to one fluorine and para to the other:

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes(
    "N#Cc1ccc(F)cc1F", "activated aryl fluoride substitution with an alcohol",
    "[13CH3][18OH]", explain=True,
)
print(result["outcomes"])  # two possible sites; both labels stay together
```

The alcohol supplies both the ether oxygen and its attached carbon. The
model assumes base forms the attacking alkoxide. It does not rank the
sites. A ring nitrogen or a directly attached nitro, cyano, ester, ketone
or sulfone group can activate an ortho or para site. With an ester, check
for reaction at the carbonyl as well.

For an example with a nitrogen donor, try `chloroazine substitution with
hydrazine` on `Clc1ccncc1` and `N[15NH2]`. Either nitrogen can attach.
This activation toward a nucleophile does not mean the same ring readily
undergoes electrophilic iodination.

**When does an alcohol change configuration?** Under **Reactions → Named
template → Coupling**, try `alcohol activation with sulfonyl chloride`
with `C[C@H](O)CC` and `CS(=O)(=O)Cl`. The oxygen bonds to sulfur;
the carbon–oxygen bond stays intact. Copy the sulfonate into
`alkyl sulfonate cyanation with cyanide ion` with `[13C-]#N`. The
incoming carbon replaces the oxygen from the opposite side. Check the
three-dimensional arrangement, since the CIP priorities can also change.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "C[C@@H]([13C]#N)CC", ["C[C@H](O)CC", "CS(=O)(=O)Cl", "[K+].[13C-]#N"],
    required_start="CS(=O)(=O)Cl", stock_only=True, carbon_stock=True,
    max_steps=2, show=False,
)
print(plan["steps"][["reaction", "forward_product", "coproducts"]])
```

The new nitrile carbon comes from the labeled ion. The alcohol oxygen
leaves with the sulfonate. Neutral HCN needs a separate deprotonation
step for this displacement. Elimination can compete.

For a protected alcohol, try **Single reaction → vinyl ether hydrolysis**
on `C=COCCC`. Both vinyl carbons leave in acetaldehyde, and the original
ether oxygen stays with propanol. Compare `C=CCOCCC`: its extra carbon
between the alkene and oxygen makes this an allyl ether instead.

**Which nitrogen ends up in a sulfonamide?** In **Reactions → Named
template → Coupling**, run `sulfonic acid activation with thionyl chloride`
with `CCS(=O)(=O)O` and `O=S(Cl)Cl`. Select `CCS(=O)(=O)Cl` from the
products. The other two entries, sulfur dioxide and hydrogen chloride,
form alongside it. The model assumes dry conditions and removal of excess
thionyl chloride before the next step.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCS(=O)(=O)[15NH2]", ["CCS(=O)(=O)O", "O=S(Cl)Cl", "[15NH3]"],
    stock_only=True, carbon_stock=True, max_steps=2, show=False,
)
print(plan["steps"][["reaction", "forward_product", "coproducts"]])
```

The second step, `sulfonyl chloride ammonolysis`, takes nitrogen from
ammonia. `Cl` represents an HCl equivalent before excess ammonia traps it.
Compare `sulfonamide formation` with ethylamine (`CCN`) and `sulfonamide
formation with a secondary amine` with dimethylamine (`CNC`). These two
templates assume a separate base and show only the organic product.

**Track the nitrile carbon.** In **Reactions → Named template → Coupling**,
try `cyanohydrin formation with HCN` on `CCC=O` with `[13CH]#N`.
The label marks the new nitrile carbon. Compare the two-step Strecker
route below. The amino nitrogen comes from ammonia; the nitrile nitrogen
and carbon come from HCN.

```python
import organic_chemistry_toolkit as octk

imine = octk.reaction_outcomes("CCC=O", "imine formation with ammonia", "[15NH3]")
print(imine["outcomes"])  # NH imine and water form together
result = octk.reaction_outcomes("CCC=[15NH]", "Strecker addition to an NH imine",
                               "[13CH]#N", enumerate_faces=True)
print(result["product_outcomes"])
```

These are net transformations. An NH imine may form and react in the same
mixture. HCN supplies the atoms overall; cyanide is the attacking species.
The two configurations are possibilities, with no ratio assigned.

**Where do the two extra carbons come from?** In **Reactions → Named
template → Coupling**, try `Doebner condensation with malonic acid` with
`CCC=O` and `O=C(O)CC(=O)O`. The aldehyde supplies three carbons and
malonic acid supplies two more. Its third carbon leaves as carbon dioxide.

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes("CCC=O", "Doebner condensation with malonic acid",
                               "O=C(O)CC(=O)O", explain=True)
for products in result["product_outcomes"]:
    print(products)  # one alkene geometry, water and CO2 together
```

The two rows show possible E and Z products. The drawing without alkene
geometry is for route replay only. To trace one carboxyl carbon, change
the second input to `O=[13C](O)CC(=O)O`. Check both the acid and CO₂.

**Which chloride can an amine replace?** In **Coupling**, try `chloroazine
substitution with a primary amine` on `Clc1ccncc1` with `CCN`. Use
`chloroazine substitution with a secondary amine` with `N1CCOCC1`.
The ring nitrogen can activate a chloride ortho or para to it. Move
the nitrogen to the meta position (`Clc1cccnc1`) and compare. The
templates do not rank competing sites. Under **Single reaction**, try
`aryl benzyl ether deprotection` on `COc1ccc(OCc2ccccc2)cc1`. The
benzyl group leaves as toluene. Other reducible groups can interfere.

**Why does the position of a group matter?** In **Coupling**, choose
`activated chloroazine substitution with ammonia` and use `[15NH3]` as
the partner. Compare `Clc1cnccc1C#N` with `Clc1cnccc1CC#N`. The ring N
is meta to chlorine in both. In the first molecule, the adjacent nitrile
can stabilize the intermediate by conjugation. In the second, a saturated
carbon interrupts conjugation. Only the first passes this activation test.
Try `CCS` with `activated chloroazine substitution with a thiol` to see
the same site test with a different nucleophile.

**Trace a thioester from stock.** Under **Plan routes**, enter
`CCSC(C)=O` as the target and `['CC(=O)O', 'O=S(Cl)Cl', 'CCS']` as the
inventory. Enable `carbon_stock`. The acid supplies the acetyl group;
the thiol supplies the sulfur and ethyl group. The thionyl chloride
activates the acid. Compare oxalyl chloride (`O=C(Cl)C(=O)Cl`): its two
carbons leave as CO and CO₂.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCSC(C)=O", ["CC(=O)O", "O=S(Cl)Cl", "CCS"],
    carbon_stock=True, first_match=True, max_steps=2, show=False,
)
print(plan["steps"][["reaction", "inputs", "product", "coproducts"]])
```

In **Predict**, use `CC(=O)Cl`, `acyl chloride + nucleophile` and
partner `CCS`. Follow sulfur attack, carbonyl reformation with chloride
loss, and proton transfer to triethylamine. **Coupling** shows the net
`acid chloride thiolysis` with HCl before base capture. Compare
`acid bromide thiolysis` using `CC(=O)Br`.

**Build or remove a ring.** Try these examples in **Coupling**:

| Rule | Inputs | What to follow |
| --- | --- | --- |
| `explicit vicinal diol ketone protection` | `CCC(C)=O` and `OC[C@H](O)C` | Both diol oxygens enter the five-membered ring. The original carbonyl oxygen leaves in water. |
| `substituted 1,3-diol aldehyde protection` | `CC=O` and `OCC(C)(C)CO` | One more carbon between the oxygens makes a six-membered ring. |
| `hydrazine annulation of ortho F aryl nitrile (1H)` | `N#Cc1ccccc1F` and `NN` | The nitrile nitrogen becomes the amino group. Compare the 2H tautomer. |
| `aminoazine annulation of alpha Br carbonyl (primary)` | `CC(=O)CBr` and `Nc1ccccn1` | Both nitrogens come from the aminoazine. Compare the secondary rule with `CC(=O)C(C)Br`. |

In **Single reaction**, try `vicinal diol-releasing cyclic acetal or ketal deprotection`
on `CCC1(C)OCCO1`. The ketone and ethylene glycol are formed together.
The ring-building rules describe net changes; they do not rank tautomers
or predict the yield.

**Which reagent supplies the new atom?** In **Coupling**, choose
`terminal alkene epoxidation with a peroxyacid`. Enter `C=CCC` and
`CC(=O)O[18OH]`. The labelled end oxygen bridges the two alkene carbons.
The other product is acetic acid. You can check the two faces in Python:

```python
import organic_chemistry_toolkit as octk

report = octk.reaction_outcomes(
    "C=CCC", "terminal alkene epoxidation with a peroxyacid",
    "CC(=O)O[18OH]", enumerate_faces=True, explain=True,
)
print(report["product_outcomes"])  # two configurations, each with the acid
```

For `activated aryl fluoride substitution with cyanide ion`, compare
`Fc1ccncc1` and `Fc1cccnc1` with `[13C-]#N`. The ring nitrogen activates
the para position in the first example. The labelled carbon becomes the
nitrile carbon. Neutral `C#N` requires a separate activation step.

**Compare possible products.** In **Coupling**, try these pairs:

| Reaction | Inputs | What to check |
| --- | --- | --- |
| `alcohol acetylation with acetic anhydride` | `OCC(O)C` and `CC(=O)OC(C)=O` | Both monoacetates are candidates. Acetic acid accompanies each. |
| `alcohol coupling with chloroformate` | `CCO` and `COC(=O)Cl` | Both alcohol fragments contribute to the carbonate. |
| `phenol coupling with alkyl chloroformate` | `Oc1ccc(F)cc1` and `CCOC(=O)Cl` | Follow the phenol oxygen to the carbonyl carbon. A base captures the acid equivalent. |
| `pyrrole or azole N-alkylation with primary bromide (drawn NH)` | `CCCBr` and `Cc1cc[nH]n1` | Repeat with **adjacent N**. The two products put propyl on different nitrogens. Neither is ranked above the other. |
| `pyrrole or azole ethylene oxide opening (drawn NH)` | `C1CO1` and `c1ccc2[nH]ccc2c1` | After workup, both epoxide carbons connect the indole nitrogen to the new OH. |
| `arenethiol displacement of primary bromide with retained chloride` | `Sc1ccccc1` and `ClCCCBr` | Check the surviving chloride. A second displacement or ring closure could compete. |
| `phthalimide alkylation with primary mesylate` | `CCCOS(=O)(=O)C` and `O=C1NC(=O)c2ccccc21` | Use `phthalimide hydrazinolysis` on the N-propyl product to release propylamine. |
| `activated bromoazine substitution with a thiol` | `Brc1ccncc1` and `CCS` | Compare the fluoroazine and chloroazine rules using the matching halide. |
| `pyrazole from a beta-dimethylamino enal or enone (NH by beta carbon)` | `CC(=O)C=CN(C)C` and `NN` | Both ring nitrogens come from hydrazine. Water and dimethylamine leave. |

The two NH pyrazole drawings differ in proton placement (tautomers).
With `CNN` instead, compare the two **N-substituted** rules: the methyl
group can occupy different positions relative to the carbon substituent.
These net reactions do not predict which orientation will dominate.

**Reduce both ends of a diacid.** In **Single reaction**, try
`LiAlH4 diacid reduction` on `O=C(O)CCC(=O)O`. Both acid groups become
primary alcohols (`OCCCCO`) in one operation with excess hydride and
workup. The single-acid rule cannot assume one acid survives.

**Build a five-membered ring from stock.** In **Retro**, enter
`Nc1cc(C2CCCCC2)no1` as the target and the three starting materials below.
Set two steps and zero forward layers. The inverse suggests a methyl ester,
but the stock bottle contains an ethyl ester. Check which alcohol leaves.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "Nc1cc(C2CCCCC2)no1", ["CCOC(=O)C1CCCCC1", "CC#N", "NO"],
    max_steps=2, forward_depth=0, stock_only=True, carbon_stock=True,
    first_match=True, show=False,
)
print(plan["steps"][["inputs", "reaction", "product", "coproducts"]])
```

Ethanol leaves in step one. Both carbons of acetonitrile enter the ring.
In **Coupling**, try `5-aminoisoxazole formation via ketoxime` and
`3-aminoisoxazole formation via amidoxime` on `CC(=O)CC#N` and `NO`.
The two pathways put the amino group at different positions. Neither is
ranked first by the chemistry model.

**Follow a stereocenter.** Try `secondary alcohol inversion with phthalimide`
on `C[C@H](O)CC` and `O=C1NC(=O)c2ccccc21`. The incoming nitrogen replaces
the oxygen from the opposite side. Compare `Dihydropyran THP alcohol protection`
with the same alcohol and `C1=COCCC1`. Protection keeps the original C–O bond;
the new acetal center can form either way. Use `THP alcohol deprotection`
on `CCOC1CCCCO1` to see ethanol and the open-chain form of 5-hydroxypentanal.

**Where does the new carbon come from?** Under **Coupling**, choose
`Gattermann-Koch formylation with CO`. Try benzene (`c1ccccc1`) and
`[13C-]#[O+]`. The labelled carbon becomes the aldehyde carbon.
`CO` in SMILES is methanol, not carbon monoxide. The simple-arene
model excludes strongly deactivated rings.

**Which site reacts first?** An acid chloride usually reacts with an
amine more readily than an ester. In **Retro → Compare routes**, enter
`CCNC(=O)CCC(=O)NC` and stock `COC(=O)CCC(=O)Cl`, `CN`, `CCN`.
Set two steps and one forward layer. The planner can substitute the
acid chloride first, then exchange the surviving ester. Inspect the
intermediate before assuming a particular amine was used first.

Try these named templates in **Coupling** (two inputs) or **Single
reaction** (one). The oxime example follows the nitrogen from
hydroxylamine through reduction to a primary amine.

```python
import organic_chemistry_toolkit as octk

for name, substrate, partner in [
    ("activated chloroazine substitution with an alcohol", "Clc1ccncc1", "CCO"),
    ("activated aryl fluoride substitution with ammonia", "N#Cc1ccc(F)cc1", "N"),
    ("oxime formation with hydroxylamine", "CC(C)=O", "[15NH2]O"),
    ("oxime reduction to primary amine", "CC(C)=[15N]O", None),
    ("Gattermann-Koch formylation with CO", "c1ccccc1", "[13C-]#[O+]"),
]:
    print(name, octk.reaction_outcomes(substrate, name, partner)["outcomes"])
```

Activation depends on the leaving group's position. Multiple sites may
react; a listed product does not imply a preferred site or face.

**An amine or an aminooxy group?** In **Reactions → Named template →
Coupling**, try `CCCO` with `Mitsunobu substitution with phthalimide`
and `N1C(=O)c2ccccc2C1=O`. Then use **Single reaction → phthalimide
hydrazinolysis** on the product. You get `CCCN` and phthalhydrazide.
Changing the partner to N-hydroxyphthalimide puts an oxygen between
the carbon and nitrogen. That oxygen comes from the partner:

```python
import organic_chemistry_toolkit as octk

step = octk.reaction_outcomes("CCCO", "Mitsunobu substitution with N-hydroxyphthalimide",
                             "ON1C(=O)c2ccccc2C1=O")
protected = step["outcomes"][0][0]
print(octk.predict_reaction(protected, "hydrazine then workup")["candidates"].products)
```

Look for `CCCON` alongside phthalhydrazide. These net substitutions
cover primary alcohols with a single available OH, excluding neopentyl
sites. The activation reagents and their byproducts are implicit.

**When sulfur competes for oxidation.** In **Reactions → Predict**, try
`CSCCCO` with **Jones**. The alcohol can become a carboxylic acid, but
the sulfur between two carbons can also gain one oxygen (a sulfoxide)
or two (a sulfone). **PCC** shows the aldehyde and a possible sulfoxide.
These individual changes do not establish which happens first. Check
**Compare stereochemistry** to see both configurations of an asymmetric
sulfoxide.

```python
import organic_chemistry_toolkit as octk

result = octk.predict_reaction("CSCC=C", "mCPBA", enumerate_faces=True)
print(result["candidates"][["products", "template", "rank"]])
print(octk.reaction_outcomes("CC(=O)CC", "reductive amination with ammonia",
                             "N", enumerate_faces=True)["product_outcomes"])
```

In the first example, an epoxide and a sulfoxide both add one oxygen.
The molecular formula cannot tell them apart. In **Named template →
Single reaction**, compare `sulfide to sulfoxide` and `sulfide to sulfone`
on `CCSC`. Try `sulfoxide to sulfone` on `CCS(C)=O`.

For the second example, use **Named template → Coupling** with `CC(=O)CC`
and `N` (ammonia). The new primary amine can react again. No single
configuration or selective stopping point is guaranteed.

**Where did the carbon go?** Try `thiophene-2-carboxylic acid protodecarboxylation`
under **Single reaction** on `O=[13C](O)c1cccs1`. The labeled carbon leaves
as `O=[13C]=O`. The thiophene and carbon dioxide form together, so they
appear in one product set.

In **Reactions → Predict**, enter `CC#CCCC` (2-hexyne), select `HBr`
and check **Compare stereochemistry**. For one equivalent without
peroxides, the course model usually puts H and Br on opposite sides.
Br outranks carbon on one end, and carbon outranks H on the other, so
the higher-priority groups are together (**Z**). Both positions for Br
remain possible. Uncheck **Major product requested** to see the two E
alternatives as well. The vinyl cation in the arrows is a formal way to
track electrons, not proof of a free intermediate.

Try `CC/C([2H])=C([2H])\C` with `H2/Pt` in Predict. `[2H]` means
deuterium. The two incoming ordinary hydrogens add on the same face
of the double bond. Compare the two mirror products, assuming no isotope
exchange. In Python, `reaction_outcomes(r"CC/C([2H])=C([2H])\C",
"alkene hydrogenation", enumerate_faces=True)` resolves both faces too.

With `C=CCCCC` and `Br2, light`, compare direct radical substitutions.
Removing H next to the double bond gives a resonance-stabilized allylic
radical. The ranking does not compare substitution against bromine
addition across the double bond or predict double-bond migration.

For `C[C@H](O)[C@H](Br)CC`, select `Na2CO3` and leave Partner blank.
Carbonate can remove a small fraction of the alcohol protons. The resulting
oxygen nucleophile attacks the neighboring carbon opposite Br, closing a
three-membered ether (epoxide). Only the attacked carbon inverts. For a
five- or six-membered ring, specify OH and halogen on opposite faces.

```python
from organic_chemistry_toolkit import predict_reaction

vinyl = predict_reaction("CC#CCCC", "HBr", enumerate_faces=True)
print(vinyl["favored_groups"], vinyl["minor_groups"])
print(predict_reaction("C[C@H](O)[C@H](Br)CC", "Na2CO3")["candidates"].products)
```

For `O=C(O)c1ccc(O)cc1`, choose `2 Na2CO3 then EtBr then H3O+` in
Predict. Leave Partner blank: the profile already supplies bromoethane.
The acid loses a proton first. A second carbonate can remove the phenol
proton. Under the course assumption that both sites are deprotonated,
phenoxide attack is favored over carboxylate attack. The products are an
ether or an ester, both `C9H10O3`. Acid workup neutralizes the remaining
organic anion. The formula alone cannot distinguish these products.

Compare `CCC(=O)Cl` and `CCC(=O)OC` with `Grignard` and Partner `C[Mg]Br`.
Both take two methyl transfers. The ketone reacts again before workup. With
`CCC(=O)N` and `LiAlH4`, nitrogen stays attached. The arrows show one formal
path through an imine. The aluminum fragments track the oxygen and hydrides;
they do not identify the actual complexes in solution.

**More examples:** [halide capture and cyanocuprate opening](benchmarks/v1120/chemistry.md),
[acetal electron flow](benchmarks/v1120/acetal.md) and
[exam results and limitations](benchmarks/v1120/exam_panel.md).
Try `octk.predict_h_nmr("ClC1CC1")` and `octk.predict_c_nmr("CC(C)=CC=C(C)C")`.
Face A/B rows distinguish environments even if the estimated shifts overlap.
The atom indices are possible sites, not a downfield assignment.

For example, compare `octk.predict_h_nmr("C=CC")` with
`octk.predict_h_nmr("C=C(C)C")`. In the first molecule, one end hydrogen
is on the same side as the methyl group, the other is across from it.
In the second molecule the two methyl groups are identical, so the two
end hydrogens share one signal. Use the table to count environments;
the plotted shift estimates can overlap.

Try `octk.predict_h_nmr("C[C@H](O)CC")` for 2-butanol. The `@` specifies
the shape at the alcohol carbon. Its neighboring CH₂ has two different
hydrogen environments, each worth one H. The labels A and B do not tell
you which hydrogen gives the higher shift.

For `CCC1CCC1` (ethylcyclobutane), compare hydrogen and carbon tables.
A ring carbon can have one hydrogen on the ethyl side and another on
the opposite side. The two hydrogens can give separate signals even
when the ring changes shape. Counts assume an ordinary achiral solvent
and fast conformational averaging. Some more complex rings remain grouped.

The dashboard shortcuts open **Plan routes**, **Predict reaction**,
**Generate mechanism** and **Solve spectra**. Each opens an editable Index form.
If the buttons are missing, check `octk.__version__`, restart the kernel and
rerun the dashboard cell. An old widget does not update itself.

### Try a guided example without writing code

1. Open **Retro** and set **Reverse search → Compare routes**.
2. Choose **Ester from two branches** and click **Load route example**.
3. Click **Compare routes**. Expand a route to see the inputs and product of each step.
4. Inspect **routes** for starting materials and **steps** for conditions and forward checks.
   Change **Total steps** from 3 to 2. With **Only from stock** enabled, two
   steps are insufficient for the preparations and final esterification.

In **Retro**, separate stock entries with semicolons (`CCBr; CC#N`).
In **Plan routes** or Python, use a list (`["CCBr", "CC#N"]`).
To suggest starting materials, leave stock empty and turn off **Only from stock**.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCOC(C)=O", inventory=["CCBr", "CC#N"], max_steps=3, stock_only=True
)
print(plan["status"])
print(plan["routes"])
print(plan["steps"][["route", "step", "inputs", "reaction", "product", "check"]])
```

One route makes ethanol from bromoethane and acetic acid from acetonitrile,
then combines the two by esterification. Other routes may reuse a prepared
intermediate or use only part of the inventory. **Stock matched** refers to structural
inputs only. Reagents, workup materials and quantities are outside the inventory.

- **Ranking:** fewer unresolved steps first, then fewer missing materials when stock
  is supplied. The next comparison is total steps + 4 per minor step + 1 per step
  with competing products. Smaller is better. This is a teaching score, not a yield.
- **Stereo:** exact matches are required by default. Disable **Require exact stereo**
  to review unspecified configurations. Compare the required `product` with
  `forward_product`. Even an exact match can be one member of a mixture.
  When **Allow extra final stereo** is on, `target_stereoisomers` lists
  products of that last step which preserve your specified configurations
  and add others. Select one in **Structure**, click **Set exact target**
  and run **Compare routes** again. This keeps your stock and restores
  exact stereo checking.
- **Protection:** try **Protect an alcohol** or **Protect an aldehyde**. The planner
  tests a TBS ether before selected organometallic additions or a cyclic acetal
  before ketone reduction. Each extra step counts. Check compatibility independently.
- **Limits:** `top` limits displayed routes. `max_steps` counts all branches.
  `max_nodes` limits expanded structures, with a secondary cap of 20 times that
  many route combinations. `limited=True` flags a budget stop. No route means
  none found with the selected templates, settings and search budget.

### Autonomous synthesis

Open **Retro** and choose an **Example level**. Browse the **Example**
list without changing your work. Try predicting the first cut before
opening **Show hint**. Click **Load route example** to open **Compare
routes** with editable target, stock and search limits. Click **Compare
routes** to solve it, then inspect the steps or use **Open in Studio**.

| Level | Examples | Try first |
|---|---:|---|
| Beginner | 6 | Make ethyl propanoate |
| Intermediate | 10 | Build pentanal from ethyne |
| Advanced | 13 | Retain a stereocenter and set Z geometry |
| Challenge | 9 | Converge on ethyl pentanoate |

**Six-step challenge.** Make ethyl pentanoate from butanoic acid,
bromoethane and carbon dioxide. Which starting material supplies the
ester carbonyl? Trace four carbons back to the starting acid, two to
bromoethane and the new carbonyl carbon to CO₂. Compare the five-step
route using bromoethane directly with the six-step route that prepares
ethanol separately. Keep ethanol away from the Grignard reagent: it
would protonate it.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCOC(=O)CCCC", ["CCCC(=O)O", "CCBr", "O=C=O"],
    max_steps=6, max_nodes=40, top=2, stock_only=True,
    diverse_cuts=True, carbon_stock=True, review_competition=True, show=False,
)
print(plan["steps"][["route", "reaction", "inputs", "depends_on"]])
```

Try removing CO₂ and compare again. A search that reaches its node
limit may miss other routes. Step counts refer to toolkit transformations;
some represent several operations or a short-lived intermediate.

Try **Retro → Compare routes → Trace carbon from labelled CO2**. Load
the example and compare routes. Magnesium insertion into 1-chloropropane
gives propylmagnesium chloride. The carbon in `O=[13C]=O` becomes the
carboxyl carbon of butanoic acid. Acid is added **after** the reaction
with carbon dioxide; water in the starting mixture would quench the Grignard.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCC[13C](=O)O", ["CCCCl", "O=[13C]=O"],
    reagents=["Mg/ether", "CO2/H3O+"], max_steps=2, forward_depth=0,
    carbon_stock=True, stock_only=True, show=False,
)
print(plan["steps"][["inputs", "forward_product", "route_origins"]])
```

Replace only the stock gas with `O=C=O` and compare. Unlabelled gas
cannot supply the requested carbon-13. For a single prediction, use
`octk.predict_reaction("CCC[Mg]Cl", "CO2/H3O+", second="O=[13C]=O")`.
Omitting `second` uses ordinary reagent CO₂ without a stock carbon source.

In **Retro → Compare routes**, load **Add to a ketone beside an aldehyde**.
The goal is to add an ethyl group to the ketone while keeping the aldehyde.
An exposed aldehyde generally reacts more readily with a Grignard reagent.
The planner temporarily converts it to an acetal, adds the ethyl group,
then restores the aldehyde. Selective acetal formation itself needs checking:
the ketone can react with ethylene glycol too.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCC(C)(O)CCCCC=O", ["CC(=O)CCCCC=O", "CC[Mg]Br"],
    reagents=["ethylene glycol/H+", "Grignard", "H2O/H+"],
    max_steps=3, max_nodes=24, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "reagent_profile", "cautions"]])
```

Try excluding `cyclic acetal protection`. The allowed reagents above
cannot make the alternative six-membered acetal. Clear **Allowed reagents**
to let the planner try the 1,3-propanediol template. A matching route
checks structures and carbon sources; it does not establish a yield or
selective formation of one stereoisomer.

Try **Retro → Compare routes → Prepare both amide partners**. Click
**Load route example**, then **Compare routes**. One branch hydrogenates
the alkene in ethyl but-3-enoate. The other replaces bromide with azide
and reduces the azide to ethylamine. The ester and amine then react to
form N-ethylbutanamide. This example excludes the combined amine template
so you can inspect **four steps**. The four acyl carbons come from the ester. The two carbons on
nitrogen come from bromoethane, not from the ester’s leaving group.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCCC(=O)NCC", ["C=CCC(=O)OCC", "CCBr"],
    max_steps=4, max_nodes=30, forward_depth=1, carbon_stock=True,
    exclude="halide to primary amine", show=False,
)
print(plan["steps"][["reaction", "inputs", "depends_on", "route_origins"]])
```

When stock exceeds the forward budget, the planner prioritizes a required
start, exact precursors and matching carbon fragments. It still checks each
step against the actual structures. `limited=True` means it left some
possibilities unexplored, even if it found a route.

Open **Retro → Compare routes**. Select **Prepare the amine partner**,
click **Load route example**, then **Compare routes**. With **Forward
levels** set to 2 the planner can prepare the second partner before
joining it to the ester. Enter `ester aminolysis` under **Exclude templates**
and compare again. This excludes that exact template name, not all chemistry
that might give the same product.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CC(=O)NCC", ["CCOC(C)=O", "CCBr"], max_steps=2,
    forward_depth=2, carbon_stock=True, avoid_minor=True, show=False,
)
print(plan["status"], plan["limited"])
print(plan["steps"][["step", "reaction", "depends_on", "check"]])
```

### Compare reaction paths

In **Reactions → Predict**, enter `CCC[C@H](C)[C@@H](O)CC` and `HCl`.
Choose **Explain selected path**. After water leaves, a neighboring hydrogen
can move with its bonding electrons. Compare where chloride attaches before
and after that move. The rearranged product has two identical carbon chains,
so its central carbon no longer has a left- and right-handed form.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("O=CCc1ccccc1", "MeOH/H+", show=False)
print(flow["steps"][["step", "action", "after"]])
```

Step three shows the **hemiacetal** (one OH and one methoxy group).
The second methanol gives the **acetal** (two methoxy groups).
Removing water favors this direction. See [reaction examples](REASONING.md)
for how to compare partial and complete reactions.

In **Reactions → Predict**, try `CCC=C` with
`O3; Me2S; give all products with counts.` The first two clauses are
reaction stages. The last tells you what to report. Look for propanal
and formaldehyde, one molecule of each per alkene. To check the split:

```python
import organic_chemistry_toolkit as octk

result = octk.predict_reaction("CCC=C", "O3; Me2S; give all products with counts.")
print(result["context"]["conditions"])    # O3; Me2S
print(result["context"]["instructions"])
print(result["candidates"]["products"].tolist())
```

Asking for a major product does not supply evidence for a preference.
If a sentence isn't recognized, try the reagent notation and check that
the order, solvent and workup still match the question.

For an example with a timed first step, enter `CCC=O` and
`1) EtMgBr (1.15 equiv), dry THF, 5 °C, 0.3 M, 45 min; 2) NH4Cl(aq)`.
The ethyl group adds to propanal before the aqueous workup, giving
pentan-3-ol. Check `result["context"]["duration"]` and
`result["context"]["concentration"]`. These record the stated conditions;
the toolkit does not calculate conversion from them. Enter the time
and concentration only once, in the reagent or solvent field.

You can also put the reagent first. With `CCCCC=O` as the drawing,
enter `Add ethylmagnesium bromide to the depicted aldehyde in dry ether followed by water. Draw the product.`
Check that the water appears in stage 2. The product is heptan-3-ol;
the addition can create either configuration at the alcohol carbon.

For a warming step, leave the fixed temperature field blank. Try `CCCC=O`
with `EtMgBr in dry ether from 4 °C to room temperature for 20 min followed by water`.
Open **Conditions and evidence** to see the warming in stage 1. Water is
stage 2. The product is hexan-3-ol. The toolkit records the temperature
change without predicting a rate or conversion. This notation is supported
for a start of 0 to below 18 °C and selected borohydride, Grignard and
hydroboration reactions. In Python, inspect `result["context"]["temperature_program"]`.
You can also give the endpoint and workup different temperatures:
`1) EtMgBr, dry THF, 3 → 24 °C; 2) NH4Cl(aq), 19 °C`.
Here `end_c` is 24 and `workup_c` is 19. Both must be in the supported
ambient range (18–25 °C). Leave the workup temperature out if unknown.

For a ring-opening example, enter `CC[C@H]1CO1` and
`1. LiAlH4, dry ether; 2. H2O`. In the mechanism view, follow the
hydride to the terminal carbon and the broken C–O bond to oxygen.
Only then does water protonate the alkoxide. The other ring carbon
keeps its spatial configuration even if the order of the SMILES changes.

For `CCC1OCCO1`, compare `H2O/H+` (carbonyl only) with
`H3O+, excess water, heat` (propanal and ethylene glycol). The second
display includes the released protecting group. For `CCC(=O)Cl` with
`excess NH3(aq)`, the amide is a candidate. Excess tells you how much
ammonia is present relative to substrate, not its concentration in water.
Hydrolysis can compete, so this example has no overall ranking.

Compare `C=CCCC` and `C#CCCC` with
`1) 9-BBN, THF; 2) H2O2, NaOH(aq)`. The terminal alkene gives
pentan-1-ol. The terminal alkyne gives an enol that rearranges to
pentanal. The model shows the net products; it does not animate
9-BBN as though it were BH₃.

In **Retro**, turn on **Carbon stock** when all target carbon must come
from inventory. **Stock only** checks the starting structures, but a named
reagent can supply carbon. For example, converting cyclopentanone to
1-methylcyclopentanol needs an extra methyl group. Include `C[Mg]Br`
to trace that carbon. `outside_stock` counts untraced target carbons.

### Open a problem

Restart your kernel and run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("Problems")
```

Click **Open problem** with the default example, then **Compare structures**.
The tool converts the known singly charged ion to a neutral mass and opens
an editable investigation. Check the leading structure, ethyl acetate, against
the observations and inspect the next candidate. You can paste this text:

```text
Formula: C4H8O2
HRMS: [M+H]+ 89.059706
1H: 1.25 t 3; 2.05 s 3; 4.12 q 2
13C: 14, 21, 60, 171
IR: 1740, 1240
```

Use `Mass: 88.05243` **instead of** HRMS for a known neutral exact mass.
Don't use fragment peaks as molecular ions. Optional fields are `Candidates`
(SMILES separated by semicolons), `DEPT` and `Links` (e.g. `HSQC 1 1`).

- **Load problem example** switches between spectra, product prediction,
  stock planning and a single structure. Opening replaces the destination
  inputs. Review the fields there before running.
- Import UTF-8 text, a single MOL structure, SMILES or `stock.stock>>target`.
  A dot on the stock side separates reusable inventory items. Atom maps are
  removed. A scheme requests a route, not verification of a particular mechanism.
- **Import problem** reads embedded SMILES in supported RDKit PNGs.
  Other images and PDFs open **Read image**. Set the spectrum type, page
  and crop. To read bonds from pixels, use **Read molecular drawings** instead.

### Read molecular drawings

Install the dashboard, ONNX Runtime and Java runtime with
`python -m pip install -U "organic-chemistry-toolkit[drawings]"` and restart the kernel.
Open `octk.dashboard("Problems")` and expand **Read molecular
drawings**. Click **Download MolVec** if shown. This downloads the
[NCATS MolVec](https://github.com/ncats/molvec) 1.0.1 engine from Maven
Central and checks its SHA-256. The JAR is cached in `~/.octk/molvec`.
Recognition runs locally in the notebook kernel without a network connection.

1. Click **Try arrow example → Read arrow scheme**. Compare the originals
   on the left with the redraws on the right. Check the oxygen double bond
   in the starting ketone and the single bond in the alcohol.
   If the previews differ, the example has no wedge or dash: choose the
   matching redraw without an assigned stereocenter.
2. Edit either SMILES if needed and press Enter to redraw. Check labels,
   bond orders, wedges, dashed bonds and alkene geometry. An unspecified
   stereocenter may be intentional or a lost wedge. A valid molecule can
   still be a wrong reading.
3. Click **Use reviewed drawing → Open problem → Compare routes**. The
   example asks for a route from acetophenone to 1-phenylethanol. The
   arrow supplies a start and target, not reagents or experimental evidence.

For a photo, scan or PDF use **Choose drawing**, set **Drawing page** and
move the pink edges to exclude surrounding text. **Uneven lighting** is on
by default. It checks two readings, filters detached frame lines and can
expand a printed left-edge `EtO` when the `t` touches the `O`. Verify the
redraw shows an ethyl group attached through oxygen. If readings disagree,
the field stays blank. **Preview thin strokes** appears when a third pass
offers a distinct alternative. Choose a preview or type a correction.
Turn off **Uneven lighting** to try a single pass without label expansion.
For a single molecule, **Read molecule →
Structure → Use reviewed drawing → Open problem** opens the drawing workspace.
For a scheme with multiple inputs, read each crop separately, using **Add
to stock** for each starting material and **Set target** for the product.
Automatic arrow reading expects one nearly horizontal right arrow with
one molecule on each side. Rotate sideways photos first. Tiny structures
with fewer than two bonds, fragments and ambiguous labels may require
manual entry. See the [drawing evaluation](benchmarks/v1110/drawing_cases.md).

### Handwritten structures and chemical labels

In **Problems → Read molecular drawings**, click **Download label model**
once for optical character recognition. The toolkit checks the SHA-256 of
[RapidOCR's PP-OCRv6 small recognition model](https://github.com/RapidAI/RapidOCR)
(21 MB from ModelScope) and caches it in `~/.octk/labels`. The model reads
pixels locally. You can also type `MeOH` directly in **Problem text** and
click **Open problem** without downloading either model.

1. **Choose drawing**, select the page and crop one item with the sliders.
2. For a standalone label like `MeOH` or `CH₃OH`, click **Read chemical
   label**. Compare the displayed text to the original. Click the matching
   preview, or enter `MeOH` under **Chemical label** and click **Preview
   label**. Both spellings should show methanol (`CO`). A correction is
   marked explicitly. Attached groups such as `OEt` need the rest of the drawing.
3. For bonds and rings, crop the whole molecule including its labels and
   click **Read hand drawing**. Try each preview. Count the ring vertices,
   check double bonds and verify attached groups such as `Br`. The geometry
   reader does not infer wedge stereochemistry. Install both engines for
   the full set of previews.
4. Both modes start with blank **Drawing SMILES**. Choose or edit a
   preview, then select **Structure → Use reviewed drawing → Open problem**.
   If none matches, enter the structure manually. See the
   [lecture examples and limitations](benchmarks/v1110/handwriting.md).

### Read a page of product questions

1. In **Problems → Read molecular drawings**, install both engines as above.
   Use **Choose drawing** and select an upright page with one column of
   horizontal reaction arrows, a substrate on the left, conditions above
   or below, and blank space for the product on the right.
2. Click **Find reaction rows**, pick a **Reaction row** and click **Read
   selected row**. Check the starting molecule against the image. Review
   **Reagent profile**, **Reaction solvent** and **Partner SMILES**. A blank
   profile means you need to choose the conditions yourself. Use the exact
   name from `octk.reagent_reference()`. A workup is not the reaction solvent.
3. Click **Use reviewed drawing → Open problem → Predict reaction**. Compare
   all the products. An unranked pair does not identify a major product.
   Return to Problems to choose another row. Multistep and crowded schemes
   can require manual entry. [Exam results](benchmarks/v1110/exam_pilot.md)
   distinguish automatic readings from reviewed choices.

To try the chemistry without a PDF, enter `Substrate: CCCC=O`, `Reagent:
secondary amine/H+` and `Partner: CNC` on three separate lines in **Problem
text**. Or run:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, partner in [
    ("CCCC=O", "primary amine/H+", "CN"),
    ("CCCC=O", "secondary amine/H+", "CNC"),
    ("O=CCCCO", "TsOH (cat)", None),
    ("O=C1CCCCC1", "ethylene glycol/H+", None),
]:
    result = octk.predict_reaction(substrate, reagent, second=partner)
    print(result["candidates"][["products", "stereo", "rank"]])
```

The amines give imine and enamine candidates, respectively. A tethered
alcohol can close onto an aldehyde to give a five- or six-membered
hemiacetal. Ethylene glycol can protect an aldehyde or ketone. Check both
configurations at a new stereocenter; the model does not predict their ratio.

### Follow a sequence or check an ester hydrolysis

In **Reactions**, choose one of the profiles below. The **Partner** for
the Grignard sequence is the carbonyl compound, not the intermediate you
make from the starting alcohol. Use **Predict reaction** and read the notes
in order. If a stage has several possible intermediates, the sequence stops.

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, partner, solvent in [
    ("COC(OC)CCc1ccccc1N", "H3O+ then TsOH", None, "benzene"),
    ("CCCCO", "PBr3 then Mg then carbonyl", "O=Cc1ccccc1", "ether"),
    ("CCCC(=O)OCCOC(=O)CCC", "NaOH/H2O (excess)", None, "water"),
]:
    result = octk.predict_reaction(substrate, reagent, second=partner, solvent=solvent)
    print(result["notes"])
    for row in result["candidates"].itertuples():
        for step in row.changes.get("steps", []):
            print(step["template"], step["product"])
        print("Products together:", row.products)
```

The first sequence unmasks an aldehyde before closing a six-membered imine.
The second uses dry ether for magnesium insertion and water only after
carbonyl addition. Both new alcohol configurations are candidates. In the
third example, count repeated fragments: two ester bonds consume two NaOH,
giving two butyrate ions, two sodium ions and one ethylene glycol. The
aqueous NaOH profile assumes enough base for complete cleavage of supported
esters and no acid workup. Mixed functional groups can require manual review.

Other profiles include `H2SO4/benzene`, `Hg(OAc)2/H2O`, `alkylamine/SNAr`,
`P2O5` and `CH3I/K2CO3`. Try their editable examples in **Reactions**.
`HCl (cold)` and `HCl/FeCl3` show competing capture sites on simple cyclic
dienes. Neither identifies a unique major product.

### Run a practice question with a checked answer

Open **Reactions → Practice question**. Choose one of 40 exam examples
or eight Clayden textbook subparts. The reactants are drawn above the
editable fields. Predict the answer on paper, then click **Predict reaction**.
The solver runs first. Compare its products with the reference drawings
and explanation. A match checks the displayed structures, including any
specified stereochemistry; it does not establish a yield or exclusivity.

Try **Fall 2016 2a** and **2b** to compare a meso product with an
enantiomeric pair, or **Clayden 10.8** to follow a lactone opening.
Use **Explain selected path** when available. Editing an input switches to
**Custom reaction** and clears the reference. Reselect the question to
restore it. **Load example** loads the reagent's default instead.

The prompts are adaptations with supplied structures, not full textbook
solutions. They run offline without the source PDFs.

### Check a printed reaction and its stereochemistry

Leave **Uneven lighting** on for question pages. **Read selected row** compares
two grayscale readings to preserve small charge marks and dashed bonds.
If they disagree, the drawing normally stays blank. A narrow exception
for upright bridge drawings uses two independent geometry checks below.
Compare previews against the original; an enlarged reading is another
option, not a deciding vote.
Check the metal, counterion and solvent as well as the organic structure.

In **Problems → Problem text**, enter the conditions on one `Reagent:` line.
For example:

```text
Substrate: C=CC#N
Reagent: 1,3-butadiene, heat
```

**Open problem** copies the wording into **Typed reagent**. Leave `Partner:`
out when the name already supplies it. In **Worked exam answers**, choose
**Add Problem text**, then **Preview inputs** to check both drawings. The diene is input 1 and your
alkene is input 2, matching the atom numbers in the explanation. For ordered
steps, try `Substrate: CCO` with `Reagent: 1. NaH 2. CH3I`.
You can also write `(i) NaH (ii) CH3I` or `NaH followed by CH3I`.
Keep the steps in order. A temperature before the second step, as in
`(i) DIBAL-H, −78 °C (ii) water`, applies to the first step.

For small printed **Br** labels with fine dashed bonds, the reader enlarges
the drawing at two scales before comparing. On a PDF with selectable text,
check **Major product requested** against the heading. You can also enter
`Request: major product` in **Problem text**. When a preference is supported,
the product picker shows the favored groups. Expand **Compare all paths** for
alternatives, or clear the checkbox and predict again to inspect them.
An unresolved preference leaves the candidates available for review.
On a full page with one detected reaction, a request for the major product
of that reaction can also check the box. A single candidate does not
establish a preference. `major_answer` contains only supported favored
groups; `displayed_groups` records the distinct groups in the picker when
the box is checked. The full `candidates` table keeps every route.

Read **Path assessment** before treating an alternative as a byproduct.
For example, enter `C=CC(C)C`, **HBr**, and `CHCl3`. Compare direct
bromide capture before a hydride shift (**minor candidate**) with the
reverse orientation through an unstable primary carbocation
(**mechanistically unfavorable**). A verified arrow sequence checks
the bond changes; it cannot establish how much product forms.
**Plausible, uncertain** means the route is credible but its importance
is unresolved. **Not assessed** means no separate assessment applies.
In Python, inspect `result["candidates"][["products", "rank", "assessment", "assessment_reason"]]`.

For an isolated furan plus a dicyanoalkene under mild, irreversible heating,
check both redraws, especially which side of the double bond each nitrile
occupies. A matching printed layout can fill both structures after the
reader checks the ring oxygen, bonds, methyl branch, nitrile labels and
conditions. If only a suggestion is available, try **Preview reactant pair**.
In **Reactions**, choose `Furan [4+2]` or run:

```python
import organic_chemistry_toolkit as octk

pair = octk.predict_reaction("c1ccoc1", "Furan [4+2]", second=r"N#C/C=C(\C#N)C")
print(pair["candidates"][["products", "formula", "verification"]])
```

The oxygen stays in the bridge. The two nitrile groups start on the same
side and stay on the same side. Both endo and exo approaches remain possible.

In **Reactions**, try the following substrates and profiles, or run:

```python
import organic_chemistry_toolkit as octk

for substrate, profile, solvent in [
    ("CC/C(C)=C(C)/CC", "H2/Pt-C", ""),
    ("C/C=C/C", "ICH2ZnI/ether", "ether"),
    ("Br[C@H]1[C@H](C)CCCC1", "NaOtBu", "tBuOH"),
    ("SCC[C@@H]1[C@H](Br)CCCC1", "NaOEt", "EtOH"),
    ("C=CC(CC)(CC)CC", "H2O/H+", "water"),
    ("C=CCCCO", "Br2", ""),
]:
    result = octk.predict_reaction(substrate, profile, solvent=solvent)
    print(profile, result["notes"])
    print(result["candidates"][["products", "formula", "rank"]])
```

- Hydrogen and the transferred methylene each add from one face. Change
  the geometry of the starting alkene to see whether both approaches give
  distinct products. Missing geometry can leave two new centers unassigned.
- Sodium tert-butoxide favors accessible anti elimination. In the thiol
  example, ethoxide first removes the thiol proton. The sulfur attacks
  from behind, inverting the carbon that loses bromide.
- In the hydration example three equivalent ethyl groups can migrate.
  The preferred connectivity does not pick an enantiomer. Try **Show
  mechanisms** to follow the migrating bond and subsequent water capture.
- With bromine, compare the two cyclic ethers to the competing dibromides.
  A question specifying **C5H9BrO** requires one bromine. Only the cyclic
  pair fits. In **Problems**, check the editable **Product formula** against
  the page. The reader recognizes a formula above an answer rule or a
  two-line “molecular formula of this product” hint on some printed rows.
  You can also type `Product formula: C5H9BrO` below the reagent. Clear the
  field in **Reactions** to compare all paths.

```python
import organic_chemistry_toolkit as octk

result = octk.predict_reaction("C=CCCCO", "Br2", product_formula="C5H9OBr")
print(result["candidates"][["products", "rank", "verification"]])
print(result["excluded"])
flow = octk.generate_mechanism("C=CCCCO", "Br2", product_formula="C5H9BrO", show=False)
print(flow["steps"][["path", "action"]])
```

Each retained group must contain a neutral product matching the formula.
Matching does not establish a major product. **Checks** reports which
atom, charge, carbon skeleton and spatial inversion checks ran. These
compare the reported products with expected changes for supported reactions;
they do not balance an entire flask. Failed checks withhold ranking.

For `CC1=CCCC=C1`, compare `HCl (cold)` with `HCl (kinetic)`. Use the
latter only for explicit irreversible conditions. Nearby chloride can
capture the tertiary allylic site quickly. Both faces remain possible.
Choose a product and click **Explain selected path** to see just its arrows.
**Show mechanisms** compares all supported routes. The path number starts
at 1; atom indices start at 0. Different routes can reach the same product.

**Compare anti and syn addition.** In **Reactions**, enter `C/C=C/C`
(trans-2-butene) and choose `Br2`, leaving the solvent blank. Predict,
then choose **Show mechanisms**. Bromide opens the bromonium bridge
from behind. The two approaches give the same meso dibromide. Repeat
with `OsO4`: the cyclic osmate ester puts both oxygens on the same face,
giving an enantiomeric pair after hydrolysis. No ratio is inferred.

**Follow the carbon atoms.** Enter `O=C1OCCCC1` as substrate,
`Grignard` as reagent and `C[Mg]I` as partner. The lactone uses two
equivalents: the first opens the ring and the second attacks the new
ketone. Hydronium is tracked for balance but only added at workup.
Under **Reactive sites**, substrate and partner indices each start at
zero. Arrow drawings instead number all fragments together.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("O=C1OCCCC1", "Grignard", second="C[Mg]I", show=False)
print(flow["steps"][["step", "action", "after", "verified"]])
```

For a different use of nitrogen, try `alkylamine/SNAr` with substrate
`Fc1ccc([N+](=O)[O-])cc1` and partner `CCN`. Compare the addition to the
nitro-activated ring with backside substitution at a saturated carbon.
The replay uses a second amine molecule as base. For an aldehyde, try
`CCCC=O` with `secondary amine/H+` and `CNC`: inspect why the iminium
ion loses an alpha proton to form an enamine.

**Compare two chloride capture paths:**

```python
import organic_chemistry_toolkit as octk

for number in (1, 5):
    flow = octk.generate_mechanism(
        "CC1=CCCC=C1", "HCl (kinetic)", path_number=number, show=False
    )
    print(flow["steps"][["path", "rank", "action", "after"]])
```

Here both routes start with the same allylic ion. In path 1, chloride
attacks next to the protonated carbon. In path 5, chloride attacks the
far end while the double bond shifts. Selecting path 5 does not make it
favored. For `HCl/FeCl3` the arrows show net addition without modeling
iron coordination or turnover.

To compare competing reactions, enter `C1=CCCCC1` under **Substrate**,
`HCl` under **Reagent** and `water` under **Solvent**. Click **Predict
reaction**, then **Show mechanisms**. Chloride and water can each attack
the same carbocation. The model lists chlorocyclohexane and cyclohexanol
without picking a winner. A chlorohydrin would require a different chlorine
source. This comparison covers unsubstituted five- to seven-membered
cycloalkenes in aqueous HCl or HBr.

```python
flow = octk.generate_mechanism("C1=CCCCC1", "HCl", "water", show=False)
print(flow["steps"][["path", "action", "after"]])
```

For `primary amine/H+`, try butanal (`CCCC=O`) and methylamine (`CN`)
as **Partner**. Both imine geometries have six steps, including water
loss and acid regeneration. `ICH2ZnI/ether` shows same-face methylene
transfer. `Br2/FeBr3` shows ring attack and restoration of aromaticity
with iron coordination omitted. For `Furan [4+2]`, follow the oxygen
into the bridge. With `MsCl/base` and pyridine, follow the alcohol
oxygen into the mesylate ester.

When a printed scheme joins two branches, check **both intermediates**.
For a sodium alkoxide and a straight-chain alkyl tosylate, choose
**alkoxide/OTs** in **Reactions**. Click **Load example** to try the
pair below, or enter the tosylate as **Substrate**
and the negatively charged alkoxide as **Partner**, omitting sodium.
**Explain selected path** shows the ether oxygen coming from the
alkoxide. The original ester oxygen leaves with the tosylate ion.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism(
    "CCOS(=O)(=O)c1ccc(C)cc1", "alkoxide/OTs",
    second="[O-]CCc1ccccc1", show=False,
)
print(flow["steps"][["action", "after", "verified"]])
```

**Find reaction rows** can read this bracketed layout on selected upright
text PDFs. Check the charge symbols and the aromatic ring. Suggested
preparations from the starting alcohols are separate from the final
coupling. For a condensed vinyl drawing with H₂ and Pd/C, check which
bond points toward you. Hydrogenation can make two substituents identical,
so a stereocenter in the starting material can disappear.

For `C=CC(C)C` with `HCl` or `C=CC(C)(C)C` with `HBr` and no solvent
specified, **Course model** identifies the path through the tertiary
carbocation. Compare it with direct capture. A more stable intermediate
does not by itself tell you which process is faster.

For `C=CC(C)(C)C` with `HBr` in `CH2Cl2`, the adjacent carbon has no H
to migrate. Its three equivalent methyl groups offer the same 1,2 shift
to a tertiary carbocation. Compare direct capture as an alternative.
Leaving the medium blank withholds this preference. In the butanal and
methylamine example, E places the alkyl groups farther apart, but both
imine geometries remain available. See [the evidence](benchmarks/v1110/aldimine_evidence.md).

**Preview bridge (no stereo)** gives connectivity. **Preview bridge perspective**
can suggest configurations when the interrupted rear bond and downward
Br bond are clear. If a grayscale reading supports the connectivity and
two geometry models agree, the reader can fill the upright cage despite
a conflicting single bridgehead tag. Check the perspective before transfer.
Try `Br[C@H]1C[C@H]2CC[C@@H]1C2` with `NaOtBu`
in `tBuOH`. If HX is lost, one site avoids a strained bridgehead double
bond. The cage allows near-syn alignment, so there is no ordinary anti
E2 arrow replay or major-product claim. Read the estimated dihedral angles
in **Competition**: 0° is syn and 180° is anti. These are angles in one
modeled reactant conformation, not measurements of a transition state.

Compare `C1CCC[C@@H]2CCC=C[C@@]12C` with `ICH2ZnI/ether`. In this rigid
trans-fused system the junction methyl crowds one face of the alkene.
The toolkit favors approach from the opposite side as a steric estimate,
while retaining both candidates. It withholds that estimate for cis fusion.

### Working through an exam reaction

In **Reactions**, enter a substrate, choose a reagent, then check the solvent.
Compare the **favored** answer with the full candidate list. Try these examples:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, solvent in [
    ("CC1=CCCCC1", "HBr/ROOR", ""),
    ("C[C@@H](F)[C@@H](Br)c1ccccc1", "KOtBu", "tBuOH"),
    ("C=CC1CCCCC1", "HCl", "CH2Cl2"),
    ("BrCC(C)(C)CCCBr", "NaCN", "DMF"),
    ("CC[C@H](Br)C", "dimethylamine", ""),
    ("Cc1ccc(Br)cc1", "Mg then water", "ether"),
]:
    result = octk.predict_reaction(substrate, reagent, solvent)
    print(reagent, result["favored_groups"], result["candidates"].products.tolist())
```

- **HBr with peroxide:** bromine addition and hydrogen abstraction happen
  separately. Compare four configurations here. Plain HBr follows a different pathway.
- **KOtBu:** align the departing Br opposite the neighboring H. For this
  starting configuration, F and phenyl end up opposite each other (E).
  Use **Show mechanisms** to follow the bond changes.
- **HCl:** shifting a neighboring hydrogen with its bonding electrons gives
  a tertiary carbocation. Direct capture remains possible.
- **NaCN:** compare the two primary bromides. The nearby bulky branch
  obstructs backside attack at one end. Only the first replacement is shown.
- **Dimethylamine:** the first substitution inverts the attacked carbon.
  Nitrogen has four bonds and a positive charge before deprotonation.
- **Mg then water:** inspect the intermediate in the ordered steps. Mg
  insertion happens in dry ether. Water added afterward replaces C–Mg with
  C–H. **Partial** means that arrows show the water quench only. The metal
  insertion is checked as a net change.

### Build a worked exam answer PDF

Run `octk.dashboard("Problems")` and expand
**Worked exam answers**. Add one question at a time:

1. Choose **Problem example → Predict products**, then **Load problem example**.
   Click **Add Problem text**. Give the part a label such as `1A`.
2. Check the substrate drawing, reagent and temperature. Add
   `Request: major product` on its own line. Click **Preview inputs**,
   then **Confirm inputs**. Repeat with **Mechanism steps** as `1B`.
3. Click **Solve reviewed** and switch between answers with **Exam part**.
   Compare the favored pathway with alternatives. Numbered curved arrows
   show verified electron moves where supported. A product can be predicted
   even when its mechanism replay is unavailable.
4. Choose **Build answer PDF → Download worked answers**. Save the file
   before clearing the paper or restarting the kernel.

Repeat the same steps with these **Problem example** choices:

- **Proton NMR** draws an indexed ester and a schematic spectrum. Match
  the six methyl hydrogens to the doublet and the adjacent CH to the septet.
  Two predicted shifts can overlap without the hydrogens being equivalent.
- **Combined spectra** compares structures against entered observations.
  Transcribe peaks from scanned questions and remove unused lines. Check
  peak assignments, conflicts and suggested measurements. A single supplied
  candidate is marked **Limited** because no alternative was compared.
- **Stock to target** accepts `CC=O.CCBr>>CC(O)CC`. Check the intermediate
  and replay of each step. The search uses exact reusable stocks, strict
  stereochemistry, up to three steps and 50 nodes. A miss is inconclusive.

For your own questions, replace the example SMILES and conditions in
**Problem text**. To work directly on a structure, open **Draw & name**,
paste SMILES or draw and click **Use drawing**, then choose **Send to →
Synthesis · Starting material** and click **Send structure**.

In the answer builder, **Use Problem text** replaces the selected inputs;
**Add Problem text** adds another question. Use **Exclude part** to skip one.
Edits clear that part's calculation and the download link. Confirm and
solve again to update the answer.

The key marks unreviewed, excluded and failed
parts. **Calculated** means the model ran. **Limited** flags gaps such as
overlapping acidity ranges, partial mechanism replay or a major-product
request with no supported preference. Free-form essays and arbitrary diagrams still need manual work.
The PDF uses part labels, inputs and generated drawings, not the source pages.

### Working through an exam

In **Problems**, expand **Read molecular drawings**, select **Choose
drawing** and upload the PDF. **Index exam PDF** lists up to 100 pages
with topic hints from selectable text. Choose **Exam page** to jump there.
Scanned pages may only say *inspect page*. For product questions use
**Find reaction rows**. Repeated, aligned two-column layouts with a clear
gutter are read down the left column first. A blank
box may contain a small compound number. Check the drawing and both
lines of conditions before transfer, especially a peroxide below HBr,
a drawn alkoxide with its metal label, or two numbered workup stages.
If the readings conflict, compare the previews with the paper and edit
the SMILES before predicting.

For repeated blank product boxes with **E1, E2, SN1, SN2** printed beside
them, use the full upright page. Confirm the letter, substrate, solvent
and **Row temperature (°C)** before transfer. An empty substrate needs a
manual redraw. In **Worked exam answers**, compare the mechanism choices
with the products. **Limited** can mean both pathways are plausible but
the conditions do not establish which dominates.

Try `CI` with `KOtBu` in `tBuOH`. There is no adjacent carbon to supply
a beta hydrogen, so E2 is impossible. Change the substrate to `CCCCBr`:
backside substitution and elimination now compete. The model checks this
ether pathway for methyl and straight-chain primary bromides and iodides
in tert-butanol. `KCN` uses the cyanide model with the counterion omitted
from the arrows.

Use **Find exam questions** on the current PDF page to list numbered
prompts and supported curved-arrow drawings. Select **Exam question**,
then **Load selected question**. Review **Problem text** and complete any
empty inputs before **Open problem**. A listed prompt is not necessarily
solvable. Scans without selectable text still need manual entry.

Try **Curved arrows: elimination** from **Problem example**, or enter:

```text
Task: arrows
Move: elimination
Structures: C[O-]; CC(Br)C
```

Methoxide takes a hydrogen as the C=C bond forms and bromide leaves.
The three arrows describe one concerted event. The answer includes
propene, methanol and bromide. **Curved arrows: addition** instead follows
a lone pair from hydroxide to trimethylborane. Oxygen becomes neutral
and the four-coordinate boron carries the negative charge. The reader
requires the matching condensed labels, charge and rightward curved
arrows. It cannot infer arbitrary mechanisms from pictures.

For a **Reaction row** showing two adjacent phenyl-bearing centers,
check both solid wedges and both sets of dashes against the redraw.
For hydration, these two examples show how direct capture competes with
a hydride shift, and how attack from either face creates stereoisomers:

```python
import organic_chemistry_toolkit as octk

for alkene in ["C=CC(C)CC", "C=C1CCC2CCCCC2C1"]:
    flow = octk.generate_mechanism(alkene, "H2O/H+", "water", show=False)
    print(flow["candidates"][["products", "rank"]])
    print(flow["steps"][["path", "action", "verified"]])
```

The first example does not assign product ratios. In the second,
the new center is specified while unspecified ring junctions stay open.

For connected boxes, start with the full upright PDF page with selectable
text. **Reaction row** can offer both `BH3` for the first box and
`BH3 then PCC` for the second. Both start from the original terminal
alkene. Check **Ordered steps** for the alcohol before PCC oxidation.
The model assumes isolation and a dry oxidation step. It stops if the
intermediate is ambiguous. A downward `D2O` arrow requires a preformed
alkylmagnesium halide above the arrow, not the earlier alcohol.

```python
import organic_chemistry_toolkit as octk

for substrate, reagent in [
    ("CC1=CCCCC1", "BD3"),
    ("CC(C)CC[Mg]Br", "D2O"),
    (r"C/C=C\C", "Hg(OAc)2 then NaBH4"),
    ("C=CC1CCCC1", "BH3 then PCC"),
]:
    result = octk.predict_reaction(substrate, reagent, solvent="THF")
    print(result["candidates"][["products", "formula", "stereo"]])
```

`[2H]` means deuterium. Try **Product formula** `C7H13DO` for the first
example. With `BD3` followed by alkaline peroxide, D and OH appear on
the same face. Switch products to compare **Product configurations**:
the atom numbers refer to the product drawing. A change of R/S label
alone does not prove spatial inversion. With `D2O`, D replaces the carbon–magnesium bond. For
aqueous alkene oxymercuration followed by reduction, compare both
configurations of 2-butanol. The final reduction need not give a fixed
anti relationship. This last reduction is not replayed with arrows.

**Track a workup.** In **Reactions**, choose `BD3`, enter `CC1=CCCCC1`
in `THF` and click **Predict reaction → Explain selected path**. Follow
one C–D bond through oxidation. The model uses three equivalent alkene
copies to illustrate a trialkylborane. It does not predict which mixture
of boranes forms. Arrow panels hide spectator fragments but keep the full
atom numbers. Water and peroxide in the ledger are reserved for workup.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CC1=CCCCC1", "BD3", "THF", path_number=1, show=False)
print(flow["steps"][["step", "action", "verified"]])
surface = octk.generate_mechanism("CC/C(C)=C(C)/CC", "H2/Pt-C", show=False)
print(*surface["surface_paths"][1], sep="\n")
```

For `H2/Pt-C` or `H2/Pd-C`, the **Surface model** checks net H₂ addition
and product geometry. It does not assign elementary electron-pair arrows
to a metal surface. A request for arrow steps therefore remains **Limited**.
Try `CCC#CCC` with `Hg(OAc)2/H2O` to follow an enol to a ketone. For
`O=C(O)CCC(=O)O` with `P2O5`, inspect how activation lets phosphate leave
instead of hydroxide. Both examples show possible formal paths. Neither
determines the actual catalyst or phosphorus species present.

In **Problems → Problem example**, try **Draw from name**. Load the
example, edit `Name: (R)-3-methylpent-1-ene` and click **Open problem**.
The offline reader supports selected short chains, rings, substituents
and stereo descriptors. Positions in the name start at 1. A missing
configuration stays unspecified. In **Worked exam answers**, check each
lettered name against the PDF before confirming its draft.

For **Configuration** or **Isomer relationship**, enter SMILES instead.
Try `C[C@H](F)CC; C[C@@H](F)CC` for a mirror pair. Drawing indices start
at 0. **Chair flip** compares axial crowding while preserving up and down.
In **Resonance**, try `CC(=O)N` and compare the neutral and charge-separated
drawings. Follow the numbered nitrogen lone pair and carbonyl pi bond.

For a conceptual question, choose **Problem example → Hybridization**,
click **Load problem example**, edit `Structures` and click **Open problem**.
Use one SMILES per entry, separated by semicolons. Also try **Acidity**,
**Carbon classes**, **Resonance**, **Conformation** or **Naming**.
For **Basicity**, try `Nc1ccccc1; CCN`. The stronger base has the higher
conjugate-acid pKa. The model ranks selected nitrogen bases only when
ranges separate. **Carbocation stability** compares simple acyclic alkyl
ions before rearrangement. **Aromaticity** explains how conjugation and
planarity affect electron counting. In **Index → aromaticity**, use
**Draw or recall → Use drawing → Run tool** to keep the sketch and its
double-bond positions. With `return_details` checked, disconnected
structures get separate classifications. SMILES alone do not store
the original layout. For **Resonance**, try `CC(=O)[O-]`
to compare contributors with the same atom numbers.
Carbon classes count directly bonded carbon neighbors. The numbered drawings use
input order starting at zero. Acidity uses approximate donor ranges and
normally leaves overlaps unranked. For a question about ordering methanol,
ethanol, isopropanol and tert-butanol in water, the reader can load all
four condensed labels and explain the aqueous trend. Naming requires an exact offline library match.
These are guided tools: the page index does not supply the structures.

For **Missing reagent and intermediate**, try this in **Problem text**:

```text
Task: synthesis
Structures: C=CCC; ?; CCCC=O
Reagents: ?; PCC
Choices: BH3; HBr
```

Here hydroboration and oxidation give butan-1-ol; PCC converts it to
butanal. A match is relative to the supplied choices. Use `Starts` for a
missing initial molecule or `Partners` for a coupling, with `-` for each
arrow without a partner. `formula:C2H5D` distinguishes D from H.

**Mechanism steps** shows each intermediate and electron transfer. For
curved arrows in **Reactions**, click **Explain selected path**. Compare
two proton transfers with these executable examples:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, solvent in [
    ("CC[Mg]Br", "D2O", "THF"), ("CC#C", "NaNH2", "liquid ammonia")
]:
    flow = octk.generate_mechanism(substrate, reagent, solvent, show=False)
    print(flow["steps"][["action", "arrow_guide", "after"]])
```

The first tracks both deuteriums and shows formal magnesium and OD
fragments. In the second, amide takes the terminal alkyne proton to
form ammonia. These diagrams track electrons, not solution speciation.

See the [frozen Fall 2015 benchmark](benchmarks/v1110/f15_protocol.md)
for the difference between reading a page and solving a supplied reaction.

See [the Fall 2016 retest](benchmarks/v1110/exam_pilot.md#fall-2016-development-retest)
for the difference between automatic results, reviewed structures and
predictions made from supplied structures.

### Protected synthesis

Try `CC(O)CC(=O)OC.C[Mg]Br>>CC(O)CC(C)(C)O` in Problems. Set **Total steps**
to 4 and **Forward levels** to 1 in Retro. Click **Compare routes**.
The alcohol would consume the organometallic reagent. The protected route
masks it, uses the same stock partner twice, then restores the alcohol.
The ketone is a formal intermediate, not a proposed isolation.

```python
import organic_chemistry_toolkit as octk
plan = octk.plan_retrosynthesis(
    "CC(O)CC(C)(C)O", ["CC(O)CC(=O)OC", "C[Mg]Br"],
    max_steps=4, max_nodes=100, forward_depth=1,
    carbon_stock=True, review_competition=True, show=False)
print(plan["steps"][["reaction", "check", "rationale"]])
```

**Can you invert an alcohol without changing its carbon skeleton?** Give
Retro `CC[C@H](O)CCC` as stock and `CC[C@@H](O)CCC` as the target.
Allow three steps and one forward level. Mesylation leaves the C–O bond
intact. Acetate replaces the leaving group from behind. Hydrolysis then
removes the temporary acetyl group. Only the middle step inverts the
carbon. In contrast, PBr₃ followed by backside hydroxide substitution
would invert twice and restore the starting arrangement.

```python
plan = octk.plan_retrosynthesis(
    "CC[C@@H](O)CCC", ["CC[C@H](O)CCC"], max_steps=3,
    max_nodes=12, forward_depth=1, carbon_stock=True, show=False)
print(plan["steps"][["reaction", "conditions", "product"]])
print(plan["routes"][["stock_carbons", "outside_stock"]])
```

All six target carbons come from stock. Change the target to
`CC[C@@H](C#N)CCC` and the nitrile needs one more carbon. With
`stock_only=True` a named reagent can supply it; `carbon_stock=True`
requires that carbon to trace back to inventory too.

The planner can also mask a competing amine for alcohol acylation, or a
carbonyl before making a Grignard reagent for epoxide opening. Review
workup compatibility and possible acyl migration. See [seven new reaction
rules](benchmarks/v1110/families.md) and the [stock checks](benchmarks/v1110/challenges.md).

### Following stereochemistry through a cyclic ketone synthesis

In **Retro**, try 1-ethylcyclohexene (`CCC1=CCCCC1`) as stock. Hydroboration
and oxidative workup give two possible trans alcohols. PCC oxidation removes
the stereocenter at the alcohol carbon, but the neighboring center remains.
The planner checks the actual alcohol from each face before accepting a ketone.

```python
plan = octk.plan_retrosynthesis(
    "CC[C@H]1CCCCC1=O", ["CCC1=CCCCC1"], max_steps=2,
    forward_depth=0, carbon_stock=True, show=False)
print(plan["steps"][["reaction", "forward_product", "other_products"]])
```

Finding one requested configuration does not mean it forms selectively.
For an unspecified target (`CCC1CCCCC1=O`), **Allow extra final stereo**
(`allow_target_variants=True`) lets you review both variants. Carbon indices
refer to each `forward_product`; variants are separate from exact matches.

### Coupling partners and competing products

In **Retro → Compare routes**, load **Couple an aryl iodide**. The planner
checks the iodine-bearing structure in your stock even when the reverse rule
suggests a bromide. Try **Prepare a boronate partner** to make an aryl
pinacol boronate (Bpin) before joining two rings. This route requires the
diboron reagent in stock. The toolkit can also model hydrolysis of an aryl
Bpin ester to its boronic acid.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "COc1ccc(-c2ccccc2)cc1", ["COc1ccc(I)cc1", "OB(O)c1ccccc1"],
    max_steps=1, forward_depth=0, carbon_stock=True, show=False,
    prioritize_selectivity=True, review_competition=True,
)
print(plan["competition"][["reaction", "exact_match", "preference", "alternative_sets"]])
```

Under **Search limits & strategy**, **Review competing products** replays
each displayed step. Co-products form together; alternative sets represent
other possible outcomes. **Unranked** means there is no preference evidence.
**Prefer fewer competing steps** sorts the routes found by disfavored steps
and then steps with alternatives, after stereo and stock checks. This favors
routes with fewer *modeled* conflicts; missing alternatives can reflect
limited template coverage. It does not estimate yield.

### More examples

- **Share an intermediate** makes ethanol once, reserves some, and converts
  another portion to acetic acid. `uses` counts input slots; `stage` and
  `longest_branch` describe dependencies, not quantities or reaction times.
- **Mask before metal insertion** protects an aldehyde before preparing
  the organometallic partner. **Retain a ketone** uses a temporary ketal
  during ester reduction. Check the workup and competing sites.
- **Inspect a competing site** shows a possible but disfavored bromination.
  Turn on **Skip disfavored steps** to remove it. Unranked products remain
  eligible. `other_products` shows alternative outcomes of the same template.
- **Solve puzzle** now shows `inferences` for each blank. Here both
  reagents lead to the same intermediate, so only the reagent is ambiguous:

```python
puzzle = octk.solve_synthesis_puzzle(
    ["CC=O", "?", "CC(=O)O"], ["?", "Jones"], choices=["LiAlH4", "NaBH4"]
)
print(puzzle["inferences"])
```

For ring synthesis, carbon tracing and local AI review, see the
[worked examples](tools/RETROSYNTHESIS.md#autonomous-synthesis-in-v160).

## Draw mechanisms and investigate an unknown (1.4.0+)

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CC(Br)CC", "NaOEt", temperature=80)
print(flow["steps"][["path", "action", "after", "verified"]])

fit = octk.solve_spectra(
    "C4H8O2",
    h_nmr=[(1.25, "triplet", 3), (2.05, "singlet", 3), (4.12, "quartet", 2)],
    c_nmr=[14, 21, 60, 171], ir=[1740], show=True,
)
print(fit["leaders"], fit["status"])
print(fit["assignments"])
```

Each path is an alternative. Follow the numbered arrows within one path.
The generator covers selected halide and sulfonate substitutions and eliminations,
polar HBr addition, tertiary alcohol substitution with HBr, acid hydration and
imine/enamine hydrolysis. Try `octk.generate_mechanism("CC=NC", "H3O+")`.
It checks atoms, charge, electrons
and the predicted product. These checks cannot establish a reaction rate.
Use `show=False` for tables alone.

In **Index → generate_mechanism**, select **NaCN** to load a locked
two-ring example. Compare the two paths. In the favored path cyanide attacks
carbon 10 from behind. The oxygen stays on carbon 9 and picks up a proton
during workup. Both new substituents point along the chair axis, one up
and one down (trans-diaxial). The attacked carbon inverts in space even
though its R/S label stays the same.

```python
ring = "C[C@@]12CCCC[C@H]1CC[C@@H]3[C@H]2O3"
flow = octk.generate_mechanism(ring, "NaCN", show=False)
print(flow["steps"][["path", "rank", "action", "verified"]])
```

Try `C[C@H]1[C@H](CC)O1` instead. Both opening paths can be verified,
but this flexible substrate has no locked chair to choose between them.
You can also use **NaN3** to follow azide attack.

### Follow a Wittig reaction

In **Index → predict_reaction**, select **Wittig** and run the example.
The two carbons that form the new double bond come from the aldehyde and
the ylide. This simple alkyl ylide usually favors Z under salt-free conditions.
To compare both drawings with a synthesis target, open **Index → reaction_outcomes**
and enter the same `name`, `reaction` and `second` shown here:

```python
ylide = "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"
step = octk.reaction_outcomes(name="CC=O", reaction="Wittig reaction", second=ylide)
print(step["outcomes"])
print(octk.predict_reaction("CC=O", "Wittig", second=ylide)["favored"])
```

`C/C=C/C` is E and `C/C=C\C` is Z. `CC=CC` leaves geometry open so you can
replay a target drawn without stereochemistry. It is not a third isomer.
Each product group includes phosphine oxide. For a guided route, use
`select={1: r"C/C=C\C"}` in `multistep_synthesis` to carry the Z alkene
into the next step. Selecting a drawing does not establish a preference.

### Interpret the example spectrum

The example spectrum favors ethyl acetate. Lower penalties mean fewer or
smaller mismatches. Automatic search covers acyclic C/H/O structures with
at most seven heavy atoms, two oxygens, one double bond and no O–O bond.
For two degrees of unsaturation, the toolkit searches up to six C/O atoms
(at most two oxygens): two double bonds, a triple bond, or a ring and a
double bond. Bicyclic structures are excluded. The toolkit also searches
saturated acyclic monoamines (up to six carbons), small neutral structures
with one trivalent N and at most one O (up to six heavy atoms for 0–1 degree
of unsaturation, five for two; no bicyclic structures or zwitterions),
haloalkanes (up to five carbons and three halogens), and one or two separate
benzene rings with up to four additional C/O atoms, at most two O and at
most one extra double bond. Check `scope`: the assumed ring systems exclude
other possible isomers. For other structures pass `candidates` as a list of SMILES.
Check `leaders` for ties and `assignments` for conflicting evidence.
Both tools have editable forms under Dashboard → Index.

### From a spectrum image to an unknown

Restart the notebook kernel and run `import organic_chemistry_toolkit as octk`
then `octk.dashboard("Spectroscopy")`. Try this offline example:

1. **Read image → Try carbon example → Extract peaks**. Check the markers
   against the drawing. Expect 171, 60, 21 and 14 ppm. Correct any positions
   in **Reviewed peaks**, then **Send to unknowns**. This starts a blank
   investigation unless you opt to keep other evidence.
2. Enter `88.05243` in **Neutral exact mass (Da)**. Click **Find CHNO formulas**
   then **Use formula** for C₄H₈O₂. Check the element limits and mass tolerance.
   An ion's m/z is not automatically the neutral mass.
3. Enter these **¹H peaks** (ppm, splitting, absolute proton count):

   ```text
   1.25 t 3
   2.05 s 3
   4.12 q 2
   ```

4. Click **Compare structures**. Ethyl acetate leads this bounded search:
   the triplet and quartet suggest an ethyl group, the downfield quartet
   suggests CH₂ bonded to oxygen, and the singlet fits an acetyl methyl.
   Read **Evidence and next checks** for conflicts and ways to distinguish
   alternatives. Ties and missing candidates can prevent identification.

For your own PNG, JPEG or PDF, select a page and **Preview file**. Choose
the image type and try **Read horizontal axis**. Check that the pink edges
line up with the reported ticks. On slightly distorted scans the reader
interpolates between recognized ticks. Editing a horizontal endpoint
switches back to two-point calibration. If needed, set both edges and tick values
manually, even if the numbers decrease to the right. Set the vertical crop
to isolate one linear plot and exclude labels. Leave the original image
intact so the reader can still inspect the numbers below the plot.
Use downward peaks for IR transmittance. If a faint printed curve breaks into
dots, try **Thin scanned IR trace** and check the positions against printed
labels. This bridges small gaps but can suppress narrow lines or pick up dust.
Changing calibration resets edits.
For faint or broken lines try **Ink contrast** around `75` (smaller values
retain fainter ink; `0` restores automatic detection). This can also pick
up text, so inspect the marked image. The horizontal reader only covers
the outermost recognized labels. Look for peaks beyond them.
To include those peaks on a straight scale, set the horizontal crop first,
check **Keep my horizontal crop**, then click **Read horizontal axis**.
Positions beyond the ticks are extrapolated (up to 20% of the axis span).

**Warped NMR scan or several plots on one page?** Set the two horizontal
edges and their ppm values, high to low. End the vertical crop just above
the printed axis. Click **Find intermediate ticks** to follow the rule
below that panel. It estimates a regular ppm grid from the edges and tick
count, without reading the numbers. Check the pink marks and the proposed
ppm values against the print. Correct **Interior ticks** as needed: one
`pixel ppm` pair per line, in left-to-right order, excluding endpoints.
Use pixels from the full page. Clear this field to return to linear mapping.
For practice click **Try carbon example → Find intermediate ticks**:
`250 160` means pixel 250 marks 160 ppm. Then click **Extract peaks**.

**IR units:** Choose the printed unit yourself. For a wavelength axis
select **µm** or **nm** and enter the tick values as printed. The reader
converts each position to cm⁻¹ after locating it. Near-IR peaks outside
400–4000 cm⁻¹ are available as CSV but do not transfer to mid-IR tools.
If spacing changes at a printed tick, choose **Read split IR scale (cm⁻¹)**
before **Read horizontal axis**. Leave crop extrapolation off. Check the
junction and endpoints. The reader needs three labelled intervals per side.
If it fails, uncheck split mode, read one linear section at a time and save
the first list before changing the crop.
Check missed peaks, grid lines and solvent signals. EI positions go only
to **Overlay**. The reader does not interpret question text.

**¹H review:** After **Extract peaks**, choose the solvent, optionally
flag water, then click **Suggest groups**. For apparent J estimates enter
the proton frequency in MHz first (0 means unknown). At 400 MHz a 0.0175 ppm
spacing corresponds to 7 Hz. A tentative `dd` can also be two doublets;
unresolved or overlapping lines may have no estimate. Inspect the individual line
positions and printed relative areas. Nearby lines can belong to different
signals; try a smaller maximum gap if they merge. Printed brackets keep
their lines together, so turn off **Read printed integrals** to split a
bracket. Check an omitted group
to keep it when an analyte may overlap solvent. **Restore raw lines**
returns to the original detections.

If a known 2 H reference has area 1.92, set **Area per 1 H** to `0.96`.
Click **Use selected groups**. This replaces the draft, proposing integer
counts only within 0.2 H. With this scale a printed area of 2.30 remains
unresolved. `7.28 d ?` means the count needs review; `7.28 ? 2` means
the splitting is unknown. **Overlay** needs only positions; **Send to
unknowns** requires a positive count for each retained group. Verify
all counts and splitting against the original. Peak heights aren't areas.

Optional: [fit a local extended V2 model](benchmarks/v1110/shifts.md) for
rare carbon environments. In Overlay click **Load extended V2** when the
file is detected, or enter its path and choose **V2 pooled**. A `local v2 pooled
shell` estimate uses related sites without a solvent correction.

In **Overlay**, click **Compare positions**, then choose a predicted line
or atom to highlight its partners. These are proposed assignments. Leave
the model path blank for rules, or use a [locally trained V2 JSON](benchmarks/v190/shifts.md)
and choose **V2 pooled** or a solvent. Check `method` for fallbacks. The
optional model improved average held-out errors but performed worse on the
small D₂O handbook example; CH₂ pairs have no stereospecific shift labels.

For setup issues use **Settings → Check installation** or, from a checkout,
`python tools/check_install.py` with your notebook interpreter. The optional
`--probe-fmcs` switch tests the extension in a separate process.

### Interactive spectroscopy

Restart your notebook kernel after updating. Open the **Spectra** tab or run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("Spectra")
```

1. In **Compare unknowns**, try the ester investigation. Click **Compare
   structures**. Select **Assignment** to highlight a peak and the proposed
   atoms. Switch **Inspect structure** to compare a runner-up. Lower penalties
   mean fewer discrepancies under the model, not higher measured probabilities.
2. Try **DEPT-135**. Remove `-` and compare again: both alcohols fit the
   65 ppm observation. Restore the minus sign to favor the CH₂ site in
   propan-1-ol. `+` means CH or CH₃, `0` means absent in DEPT, and `?` means
   you did not check. Keep **Allow partial NMR lists** on for this single peak.
3. For your own problem choose **Blank investigation**. Enter a formula for
   bounded search or paste candidate SMILES, one per line. For candidates
   with different formulas leave the formula blank. You can also send a
   drawing from **Draw → Spectroscopy · Add candidate**.
4. **Peak viewer** takes two pasted CSV or tab-separated columns: position
   and positive intensity. **Use peak list** replaces the chosen NMR or IR
   list. For ¹H use absolute proton integrals, not line heights. Edit `?` to
   enter known splitting. Re-enter cross-peaks after replacing an NMR list.
   MS is view-only here; the comparison field takes **neutral monoisotopic
   mass in Da**, not an adduct m/z. Switching spectra preserves separate
   inputs. The viewer does not extract peaks from images.
5. Use **Download assignments** for the displayed candidates or **Reproduce
   in Python** to save your inputs. **Predict this structure** opens the
   original structure-based tools, including DEPT, COSY, HSQC and HMBC.

**Seeing ¹H splitting:** Open **Spectra → Peak viewer → 1H**. Try the
ethyl acetate example. Enter `ppm,H count,splitting`, e.g. `1.25,3,t`.
The triplet has a 1:2:1 pattern and the quartet has a 1:3:3:1 pattern.
Choose **Highlight row → Plot peaks** to include that resolved signal
in the expanded views. Each expansion has its own vertical scale.
The example uses illustrative couplings of 7 Hz (and 2 Hz for compound
patterns like `dd`). Two-column rows have unknown splitting. **Use peak
list** carries known splitting into the comparison. For a structure, choose
**Predict from structure → ¹H NMR · drawing + shifts**.

![Ethyl acetate splitting](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/ethyl-acetate-splitting.png)

**Reading an IR trace:** In **Spectra → Peak viewer**, select **IR**.
Ethanol loads automatically. Compare its broad O–H trough with the sharper
C=O trough in **2-Butanone → Load IR example**. The horizontal scale
expands below 2000 cm⁻¹. Absorption lowers percent transmittance.
For another molecule try `octk.ir_spectrum("CCO")` or **Predict from
structure → IR spectrum**.

![Illustrative ethanol IR spectrum](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/ethanol-ir.png)

- **Peak list** accepts wavenumber (400–4000 cm⁻¹), positive relative
  absorbance and optionally full width at half maximum in cm⁻¹. For
  example, `3370,87,325` gives a broad band. Two-column inputs use a
  width of 22 cm⁻¹. The viewer combines overlapping bands into a simulated
  curve; heights and fingerprint details are illustrative.
- **Measured trace (%T)** accepts wavenumber and percent transmittance
  from 0 to 100. The viewer connects these points without rescaling or
  broadening them. Only resolved peak lists can transfer to the solver.

Peak numbers start at **1 in input order**, independently for proton and
carbon lists. `COSY 1 3` links two proton signals. `HSQC 1 1` links the
first proton to the first carbon; HMBC tests two- or three-bond H–C paths.
Atom numbers start at **0** in the returned SMILES. One possible assignment
is shown. A `limited` result means the cross-peak search reached its bound
or several aromatic groupings were possible with cross-peaks.

```python
fit = octk.solve_spectra(
    "C4H8O2", [(1.25, "t", 3), (2.05, "s", 3), (4.12, "q", 2)],
    [14, 21, 60, 171], [1740], candidates=["CCOC(C)=O", "CCC(=O)OC"],
    dept135=[1, 1, -1, 0],
    correlations=[("COSY", 1, 3), ("HSQC", 1, 1), ("HMBC", 2, 4)],
)
print(fit["leaders"], fit["assignments"])
print(octk.solve_spectra(candidates=["CCCl", "CCCCl", "CC(Cl)C"],
                         mass=78.023628, ppm=5)["leaders"])
```

**Unlisted is different from absent.** In the CHMB42 alcohol investigation
first compare only the positive IR bands. If you inspected the terminal
alkene pattern and could not see it, choose it under **Checked absent**.
The potential conflict counts against the unsaturated alcohol. Weak or
overlapping bands can be missed, so this does not exclude it.

```python
bands = [3320, 2950, 1050]
print(octk.ir_compare(bands, "C=CCCO", absent=["terminal_alkene"])["conflicts"])
print(octk.solve_spectra(ir=bands, candidates=["C=CCCO", "CCCCO"],
                         absent=["terminal_alkene"])["leaders"])
```

Other keys are `aromatic` (benzene ring pattern), `carbonyl`, `broad_oh`,
`nitrile`, `terminal_alkyne`, `aldehyde_ch` and `nh`. For a positive-band
match, `ir_compare` reports possible structural sites under `sites`.

**Resolved coupling:** in **Index → predict_h_nmr**, uncheck `equal_j`.
Enter each measured `(atom, atom, J in Hz)` once. Use adjacent atoms that
bear the coupled protons. Include all resolved partners of each listed
site. The supplied values replace the usual splitting at those sites.

```python
enol = r"CC(=O)SC/C=C\O"
print(octk.predict_h_nmr(enol))
print(octk.predict_h_nmr(enol, couplings=[(4, 5, 8), (5, 6, 6), (6, 7, 6)]))
```

The enol OH normally appears as `exchange` here. With the supplied coupling
it becomes a doublet. Two equal 6 Hz couplings at atom 6 give an apparent
triplet. These are first-order interpretations of measured data.

### Try a spectrum with overlapping peaks

```python
import organic_chemistry_toolkit as octk

peaks = [(7.2, "m", 5), (4.15, "exchange", 1), (3.7, "t", 2), (2.7, "t", 2)]
fit = octk.solve_spectra("C8H10O", peaks, [140.2, 128.4, 127.9, 125.7, 68.5, 44.6], [3350, 1600])
print(fit["scope"], fit["searched"], fit["leaders"])
print(octk.mass_spec("COCCCC", fragments=True)["fragments"])
print(octk.aromaticity("C1=CC=C1", return_details=True)["classification"])
print(octk.compare_acidity(["CC=O", "CC(C)=O", "CC(=O)CC(C)=O", "CCC#N", "CC"]))
```

The single 5H multiplet can cover several aromatic sites in 2-phenylethanol.
The solver also tries grouping up to eight aromatic environments into multiple
unresolved multiplets when the total integration agrees. `envelope_partitions`
counts possible groupings. The mass table shows possible electron-ionization
cuts, not measured intensities. Aromaticity details explain simple ring cases;
the drawing still uses RDKit flags. Compare acidity by looking for the lowest
midpoint, allowing for solvent effects and overlapping ranges.

## Compare competing reactions (1.2.0+)

### Read conditions and evidence

In **Reactions → Predict**, enter the solvent present during the reaction.
For example, `THF/H2O` means water is present from the start. It can consume
a Grignard reagent. Give a later aqueous workup as a separate reagent stage.
Open **Conditions and evidence** to inspect the interpretation. The solvent
field also accepts comma-separated time (`30 min`, `2 h`) and concentration
(`0.25 M`, `50 mM`). These are recorded, not used to estimate conversion.

```python
import organic_chemistry_toolkit as octk

wet = octk.predict_reaction("CCC=O", "CH3MgBr", solvent="THF/H2O")
print(wet["status"], wet["reactivity"]["blocked"])
flow = octk.generate_mechanism("CCCC=C", "Br2", "water, 30 min", show=False)
print(flow["context"], flow["evidence"]["outcome"])
print(flow["steps"][["action", "independent_electrons"]])
```

`context` records the resolved medium, normalized components, temperature
in °C and reagent stages. `protic=None` means unknown. `evidence` describes
the rule-based outcome and endpoint checks. **No prediction** may mean an
incompatible medium, unresolved mixture or unsupported chemistry. It does
not establish that the starting material is recovered. For example, the
engine withholds ordinary substitution at the ring carbon of `BrC1CC1`
but permits attack on the external carbon of `BrCC1CC1`.

For `plan_retrosynthesis(..., review_competition=True)`, compare the
`competition` table's `alternative_sets` (one template) with
`condition_alternatives` (supported planner-selected base or nucleophile).
Check `condition_review` first: an empty tuple can mean no evaluation.
An ethoxide elimination can compete with ether formation.

`octk.competing_reactions(60, 70, -15, -25, T=298.15)` takes **supplied**
Arrhenius activation energies followed by standard reaction Gibbs energies
in kJ/mol and temperature in kelvin. It returns initial rate shares for equal
prefactors and common rate-law terms, and ideal equilibrium fractions if the
products interconvert. The two plots use separate energy scales. Neither
limit predicts an isolated yield.

In **Predict reaction**, try `c1ccccc1CC(Br)c1ccccc1` with `NaOEt` at
80 °C. Rotation lets either hydrogen on the adjacent CH₂ align opposite
the departing bromide. The two paths give E and Z stilbene. The model
can favor elimination over substitution without choosing between E and Z.
For this flexible diaryl pattern, `reaction_outcomes` also returns both
geometries for alcohol dehydration and sulfonate elimination. For ordinary
2-bromobutane, `geometry_options` still contains illustrative drawings only.

For **2-butanol**, enter `CC(O)CC` in **Predict reaction**, select
`H3PO4/heat` or `H2SO4/heat`, and turn on **Compare stereochemistry**.
Choose a product and click **Explain selected path**. You can follow the
loss of water and the formation of 1-butene, E-2-butene or Z-2-butene.
The direct model does not choose between E and Z or simulate rearrangement.

```python
import organic_chemistry_toolkit as octk

result = octk.reaction_outcomes("CC(O)CC", "alcohol dehydration")
print(result["product_outcomes"])  # Three distinct alkenes
print(result["major_outcomes"])    # Both geometries at the favored position
```

The named template compares alkene substitution. Its full `outcomes` list
also contains `CC=CC` so a route can match a drawing with no geometry
specified. That drawing is not a fourth product.

Terminal alkyne rules that assume an implicit hydrogen skip a carbon
directly bonded to `[2H]` (deuterium). An unlabelled end can still react.
This is a limit of isotope tracking, not a prediction of inertness.

If the installed version is older, run `python -m pip install ".[dashboard]"` from the
current source folder. In Jupyter, use `octk.dashboard("predict_reaction")`.
Changing the reagent loads an editable example. In regular Python:

```python
import organic_chemistry_toolkit as octk

for base in ("KOtBu", "NaOEt"):
    result = octk.predict_reaction("CC(Br)CC", base, temperature=80)
    print(base, result["status"], result["favored"])
    print(result["candidates"][["mechanism", "products", "rank"]])

print(octk.reagent_reference("hydride"))
print(octk.stereochemical_pathway("C[C@@H](Br)CO", ["halide to nitrile"]))
print(octk.combustion_analysis(0.46069, 0.8802, 0.54045, 46.07))
print(octk.balance_reaction(["CCO", "O=O"], ["O=C=O", "O"]))
```

Each row is a candidate pathway. `favored` is `None` for unresolved cases and ties;
inspect `favored_groups`, `notes` and the candidate table. Conditions apply to
specific profiles only. A graph match doesn't establish yield or an exclusive product.
`balance_reaction` expects a complete list of species, including byproducts.

### CHMB41 examples

In **Predict reaction**, select `NaSMe` or `NaSPh` for thiolate displacement,
`MeOH` or `EtOH` for solvent capture, `NaOCl/AcOH` for controlled alcohol
oxidation, or `Hg(OAc)2/MeOH/NaBH4` for methoxymercuration. For dienes try
`HCl` or `HBr` first. Choose the separate `(thermodynamic)` profile only
when the question assumes equilibrium. It compares substitution of the
remaining double bond, and can leave ties.

```python
import organic_chemistry_toolkit as octk

print(octk.compare_acidity(["ClCC(=O)O", "ClCCC(=O)O", "ClCCCC(=O)O"]))
print(octk.predict_reaction("C=CC=C", "HBr (thermodynamic)")["favored"])
for substrate, reagent in [("CC(Br)C(C)C", "EtOH"), ("OCCCC=C", "Br2")]:
    result = octk.generate_mechanism(substrate, reagent, show=False)
    print(result["status"], result["steps"][["path", "step", "action", "after"]])
```

Use **Generate mechanism** to see arrows. A `partial` result means some
candidate paths could not be replayed. For example, the `Br2` arrow model
shows a tethered alcohol closing a ring, while ordinary dibromination is
listed separately as a possible product.

### Compare reaction paths

In **Index → generate_mechanism**, select the reagent first, then enter
`C=C(C)C`. With **HBr**, a proton adds first. With **HBr/ROOR**, a bromine
radical adds first, leaving a more substituted carbon radical on the favored
path. Each fishhook moves **one** electron. The second step regenerates the
bromine radical. This example starts after initiation.

```python
import organic_chemistry_toolkit as octk

for reagent in ("HBr", "HBr/ROOR"):
    r = octk.generate_mechanism("C=C(C)C", reagent, show=False)
    print(r["candidates"][["products", "rank"]])
    print(r["steps"][["path", "action", "electrons_per_arrow", "verified"]])
```

Try `CC(C)C=C` with **HCl**. Compare direct chloride capture with a hydride
shift: a neighboring hydrogen moves with its bonding electrons. Both paths
can balance, so a verified endpoint alone cannot tell you which dominates.

### Compare aldol products

Open **Index → reaction_outcomes**. Choose `aldol addition`, enter `CCC=O`
and `CC=O` as **second**, then check **enumerate_faces**.

```python
aldol = octk.reaction_outcomes("CCC=O", "aldol addition", "CC=O", enumerate_faces=True)
for row in aldol["ranked_outcomes"]:
    print(row["aldol_relative"], row["products"])
print(octk.reaction_outcomes("CC(=O)CC(O)C", "aldol dehydration")["outcomes"])
```

The alpha substituent and beta OH point to the same side in a **syn**
zigzag drawing and opposite sides in an **anti** drawing. You should see
two of each. `None` is the unspecified drawing, not a fifth isomer. The
reacting carbon becomes planar in the enolate, so its starting configuration
does not establish which face will react. `explain_product` accepts the
same checkbox. Dehydration can give E and Z drawings plus an unspecified
one for targets that ask only for connectivity.

For `Claisen rearrangement`, clear **second** and enter
`C=C(OCC)OC(C(C)C)C=C(C)C`. Compare `geometry_options` with the box
unchecked and the explicit products with it checked. Here the chair model
suggests E (`claisen_tendency`), without excluding Z.

### Compare ketone faces

In **Index → generate_mechanism**, choose **NaBH4**, enter `CCC(C)=O`
(butan-2-one) and check **enumerate_faces**. Hydride can approach either
side of the flat carbonyl. Follow each path through protonation: the two
alcohols are mirror images. Neither is favored under these achiral conditions.

```python
paths = octk.generate_mechanism("CCC(C)=O", "NaBH4", enumerate_faces=True, show=False)
print(paths["candidates"][["hydride_face", "products", "rank"]])
print(paths["steps"][["path", "action", "verified"]])
```

Re and Si name the two faces. In this example incoming H has the lowest
priority, so Re attack gives S and Si attack gives R. Other incoming groups
can change that relationship. Uncheck the box to see a single drawing with
unspecified stereochemistry. `predict_reaction` and `reaction_outcomes`
also accept `enumerate_faces=True`.

For a carbon donor, open **Reactions → Predict**. Enter `CC[Mg]Br` as
the substrate, leave Partner blank, type `1) pentan-2-one in THF 2) H3O+`
and select **Compare stereochemistry**. The two products differ at the
former carbonyl carbon. Putting water in the first stage instead would
quench the donor. An unspecified remote center stays unspecified.

```python
addition = octk.predict_reaction("CC[Mg]Br", "1) pentan-2-one in THF 2) H3O+",
                                 enumerate_faces=True)
print(addition["candidates"].products)
bracket = octk.generate_mechanism("COC(=O)[CH-]C(=O)OC", "butanal",
                                  enumerate_faces=True, show=False)
print(bracket["steps"][["path", "mapped_after"]])
```

The malonate example stops at the charged alkoxide: no proton donor
was supplied. For net products, try `CCC(C(=O)O)C(=O)O` with `heat`
and look for carbon dioxide alongside the remaining acid. With
`C1CCCN1C1=CCCCC1` and `butanoyl chloride then hot aqueous acid`,
each diketone drawing goes with a protonated amine. The toolkit does
not rank this branch against competing acylation pathways.

Now try `CCCCC(=O)[C@@H](Cl)CC`. The existing stereocentre makes the two
paths different even with the box unchecked. The polar Felkin–Anh model
favors Re attack here. Change `@@` to `@` and compare. For a free alcohol
that can direct hydride delivery, try `O=C1[C@H](C)[C@@H](CC)[C@H](CO)C1`.
These preferences are limited to simple substrate patterns. Arrow verification
checks the transfers and final structure, not the preference.

### Try the textbook checks

```python
import organic_chemistry_toolkit as octk

fit = octk.solve_spectra("C4H6O2", c_nmr=[178, 86, 40, 27], ir=[1770])
print(fit["searched"], fit["leaders"], fit["status"])
print(octk.structure_name("O=C(O)CCCCC(=O)O")["name"])
steps = octk.generate_mechanism("O=C1CCC1", "NaBH4", show=False)["steps"]
print(steps[["action", "after", "verified"]])
print(octk.predict_reaction("CCC#CC", "HBr")["candidates"])
```

In **Solve spectra**, clear the proton list for this example. Inspect the
carbon assignments and the IR band before accepting the lactone. In **Generate
mechanism**, choose `NaBH4` or `LiAlH4` for an aldehyde or ketone. The second
step represents later workup. In **Predict reaction**, `HBr` on an alkyne
models one addition; inspect alternative positions and unspecified geometry.

See the [textbook benchmark](benchmarks/textbooks/README.md) for paired
results, additional challenges and the Clayden problem coverage index.
V1.7.1 has executable checks for **443 of 444** numbered manual
problems across chapters 2–42. A check may cover just one part, such as the
balance of a supplied equation. This is coverage, not an exam score.

Choose **Index → hybridization**, type `C=C=C`
and enable **return_details**. The central carbon uses linear sp orbitals;
both ends are trigonal planar sp². These are ideal arrangements, not measured angles.

```python
print(octk.hybridization("C=C=C", return_details=True)["atoms"])
octk.functional_groups("OC1OCCC1")  # hemiacetal: OH and OR on the same carbon
octk.reactive_sites("CC(=[NH2+])C")  # look for the electrophilic carbon
print(octk.predict_h_nmr("O=C1C=CC(C)(C)C1"))  # two distinct vinyl doublets
```

For chapters 7–12, open **Index → conjugation** and leave **return_details**
on. The two lists below are separate groups of connected atoms, numbered
from zero. Try **tautomers** next: the list shows possible drawings, not
which form is most abundant.

```python
print(octk.conjugation("C=CC=CCCC=CC=O", return_details=True)["systems"])
print(octk.tautomers("O=c1cccc[nH]1", return_details=True)["smiles"])
print(octk.aromaticity("c1ccc2[nH]ccc2c1", return_details=True)["reason"])
print(octk.compare_acidity(["Oc1ccccc1", "Oc1ccc([N+](=O)[O-])cc1"]))
print(octk.predict_c_nmr("O=C1C=C([O-])CC(C)(C)C1"))
result = octk.predict_reaction("O=C1OCCCC1", "Grignard", second="C[Mg]I")
print(result["candidates"][["products", "changes"]])
```

The nitro group stabilizes the phenoxide; treat the pKa ranges as rough
estimates. Look for five carbon environments in the symmetric enolate.
Equivalent sites can have broad shift ranges. In **Predict reaction**, the
lactone example opens the ring, adds the same carbon donor twice and gives
a diol after workup. The intermediate in `changes` is a keto alkoxide.

**Acids with more than one pKa.** In **Index → acid_base**, enter `H2SO4`
in the **pKa** field and `2` in **pH**. The plot shows all three forms
together. At pH 2, bisulfate and sulfate are almost equally abundant.
The preset uses approximate aqueous pKas of −3 and 1.99. This ideal model
does not account for concentrated solutions. For another acid, enter
successive pKas in increasing order, one per proton lost.

```python
import organic_chemistry_toolkit as octk

sulfuric = octk.acid_base("H2SO4", pH=2)
print(sulfuric["HSO4-"])  # percentage of bisulfate
octk.acid_base([2.15, 7.20, 12.35], pH=7.20)  # phosphoric acid
octk.acid_base(4.76, pH=5)  # one pKa also works
```

For chapters 13–18, open **Index → optical_rotation**. Enter the specific
rotation from a reference, the cell length in decimetres and concentration
in **g/mL**. A 2 dm cell with the example solution gives −12°. Halve the
concentration and run again: the rotation becomes −6° under the linear model.
Keep solvent, temperature and wavelength fixed. The sign cannot be inferred
from an R or S label.

```python
print(octk.optical_rotation(-60, 2, 0.1))
print(octk.chirality("N[C@@H](CS)C(=O)O", return_details=True)["centres"])
forms = octk.stereoisomers("CC(O)C(O)C", return_details=True)
print(forms["enantiomer_pairs"], forms["self_mirrors"])
print(octk.predict_h_nmr("CCCC[N+](=O)[O-]", equal_j=True))
```

The diol has one mirror-image pair and one structure identical to its mirror.
For nitrobutane, enable `equal_j` only when the neighbouring proton couplings
are approximately equal. Switch it off to see the more cautious multiplets.
In **chair_analysis**, disabling `require_pair` allows a single sampled chair
to be inspected; its reference energy cannot tell you the cost of a ring flip.

For chapters 19–24, choose **Index → generate_mechanism**, enter `O=C1C=CCC1`
and `NaBH4`, and compare the two paths. Direct attack changes the carbonyl
to an alcohol. Conjugate attack changes the carbon–carbon double bond and
leaves a ketone after workup. The paths are unranked.

```python
paths = octk.generate_mechanism("O=C1C=CCC1", "NaBH4", show=False)
print(paths["steps"][["path", "action", "verified"]])
print(octk.reaction_outcomes("Clc1ccncc1", "SNAr amination")["outcomes"])
print(octk.predict_reaction("COc1ccccc1", "Na/NH3")["candidates"].products)
```

Compare 4-chloropyridine with `Clc1cccnc1` (3-chloropyridine). Only the
first has the ring nitrogen positioned to activate this substitution in
the model. The Birch example assumes a proton donor and keeps the methoxy
group on a double bond.

In **Index → reaction_outcomes**, compare the two Peterson eliminations.
Use the same starting structure for both. Under basic conditions the groups
leave from the same side (syn); under acidic conditions they leave from
opposite sides (anti). For this example the products are Z and E, respectively.

```python
substrate = "C[C@@H]([Si](C)(C)C)[C@@H](O)C"
for medium in ("basic", "acidic"):
    print(octk.reaction_outcomes(substrate, f"{medium} Peterson elimination")["outcomes"])
```

Reverse just one `@@` to `@` and the results switch. Leave either centre
unspecified and the toolkit leaves the alkene geometry open.

For a **Beckmann rearrangement**, locate the group across the C=N bond
from oxygen. That group moves from carbon to nitrogen. Change the slash
direction below to switch the migrating group. Without geometry the model
shows both possibilities. The ring example expands a six-membered ketoxime
to a seven-membered cyclic amide.

```python
for oxime in ("C/C(=N/O)c1ccccc1", r"C/C(=N\O)c1ccccc1", "ON=C1CCCCC1"):
    print(octk.reaction_outcomes(oxime, "Beckmann rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(C)(O)C(C)(C)O", "pinacol rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(=O)N=[N+]=[N-]", "Curtius rearrangement")["outcomes"])
```

The pinacol model considers carbon shifts only. The Curtius example stops at
the isocyanate. In **Index → tautomers**, try `CCC(C)=NNc1ccccc1` to see
which adjacent carbons can donate hydrogen as the C=N bond changes to C=C.
These alternatives are unranked. In **predict_h_nmr**, try `C/C=C\C(C)C`.
The vinyl protons couple to one another and to different alkyl groups, giving
first-order estimates of a doublet of quartets (`dq`) and a doublet of
doublets (`dd`). Measured coupling constants and peak overlap can change
the observed pattern.

### Try the later chapters

Open **Index → reaction_outcomes** and enter the starting structure and
reaction name from an example. In the first two reactions, the same radical
forms different rings depending on which alkene carbon it reaches. The
unpaired electron is supplied as `[C]`; both examples include final hydrogen
capture. Comparing the products alone does not tell you which is faster.

```python
radical = "C=CCCC[C](C#N)C(=O)OCC"
for mode in ("5-exo", "6-endo"):
    print(octk.reaction_outcomes(radical, f"{mode} radical cyclization")["outcomes"])
print(octk.reaction_outcomes("C[C@H]1C=C[C@H]1CC", "4pi ring opening")["outcomes"])
print(octk.reaction_outcomes("CC(=O)Cl", "Stille coupling", "C[Sn](C)(C)/C=C/CC")["outcomes"])
```

Thermal opening of the cis cyclobutene gives E,Z and Z,E alternatives. Flip
one centre to compare the trans case. For the Stille example, follow the
alkene geometry as the carbon bonded to tin forms the new carbon–carbon bond.

In **Index → tautomers**, enable `return_details`. Compare the results with
`retain_stereo` off and on. The default can remove a label if an alternative
form makes that carbon planar. Turning retention on assumes no epimerization
at centres that remain tetrahedral. It does not assign new configurations.

```python
vitamin_c = "OC[C@H](O)[C@H]1OC(=O)C(O)=C1O"
forms = octk.tautomers(vitamin_c, retain_stereo=True, return_details=True)
print(forms["note"], forms["smiles"])
```

## Development

Try the [original practice checks](benchmarks/transfer/README.md) to see how
the toolkit handles competing reactions, ambiguous puzzles and stock constraints.
The [CHMB41 comparison](benchmarks/chmb41/README.md) covers all ten chapters
and selected final-review problems, with a separate mechanism audit.
The [CHMB42 comparison](benchmarks/chmb42/README.md) covers the 2013 and 2025
Winter midterms, tutorials and selected lecture examples.

In a virtual environment, run `python -m pip install -e ".[dev]"` and
`python -m pytest`. Edit the modules under `src/organic_chemistry_toolkit/`;
restart the kernel to load changes. Bump the version in `pyproject.toml`, update
the changelog and run `python -m build` followed by `python -m twine check dist/*`.
Install a newer wheel with `python -m pip install --upgrade "path/to/new.whl[dashboard]"`.
See [release instructions](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/RELEASING.md)
for GitHub Actions and PyPI Trusted Publishing.

The exercise checks reference [Chemistry Online synthesis problems](https://www.chemistry-online.com/organic-chemistry/problems/organic-synthesis-list-of-solved-problems/).
These are guided structure checks, not a prediction of exam performance.

## Documentation

📖 [V1.11.9 User Guide (PDF)](Organic_Chemistry_Toolkit_V1.11.9_Guide.pdf)

The package guide includes:
- All 189 functions with examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMB41, CHMB42 and CHMC42 study tools
- Complete reaction reference
