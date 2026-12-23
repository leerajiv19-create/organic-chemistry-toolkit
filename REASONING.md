# Reaction reasoning

Open **Reasoning** in the dashboard. **Reasoning example** selects an
exercise. **Load mixture** copies it into **Mixture SMILES** and clears
training and key fields. Draw or recall a structure, or paste SMILES.
Separate molecules with dots. Energy data are a separate exercise.

## Can one molecule close a ring?

Select **Ring closure with inversion**, click **Load mixture**, set **Move
depth** to 1 and click **Discover paths**. The negatively charged oxygen
attacks the carbon bearing bromine. The C–Br electrons leave with bromide.
In **Inspect path**, look for a five-membered ring and `[Br-]`. The carbon
inverts in space; the `@` symbol alone depends on the order of the atoms.

```python
import organic_chemistry_toolkit as octk

for source in ("[O-]CCC[C@H](Br)C", "OCCC[C@H](Br)C"):
    print(octk.reaction_outcomes(source, "tethered anion displacement")["outcomes"])
```

The second input is a neutral alcohol. This step supplies no base, so it
cannot assume an alkoxide. Compare **Ammonium before workup** with
`NCCCCBr`: nitrogen can attack directly, leaving a positive charge.
The model checks flexible saturated tethers for three-, five- and
six-membered rings. A checked path does not establish a reaction rate
or rule out elimination.

## Follow an ester through three moves

In **Reasoning**, select **Ester hydrolysis with labelled hydroxide**,
click **Load mixture**, then **Discover paths**. With **Move depth** set
to 3, inspect the path ending in acetate and ethanol.

1. The oxygen in `[18OH-]` attacks the carbonyl carbon. The double bond
   opens, leaving the original carbonyl oxygen negatively charged.
2. That oxygen reforms the double bond and ethoxide leaves.
3. Ethoxide takes a proton from the acid. The oxygen-18 label stays
   in acetate. Sodium is a spectator. Add acid in a separate workup
   if you want the neutral carboxylic acid.

Load **Ester aminolysis** to compare attack by methylamine. To track
nitrogen from ammonia instead, run:

```python
import organic_chemistry_toolkit as octk

print(octk.reaction_outcomes("CCOC(=O)c1ccccc1",
    "ester ammonolysis with explicit ammonia", "[15NH3]")["outcomes"])
```

Look for nitrogen-15 in benzamide and the leaving group in ethanol.
The explicit-ammonia rule checks both products against a three-move path.
The proton transfer is formal: solvent may help carry the proton.

**Can an ester survive a coupling?** Try the following two-step search:

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "O=Cc1ccc(-c2ccccc2)cc1", ["[13CH3]OC(=O)c1ccc(Br)cc1", "OB(O)c1ccccc1"],
    max_steps=2, max_nodes=30, stock_only=True, carbon_stock=True,
    final_reaction="DIBAL-H ester reduction", first_match=True, show=False)
print(route["steps"][["reaction", "product"]])
```

The Suzuki coupling keeps the carbon-13 methyl group on the ester.
Cold, limited DIBAL-H followed by workup gives the aldehyde. Its carbon
comes from the ester carbonyl, not the labelled methyl group. The planner
must make the whole ester from stock before it can use it.

## Can I remove one ester and keep another?

In **Plan routes**, enter `CCOCc1ccc(CO)cc1` as the target. Supply
`CCOC(=O)c1ccc(COC(C)=O)cc1` and `CCI`. Allow three steps, set
**Forward levels** to 1, turn on **Try protection**, **Only from stock**
and **Trace all target carbon to stock**, and enter `LiAlH4 ester reduction`
as **Last template**.

```python
import organic_chemistry_toolkit as octk

route = octk.plan_retrosynthesis(
    "CCOCc1ccc(CO)cc1", ["CCOC(=O)c1ccc(COC(C)=O)cc1", "CCI"],
    max_steps=3, max_nodes=30, forward_depth=1, stock_only=True,
    carbon_stock=True, first_match=True, final_reaction="LiAlH4 ester reduction",
    show=False)
print(route["steps"][["reaction", "product", "coproducts"]])
```

1. **Ethanolic acetate deprotection** releases an alcohol. Ethoxide
   can attack either ester, but exchanging ethoxy for ethoxy leaves the
   same structure. The solvent supplies the ethoxy group in ethyl acetate.
   This argument cannot guarantee that the original ethoxy atoms stay
   put. The planner rejects a labelled leaving group on the retained ester.
2. **Williamson ether synthesis** uses iodoethane to install the new
   ether. Its two carbons come from `CCI`.
3. **LiAlH4 ester reduction** converts the remaining ester to a primary
   alcohol after workup. The other ethyl group leaves as ethanol.

For a methyl ester, compare **methanolic acetate deprotection**.
Ordinary aqueous hydrolysis could consume both esters. The solvent-matched
rules model net transformations, not a measured preference or yield.

**What if an amine competes?** Try target `CCOCCNC` with `CNCCO` and
`CCI`, leaving **Last template** blank. The planner masks the amine
with Boc, makes the ether, then removes Boc and neutralizes. Turn off
**Try protection** to see why direct O-alkylation is not assumed. Acid
release also needs to be compatible with the product.

**Does that apply to a phenol too?** In `Nc1ccc(O)cc1`, both nitrogen
and oxygen can attack an alkyl halide. Try this three-step plan:

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "[13CH3]COc1ccc(N)cc1", ["Nc1ccc(O)cc1", "[13CH3]CI"],
    max_steps=3, max_nodes=30, forward_depth=0, first_match=True,
    stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "product"]])
```

Follow the labelled carbon from iodoethane into the ether. Protecting
nitrogen and removing the mask each cost a step. With only two steps,
the planner cannot justify this route. A direct O-alkylation may still
appear under **Single reaction**: a possible product alone does not
establish which site reacts preferentially.

**When should a ketone be revealed?** Try `CCCCC(C)N` with
`C=CCCC1(C)OC[C@H](C)O1` and `N` in stock, allowing one forward level
and three steps. Hydrogenate the alkene, hydrolyze the cyclic ketal,
then use ammonia for reductive amination. Inspect `coproducts` on the
second step: the diol retains its stereochemistry. The new amine center
has no specified configuration. If two aldehydes or ketones are exposed,
the planner requires more evidence before choosing one. This also matters
when making an acetylide: an aldehyde on the same molecule can react
before the intended partner is added.

## Which chlorine leaves first?

In `O=C(Cl)CCl` one chlorine is attached to the carbonyl carbon and
the other to the neighboring `CH2`. In **Plan routes**, try the target
`CCNC(=O)CNC` with that acid chloride, ethylamine (`CCN`) and methylamine
(`CN`). Allow two steps and one forward level.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCNC(=O)CNC", ["CCN", "CN", "O=C(Cl)CCl"],
    max_steps=2, max_nodes=30, forward_depth=1, first_match=True,
    stock_only=True, carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "inputs", "product"]])
```

1. **Acid chloride aminolysis:** ethylamine attacks the carbonyl.
   The tetrahedral intermediate collapses and expels chloride. After
   proton transfer, the amide `CCNC(=O)CCl` still has a `CH2Cl` group.
2. **Amine alkylation:** methylamine attacks that `CH2` and displaces
   the second chloride. Neutralization gives the target. Check for
   further alkylation. The two amines are added in separate steps.

**Why not hydrolyze first?** Try `CCNC(=O)c1ccc(O)cc1` from
`CC(=O)Oc1ccc(C(=O)Cl)cc1` and `CCN`. Water would also attack the
acid chloride. Make the amide first, then hydrolyze the phenol's acetate.
The `coproducts` column shows acetic acid after workup. Check the time
and temperature: prolonged hydrolysis can also attack the amide.

Working backward, the planner can cut a methyl or primary carbon–nitrogen
bond and look for the actual chloride, bromide or iodide in stock or in
prepared intermediates. An alkyl halide can also react at sulfur. Compare
`NCCS` and `NCCO`: the planner does not assume selective nitrogen
alkylation of an unprotected aminothiol.

**Keep a mask until the end.** Try `CCc1ccc(N)cc1` from
`C=Cc1ccc(NC(=O)CC)cc1` with the same limits. The alkene is hydrogenated
while the nitrogen is protected as an amide. Hydrolysis then releases
the aniline and propanoic acid (`CCC(=O)O`). Inspect `coproducts` to
see where the three temporary carbons went. A free aniline alone cannot
tell you what acid was attached.

## When should I leave a protecting group in place?

In **Plan routes**, try `CC(=O)N1CCNCC1` from `CC(=O)Cl` and
`CC(C)(C)OC(=O)N1CCNCC1`. The Boc group covers one nitrogen.
Acylate the free nitrogen first, then remove Boc. Starting with both
nitrogens exposed risks acylating the molecule twice.

The same idea works for carbonyls. Try `CCC(O)(C)CCC(C)=O` from
`CC(=O)CCC1(C)OCCO1` and `CCBr`. Use three steps and one forward
level. The Grignard reagent adds to the exposed ketone. Hydrolyzing the
cyclic ketal **after** addition restores the other ketone and releases
ethylene glycol (`OCCO`). Check whether the tertiary alcohol could lose
water under acidic conditions. Two equivalent ketones give one distinct
monoaddition drawing, but that does not show that addition stops there.

### Can the protecting group contribute carbon to the target?

Yes. In **Reactions → Named template**, try `explicit Boc2O amine protection`
with ethylamine `CCN` and the Boc₂O stock below. Then use the carbamate
`CCNC(=O)OC(C)(C)C` with methyl iodide `CI` in `Boc carbamate N-alkylation`.

```python
import organic_chemistry_toolkit as octk

stock = ["CCN", "CI", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"]
plan = octk.plan_retrosynthesis(
    "CCN(C)C(=O)OC(C)(C)C", stock, max_steps=2, max_nodes=30,
    forward_depth=1, first_match=True, carbon_stock=True, show=False)
print(plan["steps"][["reaction", "product", "coproducts"]])
```

Five carbons from Boc₂O remain in the product. Its other five leave
as tert-butanol and carbon dioxide. A strong base removes the remaining
N–H proton before substitution. The model shows nitrogen attack with
a methyl or unhindered primary alkyl halide. Oxygen attack and elimination
can compete; the template does not predict a preferred product.

For partial reductions to aldehydes with DIBAL-H, the planner does not
assume extra hydride for free OH or primary and secondary amines.
A protected amine also needs a compatibility check: a carbamate can
itself react with a strong hydride.

## Which atoms survive a reduction or ring closure?

In **Plan routes**, use two steps, one forward level and carbon tracing.
The `coproducts` column lists other molecules formed in the same step.
These examples show net bond changes; they do not establish a preferred
path or an elementary electron-by-electron mechanism.

```python
import organic_chemistry_toolkit as octk

examples = [
    ("CC(C)(C)OC(=O)NCCCCO", ["COC(=O)CCC#N", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"]),
    ("CCc1noc(C)n1", ["CCC#N", "NO", "CC(=O)Cl"]),
    ("Cc1ccc(Oc2ccccn2)cc1", ["Fc1ccccn1", "Cc1ccc(O)cc1"]),
]
for goal, stock in examples:
    plan = octk.plan_retrosynthesis(
        goal, stock, max_steps=2, max_nodes=30, forward_depth=1,
        carbon_stock=True, first_match=True, show=False)
    print(plan["steps"][["reaction", "product", "coproducts"]])
```

1. **Two groups react together.** Excess LiAlH₄ reduces the ester to an
   alcohol and the nitrile to an amine. Both carbons remain in `NCCCCO`.
   The ester methyl group leaves as methanol after workup. Boc₂O then
   protects nitrogen; check for competing reaction at oxygen. If you
   want an aldehyde from an amino alcohol, consider acylating nitrogen
   before oxidation to avoid making a free aminoaldehyde.
2. **A five-membered ring.** `NO` is hydroxylamine in SMILES. Its nitrogen
   adds to the nitrile carbon, giving the amidoxime `CCC(N)=NO` after
   proton transfers. With acetyl chloride, oxygen acylation followed by
   ring closure gives a 1,2,4-oxadiazole. The nitrile carbon is position
   3 and the acetyl carbonyl carbon is position 5. `Cl` and `O` represent
   HCl before base capture and water. Check competing nitrogen acylation.
3. **An ether bridge.** A base converts the phenol into phenoxide. Its
   oxygen replaces fluorine on the activated pyridine ring. Try the
   corresponding chloride and bromide. Several activated sites can give
   different products without an assigned preference.

For a carbon-label exercise, choose **Reactions → Named template → Single
reaction**, then `LiAlH4 alkyl carbamate reduction` on `CCO[13C](=O)NCCO`.
The labelled carbon becomes the methyl group in `[13CH3]NCCO`; the other
fragment is ethanol. This model covers methyl and ethyl carbamates,
not Boc removal. In **Coupling**, compare `lactam N-alkylation` on
`O=C1CCc2ccccc2N1` with `CI`. Here methyl iodide supplies the methyl
carbon. Oxygen and enolate alkylation can compete.

## How do I check a proposed intermediate?

Try these in **Plan routes** with carbon tracing enabled. Read the product
and the other fragments (`coproducts`) together. In the first route, look
for `CCN=C=S` before hydrazine (`NN`) enters the reaction.

```python
import organic_chemistry_toolkit as octk

for target, stock in [
    ("CCNC(=S)NN", ["CCN", "NN", "S=C=S"]),
    ("CN1CCOCC1=O", ["CN(CCO)C(=O)CCl"]),
    ("OCCCCO", ["COC(=O)CCC(=O)OCC"]),
]:
    result = octk.plan_retrosynthesis(
        target, stock, max_steps=2, max_nodes=30, forward_depth=1,
        carbon_stock=True, first_match=True, show=False)
    print(result["steps"][["reaction", "product", "coproducts"]])
```

- **Isothiocyanates.** The carbon between the two sulfurs of carbon
  disulfide becomes the central carbon in `N=C=S`. Base and subsequent
  activation of the intermediate are required. The `S` entry balances
  atoms formally; it does not predict release of hydrogen sulfide.
  Replace `S=C=S` with `S=C(Cl)Cl` to compare a different carbon donor.
  Its two chlorides leave. Hydrazine then adds at the central carbon;
  further reaction at the remaining nitrogen can compete.
- **Ring closure.** Base removes the alcohol proton. Its oxygen attacks
  the carbon carrying chlorine from the opposite side, closing a
  six-membered ring. Try `C[C@H](Br)C(=O)N(C)CCO` under **Named template**
  with `morpholinone closure from alpha-bromo amide`. The substitution
  inverts the local arrangement. Compare neighbor order before reading
  `@` or `@@`. Elimination and epimerization can compete.
- **Two ester groups.** Both carbonyl carbons become ends of the diol.
  The other products after workup are methanol and ethanol. With two
  methyl esters there are two methanol molecules, not one.

## Does a migrating vinyl group keep its geometry?

Baeyer–Villiger oxidation inserts oxygen next to a carbonyl. If a vinyl
group migrates, the new oxygen occupies the position previously held by
the carbonyl carbon relative to the double bond. Compare these two inputs:

```python
import organic_chemistry_toolkit as octk

for ketone in ("CC(=O)/C=C/C", r"CC(=O)/C=C\C"):
    report = octk.reaction_outcomes(ketone, "Baeyer-Villiger oxidation")
    print(report["outcomes"])
```

Each input gives two candidate esters, depending on which group moves.
Compare the positions across the double bond, since changing a neighbor
can change priority. The toolkit leaves these migrations unranked.
With a peracid, also consider epoxidation of the alkene.

## How much reagent is available?

Open **Reactions**, select **Reagent**, click **Load example**, edit the
fields and click **Predict reaction**. An equivalent is one mole of reagent
per mole of starting material. Compare the results with this Python example:

```python
from organic_chemistry_toolkit import predict_reaction

for reagent in ("H2/Pd-C", "H2/Pd-C (excess)"):
    result = predict_reaction("C#CCC=C", reagent)
    print(reagent, result["candidates"].products.tolist())

result = predict_reaction("O=C1CCCCC1", "LDA then alkyl halide then water",
                          solvent="dry THF", second="CCBr", enumerate_faces=True)
print(result["candidates"].products.tolist())
```

- **Hydrogen supply:** Complete reduction takes three equivalents of hydrogen:
  two for the triple bond and one for the double bond. Without an amount the
  model also shows single-site alternatives. It does not predict their proportions.
- **Two additions:** Try `HBr (excess)` on `CCC#C`. The first addition gives a
  vinyl bromide. The second puts both bromines on the same carbon. Try `CC#CCC`
  to see two possible positions. This assumes polar addition without peroxide.
- **Acid first:** With `Grignard (1 equiv, acid quench)`, the **Partner** is
  the carbon donor, such as `C[Mg]Br`. A carboxylic acid consumes it by proton
  transfer. The listed product is the substrate ion before acid workup.
- **Water last:** With LDA, **Partner** is the alkyl halide (`CCBr`).
  **Compare ketone faces** shows both sides of the flat enolate at the carbon
  next to the carbonyl. **Solvent** describes the reaction before water is added.
- **Opening a ring:** Try `O=C1CCCO1` with `LiAlH4` for a diol or `NaOH then HCl`
  for a hydroxy acid. Use that acid with `H+ (cat)` to model ring closure as water
  is removed. Similarly, compare `MeOH/H+` on an aldehyde or ketone with
  `H2O/H+` on its protected product. Water can reverse the protection.

## One double bond or both?

Try `C1=CC=CCC1` in **Reactions → Predict** with `Br2` in `CH2Cl2`.
The four carbons in the alternating double–single–double sequence are
numbered 1 through 4 here. One bromine can attach at each of positions
1 and 2, or at 1 and 4 as the double bond moves to the middle. Compare
the paths without assuming which is faster. The remote path shows a
formal ion pair and leaves the new spatial arrangement open.

Switch to **Named template** with the same starting molecule:

- `reductive ozonolysis` cuts both double bonds. The two fragments
  appear **together** in one result.
- `dihydroxylation` compares addition at one bond with reaction at
  both under excess oxidant. Each pair of OH groups arrives on the
  same face of its own double bond. The two pairs need not arrive
  from the same side. The `OsO4` prediction shows one event.

With `C[C@]1(Cl)[C@H](C)CCC1` and `MeOH`, loss of chloride makes one
carbon flat. Methanol can approach either face while the neighboring
center keeps its arrangement. These ethers are **diastereomers** (not
mirror images). Proton loss instead gives alkenes. With `CCC1(Br)CC1`
and `NaOEt` in `EtOH`, rotation can put a hydrogen opposite bromine
for simultaneous loss. The double bond points outside the three-membered
ring, avoiding a highly strained double bond inside it.

## Which bond breaks, and when does the workup happen?

In **Reactions → Predict**, try each pair below. Leave Partner blank when
typing a reagent such as `PhMgBr`. Select **Explain selected path** and
look for the first charged intermediate.

| Substrate | Reagent | What to look for |
|---|---|---|
| `CC(C)COc1ccccc1` | `HBr` | After oxygen gains H, bromide attacks the primary carbon next to O. The branch is one carbon farther away. Phenol and isobutyl bromide form together. |
| `CC(C)(C)Oc1ccccc1` | `HBr` | A tertiary carbon blocks backside attack. The bond breaks first, then bromide captures the cation. With `TFA`, compare loss of a proton to make isobutene. |
| `CCC(=O)N` | `CH3MgBr` | The methyl group takes an amide proton to give methane. A later acidic workup restores the amide. |
| `COC(=O)OC` | `PhMgBr` | With excess reagent, two substitutions give an ester and then a ketone. A third phenyl group adds before workup releases the alcohol. |
| `C#CCCCC` | `Cl2` | One equivalent gives a double bond with the two chlorines opposite each other. Excess chlorine can add again. |
| `CC#CCC` | `BH3` | Oxidation gives an enol (OH on a double bond), which rearranges to a ketone. Compare both possible carbonyl positions. |

```python
from organic_chemistry_toolkit import generate_mechanism

for substrate, reagent in [("CCC(=O)N", "CH3MgBr"), ("COC(=O)OC", "PhMgBr")]:
    report = generate_mechanism(substrate, reagent, show=False)
    print(report["candidates"].products.tolist())
    print(report["steps"][["action", "independent_electrons"]])
```

## Why does one double bond react and the other survive?

In **Reactions**, enter `C=C(C)C1CC=C(C)C(=O)C1`. This ketone has
two carbon–carbon double bonds. Only the ring double bond is connected
to the carbonyl through one single bond. This arrangement is called
**conjugation**. The ring carbon next to the carbonyl is **alpha**;
the other end of that double bond is **beta**.

| Reagent | Partner | What to inspect |
|---|---|---|
| `Gilman then H3O+` | `C[Cu-]C` | One methyl group bonds to beta. The oxygen carries negative charge in the enolate. Acid added **after** the reaction supplies H at alpha. |
| `aza-Michael` | `CN` | Methylamine bonds through nitrogen to beta. The intermediate has both N⁺ and O⁻. A second amine illustrates proton transfer and is regenerated. |
| `LiAlH4` | blank | Compare direct reduction: the carbonyl becomes an alcohol while the ring double bond survives in this example. |

Select **Explain selected path** for the first two. **1,4 addition**
means attack at beta with the carbonyl restored after protonation;
**1,2 addition** means direct attack at the carbonyl carbon. The model
does not assign a preferred face here. Its copper transfer summarizes
several possible metal steps. The lithium counterion is omitted.

```python
import organic_chemistry_toolkit as octk

for reagent, partner in [("Gilman then H3O+", "C[Cu-]C"), ("aza-Michael", "CN")]:
    r = octk.generate_mechanism("C=C(C)C1CC=C(C)C(=O)C1", reagent, second=partner, show=False)
    print(r["candidates"].products.tolist())
    print(r["steps"][["action", "independent_electrons"]])
```

In **Reactions → Named template → Coupling**, try `aza-Michael addition` on `O=C1C=CCCC1` with
`CNC` (dimethylamine). In **Retro**, use `CN(C)C1CCCC(=O)C1` as target
and `O=C1C=CCCC1;CNC` as stock. The reverse step breaks the beta C–N
bond. Replacing dimethylamine with methylamine gives the wrong stock.

### What if the carbonyl belongs to an ester?

In **Reactions**, use ethyl acrylate `C=CC(=O)OCC` with `Me2NH`.
Choose **Explain selected path**. Nitrogen bonds to the terminal carbon.
Follow the negative charge onto oxygen, then watch a second amine relay
a proton to the alpha carbon. The ester survives this pathway.

```python
import organic_chemistry_toolkit as octk

r = octk.generate_mechanism("C=CC(=O)OCC", "Me2NH", show=False)
print(r["candidates"].products.tolist())
print(r["steps"][["action", "independent_electrons"]])
```

The acrylate model requires an unsubstituted double bond, a saturated
alkyl ester and a free secondary dialkylamine. Primary amines can add
twice. Carbonyl attack and polymerization can compete; no preference
is assigned. In **Plan routes**, try `CCNC(=O)CCN1CCCCC1` from
`C=CC(=O)OCC`, `C1CCNCC1` and `CCN` with two steps and one forward
level. Piperidine adds at beta first. Ethylamine then replaces the
ethoxy group at the carbonyl. The route template shows the amide;
ethanol is omitted from this net step.

**Compare elimination.** In **Named template**, try `aldol dehydration`
on `CC(=O)[C@H](C)C(O)CC` and its `[C@@H]` mirror at the alpha carbon.
Losing that hydrogen and the neighboring OH forms a double bond. Both
inputs give E and Z possibilities. The unspecified structure is a
connectivity check, not a third geometry.

## Can I see a minor product?

In **Reactions**, try `CC1=CCCCC1` with `HBr`. The favored pathway
develops tertiary carbocation character. The other orientation develops
secondary carbocation character and can still compete. Look for
**Predicted minor** in the summary. Clear **Major product requested**,
predict again and select the minor product to replay its arrows.

```python
from organic_chemistry_toolkit import predict_reaction

r = predict_reaction("CC1=CCCCC1", "HBr")
print(r["favored_groups"], r["minor_groups"])
print(r["candidates"][["products", "assessment", "assessment_reason"]])
```

`minor_groups` lists products only when every modeled path to that
group supports a minor assignment. **Plausible, unranked** means the
conditions do not establish a preference. An unfavorable path or a
product omitted by an answer key does not automatically count as minor.

## Which hydrogen leaves a vinyl halide?

In **Reactions**, enter `CC/C=C/Cl` as **Substrate** and select
`NaNH2 then H3O+`. Leave **Partner** blank. **Solvent** describes
the first stage: use `liquid ammonia` or leave it blank. Water at the
start would destroy the base. Select **Predict reaction** and
**Explain selected path**.

The chlorine is directly on a double-bond carbon. Amide removes a
hydrogen from the other carbon. The C–H electrons form the extra
bond of the alkyne while chloride leaves. In this example H and Cl
are on the same side (**syn**). Compare `CC/C=C\Cl`: they are on
opposite sides (**anti**). Anti is generally easier, but the double
bond cannot rotate to change one into the other. Neither product
has an E/Z label.

```python
from organic_chemistry_toolkit import generate_mechanism

for reagent in ("NaNH2", "NaNH2 then H3O+", "2 equiv NaNH2 then H3O+"):
    r = generate_mechanism("CC/C=C/Cl", reagent, show=False)
    print(r["candidates"].iloc[0].stereo)
    print(r["steps"][["action", "after"]])
```

`NaNH2` illustrates one equivalent and stops after elimination.
`NaNH2 then H3O+` adds an acid workup, illustrated by protonating
ammonia. `2 equiv NaNH2 then H3O+` shows how a second equivalent
removes the terminal alkyne H before acid puts H back. The second
equivalent is an explicit assumption. That example stops after
reprotonating the acetylide. Acid shown in the initial atom ledger
is reserved for workup. The paths do not predict a rate or a yield.

## What leaves an acyl carbon?

In **Reactions**, enter `CCC(=O)OC` as the substrate, choose `H2O/H+`
(aqueous acid, also called `H3O+`) and leave the partner blank. Predict
the reaction and open the mechanism. Compare `CCC(=O)N` and `CCC(=O)Cl`.
Each produces propanoic acid, but the arrows and the other products differ.

| Starting group | What changes? |
|---|---|
| Ester | Acid makes the carbonyl more reactive. Water adds. Proton transfer lets methanol leave, and hydronium is regenerated. Excess water favors hydrolysis. |
| Amide | Nitrogen shares its lone pair with the carbonyl, making attack harder. Assume heating in aqueous acid. Ammonia leaves after proton transfer and takes up another proton to give ammonium. |
| Acid chloride | Water can attack directly. Chloride leaves readily. The ledger shows the released acid in water as hydronium and chloride. |

```python
from organic_chemistry_toolkit import generate_mechanism

for start in ("CCC(=O)OC", "CCC(=O)N", "CCC(=O)Cl"):
    result = generate_mechanism(start, "H3O+", show=False)
    print(result["steps"][["action", "independent_electrons"]])
    print(result["candidates"].iloc[0].changes["coproducts"])
```

`show=False` skips the drawings. Each row describes one electron
transfer step. `coproducts` includes any regenerated species in the
ledger. A passing electron count checks the arrows, not how fast the
reaction runs. The transient four-bonded carbon has no assigned face.

Try `NaOAc` on the acid chloride with no water added. Acetate oxygen
attacks the carbonyl, giving an anhydride; sodium is a spectator.
For the ester, select `acyl chloride + nucleophile` and enter `Nc1ccccc1`
(aniline) as **Partner**. The same profile accepts simple ester aminolysis.
The amide and methanol endpoint assumes sufficient time and heating as
needed. The model withholds it at an explicitly entered 25 °C or below.
This is a conservative scope limit, not a measured temperature threshold.
With the acid chloride instead, a second amine molecule takes up a proton.
For an alcohol partner the model uses triethylamine as the base.

## When a known reagent gives no answer

In **Reactions**, try `Lindlar` with `C#CCCCC` and with `CC#CCC`.
Both stop at an alkene in this model. A terminal `CH2` has identical
hydrogens, so only the internal example has an E/Z label. With
`NH2NH2/KOH/heat`, an aldehyde `RCHO` becomes `RCH3`; an ester does
not qualify as an aldehyde.

In **Reactions → Named template → Coupling**, `acetylide alkylation` joins an acetylide to a methyl
or unhindered primary halide. `acetylide carbonyl addition` instead
attacks an aldehyde or ketone and assumes protonation to an alcohol.
Supply the charged donor in either slot, or put a neutral terminal
alkyne first to assume prior deprotonation. `acetylide methylation`
and `acetylide ethylation` supply the new carbon from reagent. To
trace it to stock, enter the halide explicitly as a partner.

```python
from organic_chemistry_toolkit import reaction_outcomes

print(reaction_outcomes("CCCCCC=O", "acetylide carbonyl addition", "C#[C-]")["outcomes"])
print(reaction_outcomes("Oc1ccccc1", "Williamson ether synthesis", "CCI")["outcomes"])
```

The second example forms phenoxide before substitution. The iodine is
on an alkyl carbon, not on the aromatic ring. An alkyl sulfonate such
as `COS(=O)(=O)c1ccc(C)cc1` can also supply a methyl group.

## Which carbons survive the route?

In **Retro**, choose **Compare routes**, select **Alkylate a cyclic
keto ester**, click **Load route example** and then **Compare routes**.
The stock box separates structures with semicolons. The example uses
diethyl adipate and 1-bromopropane.

1. **diethyl Dieckmann 5-membered closure** joins the ends of the
   chain and releases ethanol. One ester remains next to the ketone.
2. **enolate alkylation** adds the propyl group. A base can remove H
   from several positions. The carbon between the two carbonyls gives
   an enolate whose charge can spread onto either oxygen. The model
   prefers this site for ordinary single deprotonation followed by
   carbon attack. It does not decide the reaction face, oxygen attack
   or what happens with a second deprotonation.
3. **cyclic ethyl beta-keto ester hydrolysis and decarboxylation**
   releases ethanol and carbon dioxide. The intervening enol is flat
   at the reacting carbon, so its old configuration cannot specify
   which face receives H. A remote assigned center can still be retained.

```python
from organic_chemistry_toolkit import plan_retrosynthesis

plan = plan_retrosynthesis(
    "CCCC1CCCC1=O", ["CCOC(=O)CCCCC(=O)OCC", "CCCBr"],
    max_steps=3, max_nodes=50, search="guided", carbon_stock=True, show=False,
)
print(plan["steps"][["reaction", "product", "coproducts", "site_reason"]])
print(plan["expanded"], plan["carbon_pruned"], plan["limited"])
```

**Search limits & strategy:** `max_steps` counts reactions across the
whole route. `max_nodes` limits the structures explored (`expanded`).
`search="guided"` looks for stock matches, similar carbon skeletons
and familiar local bonds to decide where to look first. Similarity
never substitutes for an exact input. `limited=True` means there may
be unexplored alternatives. `show=False` returns results without drawings.

**Trace all target carbon to stock** (`carbon_stock=True`) requires
stock inputs and follows the atoms that reach the target. `carbon_pruned`
counts partial routes skipped because a surviving carbon lacks a source
or the remaining steps cannot supply enough stock carbon. A temporary
group may still enter and leave. For example, load **Fuse rings by
conjugate addition**. Silyl enol ether formation temporarily adds three
carbons. **Saegusa-Ito oxidation** removes the silyl group and creates
a conjugated ketone. A Michael addition then attaches a second enone.
An intramolecular Michael addition closes the second ring. The donor
can itself accept attack, so the sequence assumes control of enolate
formation. The ring junction is unspecified.

Other **Synthesis** examples:

| Template | First structure | Partner | Why use it? |
|---|---|---|---|
| `diethyl Dieckmann 6-membered closure` | `CCOC(=O)CCCCCC(=O)OCC` | blank | One more chain carbon gives a six-membered ring. |
| `keto ester Claisen 5-membered closure` | `CC(=O)CCC(=O)OC` | blank | The ketone enolate attacks the ester. Both new ring carbonyls are ketones. |
| `keto ester Claisen 6-membered closure` | `CC(=O)CCCC(=O)OC` | blank | Compare the longer tether; methanol leaves in the net reaction. |
| `cyclic ketone alpha formylation` | `O=C1CCCCC1` | `CCOC=O` | Ethyl formate supplies the aldehyde carbon. |
| `cyclic ketone alpha acylation` | `O=C1CCCCC1` | `CCOC(=O)CCC` | The ester supplies a four-carbon acyl group. Its ethoxy group leaves. |

For the last two, the model assumes a preformed ring enolate and
protonation after acylation. The keto drawing is one possible tautomer.

## Building and opening carbonyl rings

In **Reactions → Named template → Single reaction**, enter `COC(=O)CCCCC(=O)OC` and select
`Dieckmann 5-membered closure`. Leave the second structure empty:
the molecule supplies both ends of the reaction. A base removes a
hydrogen beside one ester. The resulting enolate attacks the other
ester and expels methoxide. A second removable hydrogen lets base trap
the product as an enolate. The displayed neutral product assumes workup.
Add one more `C` in the chain for `Dieckmann 6-membered closure`.

Next, `cyclic beta-keto ester hydrolysis and decarboxylation` converts
the ester to an acid, then releases carbon dioxide on heating. The ring
ketone remains. Check that any ketal protecting group survives the acid.

```python
from organic_chemistry_toolkit import plan_retrosynthesis

plan = plan_retrosynthesis(
    "O=C1CCCC1", ["COC(=O)CCCCC(=O)OC"], max_steps=2,
    stock_only=True, carbon_stock=True, forward_depth=0, show=False,
)
print(plan["steps"][["reaction", "product", "coproducts"]])
```

The target comes first and the list gives available structures. Both
stock checks require the route to use available inputs and account for
target carbon. `forward_depth=0` searches backward, still checking
each step forward. `show=False` returns the tables without pictures.
`coproducts` lists other molecules in **the same outcome** (for example
`CO` is methanol in SMILES). `other_products` lists competing outcomes.
Only explicitly modeled products appear; salts and workup species may be omitted.

| Synthesis template | First structure and partner | What to check |
|---|---|---|
| `arene succinylation` | `COc1ccccc1` and `O=C1CCC(=O)O1` | Opening succinic anhydride adds a ketone and an acid. Compare ring positions; the directing rule is qualitative. |
| `Reformatsky addition` | `CC(C)=O` and `BrCC(=O)OC` | Zinc enables the carbon beside the ester to attack the ketone. The ester remains; a new alcohol forms after workup. |
| `gamma hydroxy ester cyclization` | `CC(O)CCC(=O)OC` alone | The alcohol attacks the ester to make a five-membered lactone and methanol. |
| `HWE enone formation` | `O=C1CCCCC1` and `CCOP(=O)(OCC)CC(C)=O` | Horner–Wadsworth–Emmons olefination replaces the ring carbonyl with a double bond leading to a ketone. |
| `Grignard copper-catalyzed vinyl addition` | `CC(=O)C=C1CCCCC1` and `C=C[Mg]Br` | Copper catalysis is assumed for attack at the far end of the conjugated system. Direct carbonyl attack would give a different product. |
| `terminal alkene to keto aldehyde` | `C=CC1(CC(C)=O)CCCCC1` alone | Oxidative splitting gives an aldehyde and formaldehyde. The original ketone remains available for ring closure. |

In reverse, a chain with six carbons including two acid ends can also
suggest oxidative opening of a cyclohexene. This is one possible precursor.

### Which partner supplies the carbon in a Michael addition?

In **Reactions → Named template → Coupling** enter the donor first. It loses H to a base. Its
carbon then bonds to the far end of an activated double bond.

* `nitroalkane Michael addition`: try `C[N+](=O)[O-]` with `O=C1C=CCCC1`.
  The nitro group stabilizes the negative charge on the donor.
* `malonate Michael addition to nitroalkene`: try `COC(=O)CC(=O)OC`
  with `C=C[N+](=O)[O-]`. Here the nitro group activates the **acceptor**.
* `malonate Michael addition to unsaturated nitrile`: use the same
  donor with `C=CC#N`. The nitrile activates the double bond.

If a proposed route starts with ethyl acetoacetate, account for its
ester. The Michael step retains it. The next step below models hydrolysis
and loss of carbon dioxide. The two steps are separately checked.

```python
from organic_chemistry_toolkit import plan_retrosynthesis

route = plan_retrosynthesis(
    "CC(=O)CCCC(C)=O", ["CC(=O)CC(=O)OCC", "C=CC(C)=O"],
    max_steps=2, stock_only=True, carbon_stock=True, forward_depth=0, show=False,
)
print(route["steps"][["reaction", "product", "coproducts"]])
```

## What can compete at an allylic site?

An **allylic** carbon sits next to a carbon–carbon double bond.
In **Reactions**, choose a reagent, click **Load example**, then
edit **Substrate** and **Solvent** as shown below. Leave **Partner**,
**Temperature** and **Product formula** empty. Click **Predict reaction**,
pick a **Product** and use **Explain selected path** to follow the arrows.

| Reagent | Substrate | Solvent | Compare |
|---|---|---|---|
| `NaNH2` | `CC(I)/C=C/CC(C)=O` | `NH3` | The amide ion can attack the carbon bearing iodine (SN2), attack at the other end while the double bond moves (SN2′), or remove H. Taking H next to the ketone can shift two bonds and make a conjugated diene. Local elimination gives a different diene. |
| `HBr` | `CC(C)(C)/C=C/C(O)C(C)C` | `AcOH` | The OH group can leave as water after protonation. The positive charge is shared between two sites. Compare direct loss of H with migration of a hydrogen or methyl group before elimination. Bromide capture can compete. |
| `AgNO3` | `C=CCC(Br)C=C` | blank | Silver can help remove bromide. Losing a neighboring H then gives a chain with three alternating double bonds. Both central double-bond geometries are shown. Silver salt formation is implicit; nitrate represents the proton acceptor. Solvent capture is unresolved. |

**Separate thermal possibilities** asks what might happen *if heated*.
The starting 1,5-diene can undergo a Cope rearrangement: a central single
bond breaks while the ends join, and Br stays on its original carbon.
For the triene, the two arms must lie on the same side of the middle
double bond to close directly. This six-electron electrocyclization
retains the carbon chain and joins the ends. Under heat the ends turn
in opposite senses (disrotation). Neither reaction is implied by AgNO3.

```python
from organic_chemistry_toolkit import predict_reaction, generate_mechanism

start = "C=CCC(Br)C=C"
report = predict_reaction(start, "AgNO3")
print(report["candidates"][["products", "mechanism"]])
for case in report["thermal_comparisons"]:
    print(case["substrate"], case["template"], case["products"])
flow = generate_mechanism(start, "AgNO3", path_number=1, show=False)
print(flow["steps"][["action", "independent_electrons"]])
```

**Reading the check:** `path_number` starts at 1. A passing electron
count verifies the drawn transfers. It does not establish which route
is fastest, or whether a conjugated elimination occurs in one step.

### Ring disconnections in synthesis

For a **spiro** compound, two rings share one carbon. In **Reactions**
use `intramolecular aldol condensation` with `O=CC1(CC(C)=O)CCCCC1`
to close a five-membered ring at that carbon. A keto diester can also
close while retaining both ester groups when the alkoxide matches both
esters. Other enolates may compete.

In **Reactions → Named template → Coupling**, choose `1,4-diol acetonide formation`. Supply the
diol first and acetone (`CC(C)=O`) as the second structure. Both OH
groups bond through oxygen to the same acetone carbon, protecting them
as a seven-membered cyclic ketal. The reverse cut restores both inputs.
For adjacent arms on a five- or six-membered ring this model requires
explicit same-face (cis) arms. The formal cut does not prove that
another ketone in the molecule will survive the actual conditions.

```python
from organic_chemistry_toolkit import reaction_outcomes

diol = "O=C1C[C@H](CO)[C@H](CO)C1"
print(reaction_outcomes(diol, "1,4-diol acetonide formation", "CC(C)=O")["outcomes"])
```

## Which end of a diol oxidizes?

In **Reactions**, load **Ag2CO3 on Celite**. A diol has two OH groups.
Here one is next to a carbon–carbon double bond (allylic). Oxidizing
that end first is favored. The other OH attacks the new aldehyde,
closing a ring. The resulting cyclic hemiacetal, or **lactol**, still
has an OH on that carbon. Another oxidation turns it into a cyclic
ester, or **lactone**. Under **Product**, switch paths and compare
**Ordered steps**. The alternate path puts the carbonyl in a different
position. These are structural stages, not a replay of silver chemistry.

```python
from organic_chemistry_toolkit import predict_reaction

for diol in ("OCCC(=C)CO", "CC(O)CCO", "CC(O)CCCO"):
    result = predict_reaction(diol, "Ag2CO3 on Celite", solvent="benzene", temperature=80)
    for row in result["candidates"].itertuples():
        print(row.rank, row.products, row.selectivity)
        for stage in row.changes.get("steps", []):
            print(stage["template"], stage["product"])
```

Count the carbons along the chain between the two OH groups, including
both OH-bearing carbons. Add one for the ring oxygen. The model considers
five-, six- and seven-membered lactones. With only three carbons along
this path, compare single oxidations instead. When one end is secondary,
oxidation there gives a ketone and may compete with ring formation.

## Which bond does the catalyst reduce?

Open **Reactions**, select the **Reagent** and click **Load example**
before editing **Substrate**. Leave **Partner**, **Product formula**
and **Temperature** empty. Click **Predict reaction** and change
**Product** to compare paths. A bracketed number identifies an atom
in the input drawing.

| Reagent | Substrate | What to look for |
|---|---|---|
| `H2/RhCl(PPh3)3` | `C=CCC(C)=CC` | Wilkinson's catalyst is dissolved in the reaction mixture. One double bond is at the end of the chain and easier to approach. Under mild partial reduction, the more crowded double bond remains. Try `H2/Pd-C (excess)` to compare complete reduction. |
| `H2/Pd-C` | `C=CCNC(=O)OCc1ccccc1` | Cbz is a protecting group on nitrogen. Palladium can remove it as well as reduce the alkene. Compare either event alone with both together. With excess hydrogen the combined path consumes two H₂ molecules, releasing toluene and carbon dioxide. The amine is shown after neutral workup. |
| `Zn/AcOH` | `BrCCCC(=O)CBr` | Zinc and acetic acid can replace bromine with hydrogen beside a ketone. The ketone and the more distant bromine remain. Two bromines on adjacent carbons can behave differently and are outside this rule. |
| `BH3.SMe2/catalytic (S)-2-methyl-CBS` | `CC(=O)c1ccccc1` | CBS is a chiral catalyst. The larger phenyl group and smaller methyl group fit differently beside it. Switch to the `(R)` catalyst to reverse the preferred face. The model assumes dry THF followed by workup. |

```python
from organic_chemistry_toolkit import predict_reaction

for catalyst in ("(S)-CBS/BH3", "(R)-CBS/BH3"):
    result = predict_reaction("CC(=O)c1ccccc1", catalyst, solvent="dry THF")
    print(catalyst, result["favored_groups"])
    for row, check in zip(result["candidates"].itertuples(), result["audit"]["independent"]):
        print(row.rank, row.products, row.stereo, check["net_balance"])
```

**Face versus configuration.** Both alcohols are displayed. The catalyst
model uses the relative size and position of the branches; the R/S label
is calculated on the product afterward. Changing the catalyst is not a
universal shortcut for assigning R or S. Try `CCC(C)=O` for a less clear
comparison. The model leaves both faces unranked. It also withholds a
preference when an existing stereocenter could affect the approach.

**Net reduction balance** checks atom and charge counts including the
added fragments (`net_inputs`) and other products (`coproducts`). Dots
separate molecules. For zinc the ions represent salt bookkeeping. For
CBS, BH₃ and water represent hydride transfer and later workup;
`[BH2]O` balances the remaining atoms. These checks do not identify
individual metal intermediates, measure selectivity or verify an
elementary arrow mechanism.

## When does the ring lose water?

In **Reactions**, select **intramolecular aldol** and **Load example**.
Keep **Partner**, **Temperature** and **Product formula** empty. The
model assumes aqueous base. Click **Predict reaction**, switch between
the **Product** entries and click **Explain selected path**.

1. An alpha carbon is one bond away from a carbonyl (C=O). Removing
   a proton there gives an enolate. The arrows use its carbon-centered
   drawing to show where the new carbon–carbon bond forms.
2. Count the atoms along the chain from that carbon to the second
   carbonyl carbon, including both ends. The model considers five- and
   six-membered rings on simple open-chain aldehydes and ketones.
3. **Intramolecular aldol addition** stops after the oxygen takes a
   proton. **Intramolecular aldol condensation** also removes water
   overall. In the illustrated E1cB pathway a base removes another
   alpha H before hydroxide leaves. Without that H the model stops
   at addition. Heating can promote dehydration. The general profile
   compares possible stages without assuming which one was isolated.

```python
from organic_chemistry_toolkit import predict_reaction, plan_retrosynthesis

stock = "CC(=O)CCCC(C)=O"
report = predict_reaction(stock, "intramolecular aldol")
for row in report["candidates"].itertuples():
    print(row.template, row.changes["ring_size"], row.products)
route = plan_retrosynthesis("CC1=CC(=O)CCC1", [stock], max_steps=1,
                            reagents=["intramolecular aldol condensation"],
                            carbon_stock=True, show=False)
print(route["found"], route["routes"][["starting_materials", "missing_count"]])
```

Here `max_steps=1` permits one net transformation. `reagents` restricts
the search to the stated profile. `carbon_stock=True` requires the
carbon atoms to trace back to the supplied stock. `show=False` returns
the result without displaying the dashboard. **Synthesis** also accepts
the two stage-specific names. A matching route establishes connectivity,
not a unique stereoisomer or a guaranteed yield.

### Can two steps make a fused ring?

In a **Robinson annulation**, Michael addition first connects two
molecules. It can leave two carbonyls in positions 1 and 5 of a chain.
An aldol condensation then closes a six-membered ring. To plan in
reverse, open the new double bond, restore the second carbonyl and look
for the earlier carbon–carbon join.

```python
from organic_chemistry_toolkit import plan_retrosynthesis, generate_mechanism

result = plan_retrosynthesis("CC12CCC(=O)C=C1CCCC2=O",
                             ["CC1C(=O)CCCC1=O", "C=CC(C)=O"],
                             max_steps=2, forward_depth=0, stock_only=True,
                             carbon_stock=True, show=False)
print(result["steps"][["inputs", "reaction", "forward_product", "check"]])
flow = generate_mechanism("CC(=O)CCC1(C)C(=O)CCCC1=O",
                          "intramolecular aldol condensation", show=False)
print(flow["steps"][["action", "independent_electrons"]])
```

`forward_depth=0` makes the search start from the target without
precomputing products from stock. `stock_only=True` requires every
starting structure in your inventory. The planner still checks each
proposed transformation forward.

In **Reactions**, enter the intermediate `CC(=O)CCC1(C)C(=O)CCCC1=O`
and choose **intramolecular aldol addition**. The new ring shares a
single bond with the original ring. The model checks for an alkylated
junction between two ketones in a five- or six-membered ring. It leaves
the junction stereochemistry open. The hydroxide replay is a possible
base pathway; amine catalysis would require different intermediates.

For `CC(=O)C(C(=O)OCC)CCC(C)=O`, choose **intramolecular aldol
condensation** and enter `EtOH` in **Solvent**. Compare the two possible
ring products. Both retain the ester. This comparison assumes ethoxide
in ethanol for ethyl esters or methoxide in methanol (`MeOH`) for
methyl esters. The replay ends with hydroxide and the corresponding
alcohol. Hydrolysis and loss of carbon dioxide require separate steps.

### Three comparisons to try in Reactions

Load the chosen reagent first, then edit **Substrate**. Leave the
other inputs blank. Compare the products and replay each path.

| Reagent | Substrate | What the comparison means |
|---|---|---|
| `NaNH2` | `CC[C@@H](Br)[C@H](C)C(C)=O` | Under the direct E2 assumption, the departing halogen and H point opposite ways. Change just one `@`/`@@` tag to switch the new enone geometry. The enone is preferred within elimination only. Other sites and stepwise reactions can compete. |
| `HOAc` | `CC(C)(Br)CC` | Acetic acid can capture a tertiary cation or take a neighboring proton. The latter gives an alkene. Comparing alkenes does not establish whether substitution or elimination dominates. Rearrangements and remote allylic capture are outside this model. |
| `DCl` | `C1=CC=CCC1` | `[2H]` is deuterium. It marks the original end of the diene, so adjacent and remote chloride capture remain distinguishable. The resonance drawings represent one shared positive charge. No exchange with water is assumed. |

## What can the intermediate do next?

Open **Reactions**. Choose a **Reagent**, then **Load example** before
editing **Substrate** and **Partner**. Leave temperature and product formula
blank. Click **Predict reaction**, choose a **Product**, then **Explain
selected path**. Use **Show mechanisms** to compare the alternatives.

| Substrate | Reagent | Partner | Solvent | What to inspect |
|---|---|---|---|---|
| `OCC(CCl)CBr` | `NaOH` | blank | water | A negatively charged oxygen (an alkoxide) can reach either end. Count oxygen and the three carbons along each path: either closure makes a four-membered ether. |
| `ClCCCC1CO1` | `RLi` | `CC[Li]` | THF | Carbon opens the three-membered ether at its less substituted end. Before adding water, the alkoxide can displace chloride and make a five-membered ring. |
| `COc1ccc(CO)cc1` | `HBr` | blank | blank | Adding a proton turns OH into a water leaving group. The replay shows direct attack. Ionization can give the same product; harsher conditions can also cleave the methyl ether. |
| `COC(=O)CC(=O)OC` | `KH` or `NaH` | blank | THF | Here hydride acts as a base. It removes H from the carbon between the esters. The C–H pair stays behind. Replay includes hydrogen gas and the metal ion. |
| `C=CC(CC)(CC)OC(C)=O` | `KF` | blank | DMF | In this possible SN2′ path, fluoride attacks the far end, the double bond shifts and acetate leaves. All three arrows belong to one step. |

The first comparison asks whether **only the halogens differ**. If they
do, bromide is usually a better leaving group than chloride. The
`preferred_closure` list compares ring closures only. `favored_groups`
answers the broader question of which products win overall. A short
tether can make a strained ring, and hydroxide can attack from outside.
Changing the input to `OCC(CCl)CCBr` gives unequal tethers and removes
the leaving-group-only preference.

```python
from organic_chemistry_toolkit import predict_reaction, generate_mechanism

report = predict_reaction("OCC(CCl)CBr", "NaOH", solvent="water")
print(report["preferred_closure"], report["favored_groups"])
for row in report["candidates"].itertuples():
    print(row.products, row.changes.get("alkoxide"), row.changes.get("ring_size"))

flow = generate_mechanism("ClCCCC1CO1", "RLi", second="CC[Li]",
                          solvent="THF", show=False)
print(flow["steps"][["action", "after", "independent_electrons"]])
```

The hydroxide comparison covers primary halides making 3–6 membered
ethers on simple open chains. The organolithium model needs a terminal
epoxide, a primary chloride, a straight-chain alkyl lithium and a 5–6
membered closure in dry ether or THF. Protonating the alkoxide first
would change that pathway. For `KH` and `NaH`, the model checks for one
CH₂ between two stabilizing groups (ketone, ester, nitrile or dialkyl
phosphonate). The carbon-centered anion is one resonance drawing, not
an isolated neutral product. The fluoride model assumes available fluoride
and a terminal alkene beside a tertiary acetate or trifluoroacetate.
It does not resolve elimination, ion pairing or attack at the ester carbonyl.

## Which carbonyl reacts?

Open **Reactions**. Enter `COC(=O)CCC(=O)CCC=O` as **Substrate** and
`MeOH` (methanol) as **Solvent**. Leave **Partner** and **Product formula**
empty. Choose `NaBH4`, check **Compare ketone faces**, then click
**Predict reaction**. The numbers below refer to the original drawing,
starting with atom 0. They can change if you enter the structure in another order.

| Carbon | What it is | What to look for |
|---|---|---|
| C[2] | Ester | The neighboring oxygen donates electron density. This ordinary ester usually survives mild reduction. |
| C[6] | Ketone | Attack from opposite sides can give different configurations. |
| C[10] | Aldehyde | The less crowded carbonyl is the likely first site here. It need not be the only site reduced. |

Change **Reagent** to `NaBH4 (excess)` and predict again. Both C[6] and
C[10] become alcohol sites. Neither ketone face is preferred. Choose a
**Product** and click **Explain selected path**. Two hydride transfers
and two proton transfers give four steps. This is one possible order.
The drawn borohydride units keep the electron count explicit; they do
not specify how many equivalents to use.

```python
from organic_chemistry_toolkit import generate_mechanism

result = generate_mechanism("COC(=O)CCC(=O)CCC=O", "NaBH4 (excess)",
                            solvent="MeOH", enumerate_faces=True, show=False)
print(result["carbonyl_selectivity"])
print(result["steps"][["path", "step", "action", "independent_electrons"]])
```

`carbonyl_selectivity` lists the aldehyde, ketone and ester carbon indices.
`extent` distinguishes one event from complete reduction. `preferred_sites`
means likely first sites for one event, or the full set of sites reduced
with excess. `retained_esters` identifies ester groups expected to survive.
`supported` and `reason` explain the scope. An empty preference list is
not evidence that nothing reacts. For example, compare `CC(=O)C(C)(C)C=O`
with `NaBH4`: branching near the aldehyde makes a confident choice harder.

## When one drawing means more than one molecule

In **Reactions**, choose **NaOEt then H3O+** and click **Load example**.
Leave **Partner** empty: two copies of the same ester react. Click
**Predict reaction**, then read **Ordered steps**. The carbon immediately
beside the carbonyl (the *alpha carbon*) needs at least two hydrogens. One
is removed to start the reaction. The second is removed after the new
carbon–carbon bond forms, helping drive this self-Claisen condensation.
Acid workup returns a neutral product. With `NaOEt` in `EtOH` alone the
neutral drawing assumes a later workup; the negatively charged structure
is the relevant one before that workup. Match `NaOMe` with methyl esters
and `NaOEt` with ethyl esters to avoid exchanging the ester group.

```python
from organic_chemistry_toolkit import predict_reaction

for substrate, reagent in [("CCOC(C)=O", "NaOEt then H3O+"),
                           ("N1CCCCC1", "EtBr excess/NaOH")]:
    report = predict_reaction(substrate, reagent)
    for step in report["candidates"].iloc[0].changes["steps"]:
        print(step["template"], step["product"])
```

**EtBr excess/NaOH** and **MeI excess/NaOH** show how an amine can
keep reacting. A nitrogen with three carbon bonds can still donate its
lone pair. At four bonds it carries a positive charge and stops. The
counterion is listed separately. This is a possible endpoint, not a yield.

**NaOH then HCl** models a different operation: breaking an ester or amide.
An open chain gives two fragments in the same path. A ring can open into
one molecule. The product drawings use neutral amines for comparison;
in acid an amine can be protonated. To model a later acid chloride step,
select the carboxylic acid fragment and explicitly assume isolation and drying.

**HNO2/HCl** is recognized as the cold **NaNO2/HCl** diazotization
profile. Try `Nc1ccccc1` at **Temp (°C)** `3`. The charged intermediate
is shown without chloride. A later substitution is a separate reaction.

## Follow individual carbons

In **Reactions**, enter `CC(C)=CCC` and choose `KMnO4/heat`. Count the
hydrogens on each carbon of the double bond **before** cutting it. Under
hot, strongly oxidizing conditions with acid workup, zero gives a ketone,
one gives a carboxylic acid, and two gives carbon dioxide. Read the products
in one path together. Try `C1=CCCCC1`: cutting the ring leaves one connected
molecule. A carbon beside an aromatic ring can also oxidize.

```python
from organic_chemistry_toolkit import predict_reaction

for start in ("CC(C)=CCC", "C1=CCCCC1", "CC=CC"):
    print(predict_reaction(start, "KMnO4/heat")["candidates"].products.tolist())
```

Compare `CCCO` and `CC(O)C` with **Jones**. With enough aqueous oxidant,
the first forms an aldehyde that reacts with water and oxidizes further to
an acid. The second gives a ketone. Additional reactive sites can prevent
a confident preference.

For **Br2 excess/NaOMe**, load the example and inspect **Ordered steps**.
The carbon beside the ketone loses one hydrogen per substitution. The first
bromine makes the remaining hydrogen easier to remove. This example requires
one such CH2 and no hydrogen on the opposite alpha carbon. Methyl ketones
can undergo carbon–carbon cleavage instead.

## Where could electrons move?

Load **Resonance in an amide** and click **Map electrons**. In `C=CC(=O)N`,
atom 2 is the carbonyl carbon. Oxygen pulls electron density toward itself.
The neighboring nitrogen can share its lone pair with the carbonyl, reducing
the tendency of carbon 2 to accept electrons. Conjugation makes atom 0 a
second possible site. Look for the same evidence under **Reactions →
Orbital interactions to consider**.

- **Formal** is the integer charge in the input. **Partial** is a Gasteiger
  estimate in elementary charge units. A dash means unavailable.
- **Contributors** lists formal charges found for each atom in up to 16
  resonance drawings. Map label 1 corresponds to atom 0. Fewer separated
  charges can help stability, but the rows are neither populations nor
  separate molecules. The enumerator can miss contributors.
- **Induction** lists nearby electronegative atoms and bond distances.
  **Conjugated** lists neighbors connected by conjugated bonds. Adjacent
  C–H bonds may donate into a neighboring orbital by hyperconjugation;
  the count does not measure alignment. Check [Approach](APPROACH.md).
- Load **Proton transfer** to compare estimated acid and base classes
  across molecules. A log K range spanning zero cannot decide the direction.

## Discover and challenge a path

Load **Substitution or elimination**. Set **Move depth** to 2 and **State
cap** to 60. **Discover paths** explores up to that many steps and mixtures,
including the input. **Inspect path** shows the bond changes and arrows.
An integer is an atom, a pair is a bond, and all arrow indices start at
zero. [Worked examples and bounds](DISCOVERY.md).

Enter `CCO` as **Expected component**. The key is checked after search:
ethanol appears in one mixture, not the elimination alternative. This
checks one component, including intermediates or spectators, not a complete
product set. “Connectivity only” flags a stereo difference. The examiner
compares atom identity, isotopes, charge, bond changes, electron accounting,
move type and assigned backside inversion. Carbon edits show the two indices
and bond-order change. A consistent ledger cannot establish experimental
feasibility. Review proton transfer, solvent and steric access separately.

**Training rows** is optional. To see how analogues distinguish two sites,
enter `CC(Br)CCBr.[OH-]` as the mixture and paste this illustrative row:

```text
CCCBr.[OH-] | substitution | +
```

Each row is a different mixture from the query, a first-move name matching
the output, and `+` for observed support or `-` for a known failure. Use
one unambiguous example of that move per row (up to 100 rows). An unreported
outcome is not a negative. The nearest-neighbor model multiplies whole-mixture
and reactive-center Morgan fingerprint similarities. It averages signed
similarities over the nearest five examples of that move, retaining ties.
The primary site in this example resembles the training site more closely.
Only checked paths are ordered; a vote is not a probability. No model is
downloaded or saved, and accuracy on new reactions has not been established.

## Compare rates and equilibrium

Click **Compare energies** with the initial illustrative values. At 25 °C
the barrier for A is lower (45 versus 55 kJ/mol), but B is lower in free
energy (−20 versus −10 kJ/mol). Initial rate constants favor A; equilibrium
activities favor B. Both comparisons use `log10(A/B) = −(G_A−G_B)/(RT ln 10)`.
Use a common reactant zero and standard state. **Temperature °C** changes
the conversion, not the supplied energies. **Medium label** records the
solvent; supply data appropriate to that medium. Leave unknown pairs blank.
Parallel paths must have equal molecularity and transmission factors.

For proton transfer, clear the two energy fields. Enter `5 10` in **pKa
acid / conjugate acid**. The second number is for the protonated base.
The difference gives log10 K = 5, and ΔG° is about −28.54 kJ/mol at 25 °C.

**Run local xTB** needs an `xtb` executable on PATH. Enter one closed-shell,
fully stereo-specified molecule without isotope labels, up to 40 input atoms.
It requests a gas-phase GFN2 single point on one embedded geometry. The
electronic energy in hartree is neither an activation barrier nor a free
energy. Other controls work without xTB.

## Strategic disconnections

In **Retro → Compare routes**, **convergent** minimizes sequential stages
among plans found after stereo, inventory and requested selectivity checks.
Independent branches can share a stage. `strategic_disconnections` traces
surviving carbon bonds to the construction step and lists the actual inputs
with possible roles. A handle is a clue, not a guarantee of compatibility.
Compare addition to a carbonyl followed by oxidation with a nitrile route:

```python
import organic_chemistry_toolkit as octk
plan = octk.plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"],
    stock_only=True, max_steps=2, route_priority="convergent", show=False)
print(plan["routes"][["longest_branch", "strategic_disconnections"]])
```
## Inside a reaction prediction

In the reaction predictor, enter `CCCBr` as the substrate, `NaCCH` as
the reagent and `dry THF` as solvent. Select a product and open **Full
mixture and pair transfers**. The acetylide carbon can attack the primary
carbon or act as a base. In the first case the two carbon chains join.
In the second case a hydrogen is removed and a double bond forms.
The dry, unhindered case favors substitution qualitatively. Try 70 °C;
the model now leaves the competition open.

```python
from organic_chemistry_toolkit import predict_reaction

r = predict_reaction("CCCBr", "NaCCH", "dry THF")
print(r["candidates"][["mechanism", "products", "rank"]])
for path, history in r["discovered_paths"].items():
    print(path, history["input"], history["moves"], history["smiles"])
print(r["audit"]["geometry"])
print(predict_reaction("CCC(=O)Cl", "acyl chloride + nucleophile",
                       second="CN")["candidates"].products)
```

Path numbers start at one. Electron transfers refer to the displayed
mixture with hydrogen atoms added. Atom zero has map label 1. A pair
of indices denotes a bond. An omitted path means no exact match was
checked within scope. A matched path checks electron movement and
structure, not speed, yield or dominance. For an acid chloride, enter an
amine or alcohol as the second structure. The search assumes a second
amine equivalent or triethylamine, respectively, to accept the proton.

For eligible E2 reactions, **3D approach** checks the selected alpha/beta
carbon pair. For distinguishable ketone faces, request both faces in
the hydride prediction. A 1.2 Å probe tests crowding using 12 requested
conformers of a fully specified substrate up to 24 heavy atoms. Negative
clearance means overlap. A missing alignment does not rule out a reaction;
sample counts cannot establish a product ratio.

For the independent experimental exercise, see [Compare ligands](EXPERIMENTAL_RANK.md).
