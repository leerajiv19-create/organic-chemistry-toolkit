# Phase 42: independent endpoint evidence

## Play and export a mechanism

Open **Reactions → Predict**. Enter `CC(=O)O`
and type `EtOH, H+, heat` in **Typed reagent**. Leave Partner, Solvent,
temperature and Product formula blank. Click **Predict reaction** and
**Explain selected path**. **Show mechanisms** loads all supported paths;
**Replay path** switches between them without changing the ranking.

Use **Next step**, **Previous step**, the **Arrow step** slider or ▶ to
play. Read the arrows on the left and the resulting structures on the
right. Each pair of arrows in a proton transfer acts together: one makes
the new bond to H and the other returns electrons to the old donor.
The water molecule helps move protons. The alcohol oxygen joins the
ester, the original acid OH leaves as water in this path, and hydronium
returns. Excess alcohol and little water favor ester formation.

Expand **All mapped fragments** to follow the same atom when a drawing
rotates. Drawing atom 0 is SMILES map `:1`. Numbers in circles identify
arrows. The full ledger includes any reagents reserved for later workup.
**Export CDXML** creates a download link for the entire replay path,
including intermediates. Open the file in a CDXML editor to adjust the
drawings. RDKit checks molecular readback; native ChemDraw appearance
can vary. Only replayed steps are exported. A partial replay skips
unsupported steps.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CC(=O)O", "EtOH, H+, heat", show=False)
print(flow["steps"][["step", "action", "mapped_before", "mapped_after"]])
```

Now try `CCOC(C)=O` with `H3O+, heat` for acid hydrolysis, or choose
`NaOH/H2O (excess)` and clear Typed reagent. Acid gives acetic acid and
ethanol in the ledger. Base consumes one hydroxide per ester and leaves
acetate, sodium and ethanol. No acid workup is implied.

### Try unfamiliar combinations

In **Reactions → Predict**, leave Partner, Solvent and Temperature blank.
Use the following Substrate and Typed reagent pairs. A number followed
by a period begins a stage; `2 eq.` counts copies within that stage.

| Substrate | Typed reagent | What to check |
|---|---|---|
| `CC=CC` | `ozonolysis and reductive workup` | Two copies of ethanal. Switch to `oxidative ozonolysis` for two copies of acetic acid. |
| `CCOC(=O)CC` | `1. 2 eq. MeMgBr 2. H3O+` | Follow both methyl additions in the replay. The ketone reacts again before workup. |
| `CC1(C)CO1` | `H+, CH3OH` | Methanol preferentially opens the protonated ring at the tertiary carbon. The other site is an alternative. |
| `C[C@H](O)CC` | `TsCl, Et3N then NaCN` | Activation keeps the carbon configuration. Substitution inverts it and adds one carbon. Append `then LiAlH4 then water` to reduce the nitrile to an amine. |
| `O=C(O)CCCCCO` | `2-chloro-1-methylpyridinium, Et3N` | The acid forms a charged active ester. This prediction stops before the terminal OH can close a ring. |

The last three examples show products without elementary arrow playback.
For the amine, assume separate stages, dry reduction and isolation of
the neutral free base. The sign of a change in an R/S label alone does
not establish whether the ligands changed places.

### When the product is still charged

Try `CCCCBr` with `1 equivalent calcium carbide`. The formal substitution
adds two carbons and leaves a negative charge at the end of the triple
bond. This assumes one substitution under dry conditions. Water would
protonate the acetylide. The calcium ion is omitted.

Try `CCCC#N` with `NaOH, water, heat`. Prolonged hydrolysis keeps the
nitrile carbon and produces `CCCC(=O)[O-]`. The negatively charged group
is a carboxylate. The toolkit tracks ammonia separately and omits the
sodium ion. These two examples show net products without arrow playback.

For an example with playback, enter `C=Cc1ccccc1` and `CH2I2, Zn-Cu`.
The replay starts with the zinc reagent already formed. A new CH₂ joins
both alkene carbons while the benzene ring stays intact.

### Compare aldol addition and condensation

Enter `CC=O` (ethanal) once. Clear Typed reagent and select **self-aldol
addition**. Leave Partner blank: a second copy of the same aldehyde is
provided automatically. In step 1, base removes H next to the carbonyl.
The enolate is drawn with negative charge on oxygen. Its carbon end
attacks the second copy in step 2. Water protonates the new alkoxide in
step 3, giving `CC(O)CC=O`.

Now type `NaOH, heat` or choose **self-aldol condensation**. The first
three steps are the same. Removing another H forms the conjugate base
before hydroxide leaves (E1cB). Look for `CC=CC=O` plus water and
regenerated hydroxide. The new double bond is next to the carbonyl.
The result does not select E or Z. This example assumes aqueous base
and applies to simple straight-chain aldehydes and symmetric straight-chain
ketones. Try `CC(C)=O` for acetone. Bare `NaOH` does not specify this endpoint.

## Reading the checks

Open **Reactions**, predict a product and select a path to inspect its
independent endpoint review. Use **Show mechanisms** to check electron
movement separately when arrows are available. For example:

```python
import organic_chemistry_toolkit as octk

report = octk.predict_reaction("CCBr", "NaOH", "water")
print(report["audit"]["independent"])
flow = octk.generate_mechanism("CCBr", "NaOH", "water", show=False)
print(flow["steps"][["path", "step", "independent_electrons"]])
```

The result is a JSON-ready list in candidate order (one-based `path`).
An empty candidate table yields `[]`. Each grouped outcome counts all fragments
with multiplicity. The check uses the resolved reagent, template name, sites,
mechanism label and structures. It does not reuse predictor verdicts, graph
traces, formula strings or audit deltas. It does not filter or rerank candidates.

* `atom_delta` counts all elements including hydrogen, with isotopes included
  in element totals. `isotope_delta` counts labels separately. `charge_delta`
  is the net formal charge difference. All differences are products minus
  explicit inputs. Expected differences refer to the reported endpoint only;
  omitted reagents, workup and byproducts prevent a full balance claim.
  When an independently reconstructed endpoint has matching connectivity,
  counts and charge, review also compares isotope positions. Moving a
  label to a chemically distinct site fails even if `isotope_delta` agrees.
  Inventory-only checks cannot establish label positions.
* For selected alkyl halide displacements and eliminations, single unsaturation
  additions, carbonyl reductions and organometallic additions, independent
  graph edits supply expectations. `skeleton` compares carbon adjacency,
  ignoring bond order. `mechanism` compares the heavy-atom endpoint including
  bond orders and the mechanism label. It cannot establish a pathway, rate,
  anti-periplanar alignment, selectivity or electron flow.
* `stereo` checks specified geometry against the edited structure where
  supported. Backside substitution replaces the leaving ligand in its original
  neighbor slot and inverts the local tetrahedron regardless of CIP letters.
  New faces and unspecified sites are unresolved; `unassigned` counts
  potential product sites without an assignment.
* Selected additional profiles get only single-conversion composition and
  carbon adjacency checks. Compatibility screens cover tertiary SN2 crowding
  and protic quenching risks for selected reagents. A `caution` warrants review.
* Overall `status` is `fail` for a contradiction, `partial` for limited
  endpoint agreement, or `unknown` without an endpoint model. Individual
  `pass` values apply only to their named checks. `electron_replay` is always
  `not checked` in the endpoint report. No status certifies the reaction.

During arrow replay, `independent_electrons` compares the arrows with
changes in bonding and nonbonding electrons at each atom. A disagreement
with a comparable ledger withholds the path. Changes in atom indexing,
implicit hydrogen representation or aromatic normalization can leave the
comparison `unknown`. Agreement checks bookkeeping, not reaction rates.

Focused check: `& $HOME/.venv-synthesis/Scripts/python.exe -m pytest -q tests/test_independent_review.py`
