# Aryl pinacol boronate checks

Local V1.10.0 development, 2026-12-16. Original structural probes, not
textbook coverage. In the synthesis environment, registering the three
families in memory via `templates._family_rules()` before package wiring
gave **22 passed**: 19 focused cases and three existing family round trips.
After wiring, run `python -m pytest -q tests/test_boronate_families.py tests/test_disconnections.py -k "boronate or Miyaura"`.

| Rule | Forward candidate and exact inverse replay | Atom tracing |
| --- | --- | --- |
| Miyaura borylation | 4-bromoanisole + bis(pinacolato)diboron → 4-methoxyphenyl Bpin | Replace C–Br with C–B. All nine atoms of one Bpin group come from the explicit diboron input. |
| aryl pinacol boronate Suzuki coupling | 4-bromobenzonitrile + 4-methoxyphenyl Bpin → 4-cyano-4′-methoxybiphenyl | The new single bond joins the two ipso carbons. Halide and Bpin are omitted. Both assignments of the two aryl partners replay exactly. |
| aryl pinacol boronate hydrolysis | 4-methoxyphenyl Bpin → 4-methoxyphenylboronic acid | Retain aryl–B, omit the pinacol ligand and supply two OH oxygens from implicit water. |

The three independent stereo probes use a remote chiral 1-hydroxyethyl
group, iodides for both halide inputs and a remote E alkene on the Suzuki
electrophile. Exact isomeric products matched, with heavy-atom counts from
input 1 / input 2 / template of 9/9/0, 9/9/0 and 10/0/2 respectively.
No product was ranked as favored.

Negative controls exclude alkyl, vinyl and benzyl bromides, aryl fluoride
and chloride, mixed diboron esters, boronic acids, dimethyl and non-pinacol
cyclic esters, alkyl Bpin, tetrahedral borate and diboron as an aryl donor.
Inverse controls reject a glycol ester, a ring-bound biaryl bond and a
boronic acid monoester.

Only neutral aromatic carbon sites and intact pinacol groups are modeled.
Heteroaryl carbons can match; catalyst compatibility, competing sites,
hydrolysis equilibrium and protodeboronation need separate review.
Inverses nominate bromides, not iodides. The pre-integration legacy
`Suzuki coupling` pattern `B(O)O` also accepted the Bpin example; a legacy
match is not independent evidence. These checks cover candidate inclusion,
atom provenance and one-step replay, not balanced byproducts, mechanisms,
yield, selectivity or autonomous route discovery.
