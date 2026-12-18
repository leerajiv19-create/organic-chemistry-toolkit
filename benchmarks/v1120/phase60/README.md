# MIT 5.12 Spring 2005 exam 1, page 8

[Question](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/745ea00a96604c69350751ad548e1652_exam1_s05.pdf)
SHA-256 in `freeze.py`. The literal structure screen held out 13-right.
The six answers were locked and reproduced before retrieving the
[key](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/c1d12e5c5ca19340135dd629d8ebb423_exam1_key.pdf)
(SHA-256 `5b4a0a6ca2b73565b5e9676127743b1630b3952fb7185983a28f5ed9f4617506`).
Run `freeze.py` without arguments for a live comparison and `score.py` to
check the frozen results and independent signed-volume projection audit.

**3/5 frozen**. Count one check per molecule or pair, combining classification
and all required center labels. 13-left is achiral by symmetry of the two
long bridges. The engine warned of incomplete stereo and gave an unresolved
meso check; no credit. 13-middle has Br toward us and nitrile away. Its
two S assignments and chiral classification match. The trans cyclopentane
pair is enantiomeric and the final sawhorse/wedge pair diastereomeric.

In the middle Newman pair the viewing direction reverses between drawings.
My frozen left structure had the rear Br center inverted: projecting the
four ligand coordinates gives `@` for both centers on the left and `@@`
for both on the right. The incorrect input counts as a miss. Corrected
input gives enantiomers, **4/5 post-key**, with no engine change. The
excluded 13-right also had the rear tag reversed; it remains excluded.
These checks test supplied structures, not automatic drawing recognition.
