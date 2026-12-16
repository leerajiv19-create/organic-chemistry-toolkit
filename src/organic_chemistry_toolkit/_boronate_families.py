"""Aryl pinacol boronates: explicit diboron stock and principal products."""


def _boronate_families():
    # Match a neutral five-membered ester with four terminal methyl groups.
    # Recursive matching carries the entire transferred ring along with B:2
    # without enumerating permutations of its equivalent methyl groups.
    gem = "[C;X4;+0]([CH3;+0])([CH3;+0])"
    ring = f"1-[O;X2;+0]-{gem}-{gem}-[O;X2;+0]-1"
    pin = f"B;X3;+0;$(B{ring})"
    ester = "B1OC(C)(C)C(C)(C)O1"
    halide = "[c;+0:1]-[Br,I;X1;+0]"
    anisyl = "COc1ccc(B2OC(C)(C)C(C)(C)O2)cc1"
    yield (
        "Miyaura borylation",
        f"{halide}.[{pin}:2]-!@[{pin}]>>[c:1]-[B:2]",
        f"[c;+0:1]-[{pin}:2]>>[c:1]Br.[B:2]-{ester}",
        "Pd catalyst and acetate base; aryl bromide or iodide with bis(pinacolato)diboron. "
        "Inverse proposes bromide; competing coupling is possible.",
        ("COc1ccc(Br)cc1", "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"), (anisyl,),
    )
    yield (
        "aryl pinacol boronate Suzuki coupling",
        f"{halide}.[c;+0:2]-[{pin}]>>[c:1]-[c:2]",
        f"[c;+0:1]-!@[c;+0:2]>>[c:1]Br.[c:2]-{ester}",
        "Pd catalyst, aqueous base; aryl bromide or iodide with aryl Bpin. "
        "Inverse proposes bromide; check competing sites and protodeboronation.",
        ("N#Cc1ccc(Br)cc1", anisyl), ("COc1ccc(-c2ccc(C#N)cc2)cc1",),
    )
    yield (
        "aryl pinacol boronate hydrolysis",
        f"[c;+0:1]-[B;X3;+0:2]{ring}>>[c:1]-[B:2](O)O",
        "[c;+0:1]-[B;X3;+0:2]([OH;+0])[OH;+0]>>[c:1]-[B:2]1OC(C)(C)C(C)(C)O1",
        "Aqueous acid with pinacol removal; reversible ester hydrolysis. "
        "Check acid sensitivity and protodeboronation.",
        (anisyl,), ("COc1ccc(B(O)O)cc1",),
    )
