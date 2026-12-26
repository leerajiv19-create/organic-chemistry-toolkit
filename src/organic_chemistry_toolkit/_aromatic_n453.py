"""Monoarylation with explicit nitrogen partners and formal HX release."""

_ARYL = ("aryl bromide coupling with a primary arylamine",
         "aryl iodide coupling with a primary arylamine")
_HYDRAZINE = ("activated fluoroazine substitution with hydrazine",
              "activated chloroazine substitution with hydrazine")
_STEPS = _ARYL + _HYDRAZINE


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    # Either aryl group can be disconnected, but never open a carbazole.
    for name, atom in zip(_ARYL, ("Br", "I")):
        yield (
            name,
            f"[c;+0:1]-[{atom};D1;+0:2].[NH2;D1;+0:3]-[c;+0:4]"
            ">>[c:1]-[NH:3]-[c:4].[*H:2]",
            "[c;+0:1]-!@[NH;D2;+0:3]-!@[c;+0:4]"
            f">>[c:1]{atom}.[NH2:3]-[c:4]",
            "Pd with a suitable phosphine ligand and base; limiting aryl halide. "
            "Monoarylation only. Check steric hindrance, further N-arylation, "
            "dehalogenation and heteroaryl coordination. HX before base capture.",
            (atom + "c1ccccc1", "Nc1ccccc1"), ("c1ccc(Nc2ccccc2)cc1", atom),
        )

    site = _activated_ipso(*_AZINE_SITES)
    for name, atom in zip(_HYDRAZINE, ("F", "Cl")):
        yield (
            name,
            site + f"-[{atom};D1;+0:2].[NH2;D1;+0:3]-[NH2;D1;+0:4]"
            ">>[c:1]-[NH:3]-[NH2:4].[*H:2]",
            site + "-!@[NH;D2;+0:3]-[NH2;D1;+0:4]"
            f">>[c:1]{atom}.[NH2:3]-[NH2:4]",
            "Excess free hydrazine in alcohol; net mono-substitution ortho or "
            "para to an azine nitrogen. HX before capture. Compare further "
            "arylation, alternate sites and reduced activation by amino groups.",
            (atom + "c1ccncc1", "NN"), ("NNc1ccncc1", atom),
        )


def _restrictions():
    common = {
        "charged partner": "[!+0]",
        "alkyl leaving group": "[CX4][Cl,Br,I]",
        "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,I,F]",
        "free thiol or sulfide": "[SX2]",
        "epoxide": "[O;r3]",
        "free acid": "[C,S,P](=O)[OH]",
        "boron partner": "[#5]",
    }
    blocks = {}
    for name, other in zip(_ARYL, ("I", "Br")):
        blocks[name] = {
            **common,
            "other aryl halide": "c" + other,
            "amine on aryl halide": "c[Br,I].[NH2]",
            "multiple amino groups": "[NH2].[NH2]",
            "competing N-H": "[NH,nH]",
            "competing hydroxyl": "[OH]",
            "aldehyde": "[CH]=O",
        }
    for name, others in zip(_HYDRAZINE, ("Cl,Br,I", "F,Br,I")):
        blocks[name] = {
            **common,
            "other aryl halide": f"c[{others}]",
            "carbonyl or thiocarbonyl": "C=[O,S]",
            "nitrile": "C#N",
            "alkylamine": "[CX4][NH,NH2]",
            "hydrazine on electrophile": "c[Cl,F].NN",
        }
    return blocks
