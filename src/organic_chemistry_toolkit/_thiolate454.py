"""Activated benzene SNAr from an explicit, counterion-free thiolate."""

from . import _aryl_thiol453
from ._azine_routes import _HALIDES


_STEPS = tuple(f"activated {prefix}benzene substitution with a thiolate anion"
               for _, prefix in _HALIDES)


def _families():
    site = _aryl_thiol453._site()
    for name, (x, _) in zip(_STEPS, _HALIDES):
        yield (
            name,
            site + f"-[{x};D1;+0:2].[S-;D1;H0:3]-[CX4,c;+0:4]"
            ">>[c:1]-[SH0+0:3]-[*:4].[*H0-:2]",
            site + f"-!@[S;D2;X2;+0:3]-[CX4,c;+0:4]>>[c:1]{x}.[SH0-:3]-[*:4]",
            "One equivalent of preformed thiolate in polar aprotic solvent. "
            "Net SNAr ortho or para to cyano or nitro on benzene releases a "
            "halide ion. Compare activated sites, further substitution and "
            "disulfide formation; no preference assigned.",
            (x + "c1ccc(C#N)cc1", "CC[S-]"), ("CCSc1ccc(C#N)cc1", f"[{x}-]"),
        )


def _restrictions():
    neutral = _aryl_thiol453._restrictions()
    rules = {}
    for name, parent in zip(_STEPS, _aryl_thiol453._STEPS):
        blocked = neutral[parent].copy()
        del blocked["charged site other than nitro"]
        del blocked["multiple thiols"]
        del blocked["thiol on activated aryl halide"]
        rules[name] = {
            **blocked,
            "free thiol": "[SH]",
            "multiple thiolates": "[S-].[S-]",
            "thiolate on activated aryl halide": "[S-]." + _aryl_thiol453._site() + "-[F,Cl,Br,I]",
            "charged site other than thiolate or nitro":
                "[$([!+0]);!$([S-;D1;H0]);!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        }
    return rules
