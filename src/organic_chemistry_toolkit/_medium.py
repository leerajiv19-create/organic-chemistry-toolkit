"""First-operation solvent evidence. Ordered workups stay in the reagent interpreter."""

from dataclasses import dataclass
from functools import lru_cache
import re

from ._condition_stages import _WORDS, _ordered


_ACIDS = frozenset({"hoac", "acoh", "aceticacid", "ch3cooh", "ch3co2h", "ethanoicacid",
                    "formicacid", "hcooh", "tfa", "trifluoroaceticacid", "hcl", "h2so4", "h3o+"})
_PROTIC = _ACIDS | {"h2o", "aqueous", "meoh", "etoh", "iproh", "isopropanol", "2propanol",
                    "tbuoh", "tertbutanol", "propanol", "1propanol", "butanol", "1butanol"}
_QUENCHED = {"LiAlH4", "DIBAL-H", "NaNH2", "NaCCH", "NaH", "KH", "LDA", "LDA (gamma)",
             "LDA (1 equiv)", "Mg then water", "acetylide then aqueous workup",
             "Gilman then H3O+", "LiAlH4 (excess) then H2O", "2 RLi, CuI"}
_BASES = {"NaOH", "NaOMe", "NaOEt", "NaOPr", "KOtBu", "NaOtBu"}
_AQUEOUS_MIXTURES = {
    "thf/h2o": {"NaBH4", "NaBH4 (excess)", "Hg(OAc)2 then NaBH4"},
    "acetone/h2o": {"Jones", "H2CrO4 (excess)"},
}
_AMOUNT = re.compile(r"(\d+(?:\.\d+)?)\s*(min(?:utes?)?|h(?:ours?|rs?)?|m|mm)", re.I)
_TRAILING = re.compile(rf"(?:,\s*|\s+(?P<for_time>for)\s+)(?P<value>{_AMOUNT.pattern})$", re.I)
_TIMES = {word: str(i) for i, word in enumerate(
    "one two three four five six seven eight nine ten eleven twelve".split(), 1)}
_TIMES.update(fifteen="15", twenty="20", thirty="30", forty="40", sixty="60")
_SPELLED_TIME = re.compile(r"\bfor ([a-z]+) (minutes?|hours?)\b", re.I)


def _first_annotations(label, solvent):
    """Move complete time/molarity annotations into the first medium only."""
    if not isinstance(label, str) or not isinstance(solvent, str):
        return label, solvent
    label = _SPELLED_TIME.sub(
        lambda m: f"for {_TIMES[m[1].lower()]} {m[2]}" if m[1].lower() in _TIMES else m[0], label)
    if not re.search(r"\d\s*[mh]", label, re.I):
        return label, solvent
    first, boundary, later = _ordered(label.strip()).partition(" then ")
    annotations = []
    while match := _TRAILING.search(first):
        if match["for_time"] and match["value"].lower().endswith("m"):
            break
        annotations.append(match["value"])
        first = first[:match.start()].rstrip()
    if not annotations or not first:
        return label, solvent
    return first + boundary + later, ", ".join(filter(None, (solvent, *reversed(annotations))))


@dataclass(frozen=True)
class _Medium:
    solvent: str
    components: tuple[str, ...]
    duration: str | None
    concentration: str | None

    @property
    def protic(self) -> bool | None:
        if _PROTIC.intersection(self.components):
            return True
        if self.components and set(self.components) <= {
            "thf", "ether", "dryether", "drythf", "dmf", "dmso", "acetone", "dcm", "mecn",
            "acetonitrile", "benzene", "toluene", "hexane", "chloroform", "chcl3", "ccl4",
        }:
            return False
        return None

    def exclusions(self, key: str, metals: set[str]) -> list[str]:
        """Withhold incompatible or unresolved mixtures before product generation."""
        if key in {"SOCl2", "SOCl2/acid"} and self.protic:
            return ["Water or alcohol can consume thionyl chloride and react with an acid chloride. "
                    "Isolate and dry the substrate before the separate activation step."]
        if key == "PBr3" and self.protic:
            return ["Protic solvent can consume PBr3 at phosphorus. Direct bromide substitution "
                    "cannot be inferred in this medium."]
        if self.protic and key in metals:
            return ["Protic solvent would quench the carbon donor before addition. "
                    "Enter the reaction solvent separately from the workup."]
        if self.protic and key in _QUENCHED:
            return ["Proton transfer consumes this reagent. Do not enter the later aqueous workup as solvent."]
        if key in _BASES and _ACIDS.intersection(self.components):
            return ["Acidic solvent neutralizes the base. No excess free base established for substitution or elimination."]
        if len(self.components) > 1 and key not in _AQUEOUS_MIXTURES.get(self.solvent, ()):
            return ["Mixed solvent: competition and composition are unresolved. "
                    "A later workup belongs in a separate reagent stage."]
        return []


@lru_cache(maxsize=256)
def _medium(text: str) -> _Medium:
    """Accept comma-separated time and molarity as metadata, never as rate evidence."""
    parts = []
    annotations = {}
    # N,N-dimethylformamide is a single solvent, not a mixture.
    text = re.sub(r"\bN,N-dimethylformamide\b", "DMF", text, flags=re.I)
    for item in re.split(r"[,;]", text.strip()):
        item = item.strip()
        if match := _AMOUNT.fullmatch(item):
            field = "concentration" if match[2] in {"M", "mM"} else "duration"
            if match[2].lower() in {"m", "mm"} and field != "concentration":
                raise ValueError("Use min for minutes, M or mM for molarity.")
            if field in annotations or float(match[1]) <= 0:
                raise ValueError(f"Supply one positive {field}.")
            annotations[field] = item
        elif item:
            parts.append(item)
    solvent = ", ".join(parts) if annotations else text
    names = []
    for item in parts:
        item = re.sub(r"^(?:aqueous|aq\.?|wet)\s+(?=\w)", "water/", item.casefold())
        item = re.sub(r"^aqueous(thf|acetone)$", r"water/\1", item)
        item = re.sub(r"\s+(?:and|in)\s+", "/", item)
        for part in re.split(r"[/&]|\s+\+\s+", item):
            word = part.strip().replace("₂", "2")
            name = re.sub(r"[\s-]", "", _WORDS.get(word, word))
            names.append("h2o" if name in {"aq", "aq.", "aqueous"} else name)
    if names == ["h2o"] and solvent.strip().casefold() not in {"aqueous", "water", "h2o"}:
        solvent = "water"
    elif len(names) == 2 and "h2o" in names:
        pair = "/".join(sorted(names, key=lambda name: name == "h2o"))
        if pair in _AQUEOUS_MIXTURES:
            solvent = pair
    return _Medium(solvent, tuple(names), annotations.get("duration"), annotations.get("concentration"))
