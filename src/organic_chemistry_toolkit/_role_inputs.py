"""Identify component functions without treating an unknown mixture as a reaction."""

from ._condition_stages import _component, _equivalents, _ordered, _stages
from ._reagent_interpreter import _DONORS, _FLUOROALKENE, _ion_pair, _text
from ._role_engine import _ACTIVATORS, _APROTIC, _NAMES, _donor, _drawn_stage

_FUNCTIONS = {
    "hydride donor; water-sensitive": {"lialh4", "dibal-h", "alh4-", "[alh4-]", "tetrahydridoaluminate"},
    "carbon nucleophile; strong base": {"hc≡c-", "h-c≡c-", "hc#c-", "h-c#c-", "acetylide ion", "ethynyl anion"},
    "mild hydride donor": {"nabh4"},
    "proton donor": {"h+", "h3o+", "dilute h3o+", "hcl", "h2so4", "h3po4", "catalytic acid"},
    "protic medium or proton source": {"meoh", "etoh", "h2o", "tbuoh", "tert-butanol"},
    "lone-pair donor: [Br-]": {"br-", "bromide ion", "bromide anion"},
    "neutral workup": {"neutralize", "neutralise", "neutralize to ph 7", "neutralise to ph 7", "ph 7"},
    "water for workup": {"aqueous workup"},
    "ammonium proton source": {"nh4cl(aq)"},
    "base and possible nucleophile": {"naoh", "koh", "oh-", "-oh", "[oh-]", "naome", "naoet",
                                      "aqueous naoh", "aqueous koh", "aqueous hydroxide"},
    "acid scavenger": {"et3n", "pyridine"},
    "strong base": {"nah", "lda", "nanh2", "kotbu"},
    "leaving-group activator": set(_ACTIVATORS),
    "polar aprotic medium": {*_APROTIC, "acetone"},
    "ether medium": {"ether", "thf", "dry ether", "dry thf"},
    "chlorinated medium": {"dcm", "ccl4"},
    "oxidant": {"pcc", "dmp", "o3", "h2o2", "kmno4", "mcpba", "oso4", "h2cro4", "chromic acid"},
    "electron donor": {"na", "2 na"},
    "magnesium for insertion into a carbon–halogen bond": {"mg", "mg°", "mg⁰", "magnesium"},
    "diol for carbonyl protection": {"ethylene glycol", "ethylene glycol h2so4 (catalytic)"},
    "aqueous acid for deprotection": {"excess h2o h2so4 (catalytic)"},
    "ammonia; possible medium or proton source": {"nh3", "nh3(l)"},
    "alkyne activation by Hg(II)": {"hgso4"},
    "radical initiator": {"roor"},
    "Lewis acid": {"alcl3", "febr3", "fecl3", "cecl3"},
    "hydrogenation catalyst": {"pd/c", "pt/c", "pd-c", "pt-c", "pd", "pt", "lindlar"},
    "hydrogen source": {"h2", "d2", "excess h2"},
    "borane source": {"bh3", "bh3-thf", "sia2bh", "9-bbn"},
    "halogen source": {"br2", "cl2", "nbs"},
    "energy input": {"heat", "reflux", "hv"},
    "alkene; possible dienophile": _FLUOROALKENE,
}
_LOOKUP = {token: role for role, tokens in _FUNCTIONS.items() for token in tokens}


def _describe(label):
    """Stage-local hypotheses only. Preserve quantities and unknown components."""
    result = []
    raw = _ordered(" ".join(label.split())).split(" then ")
    for i, tokens in enumerate(_stages(_ordered(_text(label))), 1):
        if i <= len(raw) and "[" in raw[i-1] and (op := _drawn_stage(raw[i-1])):
            result.append({"stage": i, "component": op.feed, "role": "lone-pair donor"})
            if op.medium:
                result.append({"stage": i, "component": op.medium, "role": _LOOKUP[op.medium]})
            continue
        for token in tokens:
            dose = _equivalents(token)
            bare = _component(dose[0]) if dose else token
            name = _NAMES.get(bare, _ion_pair(bare))
            role = _LOOKUP.get(name)
            if not role:
                from ._carbon_transfer import _electrophile
                from ._carbonyl_names import _carbonyl
                if _electrophile(name) or _carbonyl(name):
                    role = "electrophile for carbon transfer"
            if name in _DONORS:
                role = "carbon donor; proton sensitive"
            elif not role and (ion := _donor(name)):
                role = "lone-pair donor: " + ion
            result.append({"stage": i, "component": token, "role": role})
    return result
