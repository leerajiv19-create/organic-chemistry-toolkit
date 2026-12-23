"""Recognize drawing references and output requests without interpreting reagent names."""

import re


_SUBJECT = (
    r"(?:the|this) (?:(?:indicated|illustrated|drawn|given|pictured|depicted|starting) )?"
    r"([a-z]+(?: [a-z]+)??)"
    r"(?: (?:above|below|shown|depicted|pictured|as drawn|illustrated|drawn|in the (?:figure|drawing))"
    r"(?: here| above| below)?)?"
)
_COMMAND = (r"(?:draw|show|include|give|predict|identify|list|supply|sketch|write|indicate|"
            r"determine|which|what(?: is| are)?)")
_REPRESENTATION = (r"(?:structure|constitution|constitutional formula|connectivity|configuration|"
                   r"stereochemistry)")
_SCOPE = (r"(?:(?:major|principal|predominant|final|organic|constitutional|substrate-derived|"
          r"cleavage|ring-opening|acyl|substitution|reduction|oxidation) )*"
          r"(?:products?|fragments?|compounds?|alcohols?|liberated alcohol|stereoisomers?|isomer|cycloadduct)")
_STYLE = (r"(?:counts|multiplicity|stereo(?:chemistry)?|configuration|connectivity|"
          r"(?:(?:alkene|double-bond) )?geometry)")
_MODIFIER = (rf"(?:,? (?:(?:with|including|showing|indicating) )?(?:its |their )?{_STYLE}"
             r"(?: only| where applicable)?| without specifying (?:configuration|stereochemistry))")
_TASK = (rf"(?:(?:the )?{_REPRESENTATION} of )?(?:the |all |both |every )?"
         rf"(?P<scope>{_SCOPE})")
_REQUEST = re.compile(
    rf"^(?:(?:major(?: product)?|products?)\s*:\s*|{_COMMAND} {_TASK}(?:{_MODIFIER})?,?"
    r"(?: (?:is |are |would you |should |should you )?(?:obtained|formed|results|resulting|expected|"
    r"recovered|isolated|isolate|expect|forms?|predominates?|present|derived|draw))? "
    r"(?:with|from|after|upon|of|on|for|when|if|by|as|following) )", re.I)
_OUTPUT_CLAUSE = re.compile(
    rf"(?:{_COMMAND} |(?=(?:(?:all|both|major|principal|final|organic|the) )*products?\b)){_TASK}"
    r"(?: (?:forms?|results?|predominates?|derived|come|(?:is|are) (?:obtained|formed|expected|favored|isolated)))?"
    r"(?: from (?:the |this )?(?:two portions of the |drawn |shown |starting )?(?P<subject>[a-z]+(?: [a-z]+)?))?"
    rf"(?:{_MODIFIER})?[.?]?", re.I)
_DRAWING_TASK = re.compile(
    rf"(?:which|what) {_TASK} (?:does|will|would) {_SUBJECT} (?:give|form|furnish|yield)\??", re.I)
_DETAIL = re.compile(
    r"[.?;] (?:(?:indicate|specify|show|include|draw) (?:just )?(?:its |the |any )?(?:stereochemistry|stable tautomer|"
    r"configuration(?: at the reacting (?:carbon|center))?|geometry of (?:any|the) double bond|"
    r"(?:alkene|double-bond) geometry|connectivity(?: only)?)|only connectivity is required|"
    r"(?:ignore|omit) (?:stereochemistry|stereochemical detail))[.?]?$", re.I)


def _final_operation(text):
    """Return an explicit workup, retaining redox qualifiers for chemical validation."""
    operation = re.fullmatch(r"(oxidation|work-?up|quenching|treatment) with (.+)", text, re.I)
    if operation:
        return text if operation[1].lower() == "oxidation" else operation[2]
    medium = re.fullmatch(r"(?:an? )?(aqueous (?:ammonium chloride|nh4cl)) "
                          r"(?:work-?up|quench)( at .+)?", text, re.I)
    if medium:
        return medium[1] + (medium[2] or "")


def _output_clause(text, substrate, check_subject):
    """Strip only complete trailing tasks; preserve punctuation within chemical stages."""
    notes = []
    detail = _DETAIL.search(text)
    if detail:
        notes.append("Output requested: " + detail[0][2:])
        text = text[:detail.start()]
    conditions, separator, suffix = text.rpartition(";")
    if ". " in suffix:
        conditions, separator, suffix = text.rpartition(". ")
    if not separator and text.lower().startswith("with "):
        conditions, _, suffix = text[5:].rpartition(", ")
        if conditions and (task := _DRAWING_TASK.fullmatch(suffix)):
            check_subject(task[2], substrate)
            return conditions, [*notes, f"Output requested: {suffix}"]
    if not separator and re.match(r"(?:when|if|after|upon|on) ", text, re.I):
        conditions, separator, suffix = text.partition(" ")[2].rpartition(", ")
    if separator and conditions.strip() and (task := _OUTPUT_CLAUSE.fullmatch(suffix.strip())):
        if task["scope"].lower() == "alcohol" and suffix.lower().strip().startswith("include "):
            return text, notes
        check_subject(task["subject"], substrate)
        return conditions.strip(), [*notes, f"Output requested: {suffix.strip()}"]
    if separator and conditions.strip():
        # A task can name a final operation. Only append an explicit
        # workup, or confirm an operation already present in the body.
        tail = suffix.strip().removesuffix("?").removesuffix(".")
        if tail.lower().startswith("after "):
            operation, _, question = tail[6:].rpartition(", ")
        else:
            question, _, operation = tail.partition(" after ")
        if operation and (task := _OUTPUT_CLAUSE.fullmatch(question)):
            if workup := _final_operation(operation):
                check_subject(task["subject"], substrate)
                return conditions.strip() + " then " + workup, [
                    *notes, f"Output requested: {question}"]
        end = re.fullmatch(r"(.+?) (after aqueous workup|after acidification|of hydrolysis)[.?]?",
                           suffix.strip(), re.I)
        if end and (task := _OUTPUT_CLAUSE.fullmatch(end[1])):
            check_subject(task["subject"], substrate)
            operation = end[2].lower()
            if operation == "after aqueous workup":
                conditions = conditions.strip() + " then aqueous workup"
            elif operation == "after acidification" and "acidify with " not in conditions.lower():
                return text, notes
            elif operation == "of hydrolysis" and not re.search(r"\b(?:hydroly[sz]e|water|aqueous)\b", conditions, re.I):
                return text, notes
            return conditions.strip(), [*notes, f"Output requested: {suffix.strip()}"]
    return text, notes


_REAGENT_FIRST = re.compile(
    rf"(?:(?:add|adding) (.+?) to |(.+?) (?:is|was) added to |"
    rf"(?:pass|passing) (.+?) through (?:a solution of )?|(.+?) is passed through (?:a solution of )?){_SUBJECT}"
    r"((?: in | at | for |, | then | followed by | and then ).*|[.?]?)", re.I)
_ALCOHOL_SOLUTION = re.compile(
    rf"add (.+?) to (?:a|an) (methanolic|ethanolic) solution of {_SUBJECT}( at .+)?", re.I)
_SOLUTION = re.compile(
    rf"a solution of {_SUBJECT} in ([a-z]+(?: [a-z]+)?) (?:is|was) (?:treated|mixed|stirred) with "
    r"(.+?)(?= for | at | then | followed by |[.?]?$)(.*)", re.I)
_REFLUX = re.compile(rf"a solution of {_SUBJECT} and (.+?) (?:is|was) heated at reflux[.]?", re.I)
_TO_SOLUTION = re.compile(
    rf"to a solution of {_SUBJECT} in ([a-z]+(?: [a-z]+){{0,2}}) at ([+−-]?\d+(?:\.\d+)?\s*°C),? "
    r"add (.+?)\. (?:allow the mixture to reach|warm to) (room temperature|rt) before (.+?)[.]?", re.I)


def _reagent_first(text, substrate, check_subject):
    """Keep both sides of a drawing reference, including media and later operations."""
    if solution := _ALCOHOL_SOLUTION.fullmatch(text):
        check_subject(solution[3], substrate)
        solvent = "MeOH" if solution[2].lower() == "methanolic" else "EtOH"
        return f"{solution[1]} in {solvent}{solution[4] or ''}"
    if addition := _TO_SOLUTION.fullmatch(text):
        check_subject(addition[1], substrate)
        return f"{addition[4]} in {addition[2]}, {addition[3]} to {addition[5]} then {addition[6]}"
    if solution := _SOLUTION.fullmatch(text):
        check_subject(solution[1], substrate)
        return solution[3] + " in " + solution[2] + solution[4]
    if reflux := _REFLUX.fullmatch(text):
        check_subject(reflux[1], substrate)
        return reflux[2] + ", reflux"
    match = _REAGENT_FIRST.fullmatch(text)
    if not match:
        return None
    check_subject(match[5], substrate)
    return next(group for group in match.groups()[:4] if group) + match[6]
