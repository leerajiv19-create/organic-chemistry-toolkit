"""Reviewed teaching endpoints, in course menu order (not blind evaluation).

Each token is one lesson. A bar separates independent branches; a dot
keeps coproducts together. Stereochemical examples specify a displayed
representative, not a preference for that face.
"""
from collections import Counter

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._lecture_arrows import _shown_products
from organic_chemistry_toolkit._lecture_structures import _frames
from organic_chemistry_toolkit._lecture_view import _chapters, _lectures, _flow, _illustrated_path


_EXPECTED = {
    "CHMB41": {
        "2": "CC([O-])=O.O",
        "5": "CC(=[OH+])C.O CC([O-])=O.CO.[Na+] CC(Br)C BrCC",
        "6": """CC(Br)C BrC1(CC)CCCCC1 CC(Cl)(C)C(C)C BrC1(C)C(C)CCC1
                Br[C@@H]1CCCC[C@H]1Br BrCC(Br)(C)C C[C@@H](O)CBr BrCC(O)(C)C
                CC(O)C CCC(O)C COC(C)C CC(O)C OCCC OCCCC
                O=C(O)C[C@H](O)C(O)=O C1CO1.CC(O)=O O[C@@H]1CCCC[C@H]1O
                CCC C[C@H](Br)[C@@H](C)Br""",
        "7": r"""CC(Br)(Br)C CC(Br)(Br)C(Br)(Br)C CC(=O)CC CC(=O)CCC
                 O=CCCC O=CCCCC C/C=C\C C/C=C/C CCC#CC""",
        "8": "BrCC=CC C1CCC=CC1",
        "9": """CC[C@@H](C)O CC[C@@H](C)C#N CC[C@@H](C)N=[N+]=[N-]
                CC(C)(C)O CCC(C)(C)OCC CC=CC CC(C)=CC C=C(C)CC CC#C C1=CCCCC1
                CC(C)=C C=CC(O)CC|CCC=CCO|CC=CC=C.C[OH2+] COC(C)CC""",
        "10": """CC(Br)(C)C c1ccccc1CBr CCC(C)(C)Br CC[C@@H](C)Br
                 C[C@@H](Cl)CC.O=S=O CS(=O)(=O)OCC COCC CC(C)=C CC=CC C1=CCCCC1
                 CC(I)(C)C.CCO CI.OCCC|CI.CCI.O C1CO1 OCC(O)(C)C CC(O)COC O[C@@H]1CCCC[C@@H]1O""",
    },
    "CHMB42": {
        "1": """[cH-]1cccc1 Brc1ccccc1 Clc1ccccc1 c1ccccc1[N+](=O)[O-]
                c1ccccc1S(=O)(=O)O c1ccccc1C(C)=O c1ccccc1C(C)(C)C""",
        "2": """COc1ccc(Br)cc1 Cc1ccc(Br)cc1 Brc1cccc([N+](=O)[O-])c1
                CC(=O)Nc1ccc(Br)cc1 Brc1ccc(Cl)cc1 Brc1cccc(C(F)(F)F)c1
                COC(=O)c1cc(Br)ccc1 CC(C)(C)c1ccc(Br)cc1
                COc1c(Br)cc([N+](=O)[O-])cc1 COc1c(Br)cc(C)cc1
                Clc1ccccc1 Oc1ccc(N=Nc2ccccc2)cc1 Oc1cccc(C(=O)O)c1 CCNc1ccccc1[N+](=O)[O-]""",
        "3": """[CH2+]c1ccccc1.[CH2]C [Br].[CH2+]C [CH3].C[O+]=C
                O.[CH2][CH2+] [CH3].CC#[O+] C=C.C=C([OH+])C""",
        "5": "[2H]OCC.[OH3+]",
        "6": """CC(=O)OC(=O)c1ccccc1 CCOC(=O)c1ccccc1 CC(=O)OCC
                CCN(C)C(=O)c1ccccc1 CC(=O)NCC CC(=O)OCC.CC(=O)O CC(=O)N.CCO
                OCCCC(=O)NC CC(=O)O.CCO CC(=O)[O-].CCO.[Na+] OCCCC(=O)[O-].[Na+]
                CC(=O)OCC.O CC(=O)NCC.O CC(=O)O.[NH4+] CCC(=O)O.[NH4+] CC(=O)Cl.O=S=O""",
        "7–8": """CC(O)C CCCO CCC(O)(C)C CC(O)(C)C.CCO CC(O)(c1ccccc1)c1ccccc1.CO
                  CCC(=O)CCC CC(O)C#CC CC(O)(C)C#N OC1(C#N)CCCCC1 O=C1CCCCC1.[C-]#N
                  CC(O)C OC1CCCCC1 CCCO CCCO.CO CCCO CCC=O.CO
                  C/C=N/C CC/C=C/N(C)C CC(C)=NO CCC CCC(=NC)CC CC=C(N(C)C)CC
                  CCN(C)C C=[N+]1CCCC1|CN1[C@H](C)[C@@H](C)N(C)C1 CC(O)O CC1OCCO1
                  CC=O.OCCO CCC C/C=C/CC.O=P(c1ccccc1)(c1ccccc1)c1ccccc1
                  C=CC(O)(C)C|CC(=O)CCC BrCCC(=O)OC|CC=CC(=O)[O-].CO BrCCC1OCCO1""",
        "9": """OC1=CCCCC1 CC(=O)C C=CO|C=CO BrCC(=O)C
                O=C1C(Br)(Br)CCCC1|CC(=O)[O-].BrC(Br)Br CCC(=O)[O-].IC(I)I
                CC(Br)C(=O)O C=C([O-])C CC(=O)CCC O=C1C(CC)CCCC1 O=C1C(C(C)=O)CCCC1
                CC(=O)C(CCC(=O)C)C(C)=O CC(=O)CCCC(=O)C CC(O)CC=O CCC(O)C(C)C=O
                CC(=O)CC(O)(C)C CC=CC=O CCC=C(C)C=O CC(=O)C=Cc1ccccc1""",
        "10": """CC(=O)CC(=O)OCC CCOC(=O)CC(=O)c1ccccc1 O=CC1CCCCC1=O
                 CCOC(=O)C1CCCC1=O CC1=CC(=O)CCC1 O=C1C=C2CCCCC2CC1
                 CC(=O)C CCC(=O)O CCC(=O)C""",
        "11": """CC[NH3+].O C[N+](C)(C)C Oc1ccccc1.N#N C=CC.CN(C)C
                 CCCCCCCCC#N.[Br-].C[N+](C)(C)Cc1ccccc1 C=CC.CN(C)O CCCN
                 Brc1ccc[nH]1 O=[N+]([O-])c1cccnc1 CNc1ccccn1 CC(Br)c1ccccn1 O=c1cccc[nH]1""",
    },
}


def _key(smiles):
    return Counter(Chem.CanonSmiles(s) for s in smiles.split("."))


@pytest.mark.parametrize("course,units", [("CHMB41", _chapters), ("CHMB42", _lectures)])
def test_selected_lecture_endpoints(course, units):
    assert units.keys() == _EXPECTED[course].keys()
    for unit, lessons in units.items():
        for lesson, expected in zip(lessons, _EXPECTED[course][unit].split(), strict=True):
            pages, name, _, *inputs = lesson
            if inputs:
                report = _flow(inputs)
                selected = _illustrated_path(report, course, unit, pages)
                branches = report.get("branch_inputs", {selected: inputs})
                actual = [".".join(_shown_products(branch, report, number))
                          for number, branch in branches.items()]
                if "branch_inputs" in report:
                    assert selected == 1
                    assert set(branches) == set(report["steps"].path)
                    original = [seq.split()[-1] for seq in _frames[course][unit][pages].split("|")]
                    assert list(map(_key, original)) == list(map(_key, expected.split("|"))), (unit, name)
            else:
                actual = [seq.split()[-1] for seq in _frames[course][unit][pages].split("|")]
            assert list(map(_key, actual)) == list(map(_key, expected.split("|"))), (unit, name)
