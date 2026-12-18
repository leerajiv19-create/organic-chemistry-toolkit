"""Second, separately locked Calgary set after whole-file overlap review."""
import sys
import json
from screen import HERE, cases, scan, write, sha, inputs

extra = {
    "F16.7Bii":["substitution","product","O=C(O)c1ccc(O)cc1","Williamson ether synthesis","CCBr"],
    "F19.7Bii":["substitution","product","c1ccccc1OC1CCCCC1","HI"],
    "W19.5":["enolate","acid","O=C1CCCCC1","O=C1OCCCC1","O=C1CCCCC1C#N"],
    "W18.5":["enolate","acid","O=C1CCCCC1","O=CC1CCCCC1","O=Cc1ccccc1"],
}


if __name__=="__main__":
    from predict import predict, source
    freeze = sys.argv[1:]==["--freeze"]
    if not freeze and sys.argv[1:]!=["--compare"]:
        raise SystemExit("use --compare or --freeze")
    if freeze:
        if (HERE/"extra_key.json").exists():
            raise FileExistsError("keys already present")
        for k,row in extra.items():
            if any(inputs(row)==inputs(prev) for prev in cases.values()):
                raise ValueError(k)
            cases[k]=row
        report = scan()
        print(report["flags"])
        if report!=json.loads((HERE/"extra_screen.json").read_text()):
            raise ValueError("screen drift")
    before = source()
    answers = {}
    for k,row in extra.items():
        try:
            answers[k]=predict(*row[1:])
        except ValueError as exc:
            answers[k]={"error":str(exc)}
    if before!=source():
        raise RuntimeError("source drift")
    if freeze:
        write(HERE/"extra.json",dict(requests=extra,answers=answers,source=before))
        write(HERE/"extra_lock.json",{n:sha(HERE/n) for n in
            ("extra.py","extra_screen.json","extra.json","lock.json","key.json")})
    else:
        first = json.loads((HERE/"extra.json").read_text())
        print("Same predictions:",answers==first["answers"],"Same source:",before==first["source"])
