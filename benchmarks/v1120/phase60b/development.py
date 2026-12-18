"""Post-key comparison. Keep the original scores and predictions immutable."""
from freeze import HERE, predict
from score import grade, groups, KEY


if __name__ == "__main__":
    live = predict(HERE.parents[2] / "src")
    for item, _, before, major in grade():
        condition, product = KEY[item]
        row = live[item][condition]
        target = groups([[product]])
        print(item, before, "->", int(target <= groups(row["candidates"])),
              "sole major:", int(target == groups(row["favored"])) if major != "" else "not scored")
