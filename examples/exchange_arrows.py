"""Compare one-step electron ledgers with the complete departing fragments."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    for substrate, reagent, solvent in [
        ("CCOS(C)(=O)=O", "NaI", "acetone"),
        ("CCCBr", "NaCCH", "dry THF"),
    ]:
        report = octk.generate_mechanism(substrate, reagent, solvent=solvent, show=False)
        steps = report["steps"]
        assert len(steps) == (1 if reagent == "NaI" else 2)
        assert steps.verified.all() and steps.independent_electrons.eq("pass").all()
        for step in steps.itertuples():
            print(step.mechanism, step.action)
            print(step.before, "→", step.after)
            print(step.arrow_guide)
