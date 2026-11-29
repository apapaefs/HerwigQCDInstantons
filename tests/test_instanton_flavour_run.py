"""Opt-in Herwig 7.3 test of fixed and automatic KKS flavour runs.

Activate Herwig, make CT14lo available in LHAPDF, and run
    python3 tests/test_instanton_flavour_run.py
Install the current Instantons.so on Herwig's plugin search path.
"""

from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EVENTS = 4
SEED = 34567

# mode, configured pair count, MHatMin, MHatMax, expected actual pairs
# Use a different fixed and automatic choice in each overlapping mass window.
CASES = (
    (None, None, 11, 12, 4),  # Omit both switches to exercise the interface defaults.
    ("VariableKKS345", 5, 11, 12, 3),
    ("VariableKKS345", 3, 30, 40, 4),
    ("VariableKKS345", 3, 110, 130, 5),
    ("FixedKKS", 4, 11, 12, 4),
    ("FixedKKS", 5, 30, 40, 5),
    ("FixedKKS", 3, 110, 130, 3),
)


def run_case(directory, mode, configured, low, high, expected):
    label = f"interface defaults, {low}–{high} GeV"
    card = "read Inputs/LowMass/snippets/common.in\n"
    if mode is not None:
        label = f"{mode}, NQuarkPair={configured}, {low}–{high} GeV"
        card += f"set /Herwig/MatrixElements/MEInstanton:QuarkPairs {mode}\n"
        card += f"set /Herwig/MatrixElements/MEInstanton:NQuarkPair {configured}\n"
    card += f"""set /Herwig/MatrixElements/MEInstanton:NAdditional 1
set /Herwig/Cuts/InstantonCuts:MHatMin {low}*GeV
set /Herwig/Cuts/InstantonCuts:MHatMax {high}*GeV
set /Herwig/Partons/InstantonPDF:PDFName CT14lo
set /Herwig/EventHandlers/EventHandler:CascadeHandler NULL
set /Herwig/EventHandlers/EventHandler:HadronizationHandler NULL
set /Herwig/EventHandlers/EventHandler:DecayHandler NULL
set /Herwig/Generators/EventGenerator:PrintEvent {EVENTS + 1}
set /Herwig/Samplers/FlatBinSampler:NIterations 1
set /Herwig/Samplers/FlatBinSampler:InitialPoints 300
"""
    if mode == "VariableKKS345" and expected == 5:
        # Local cuts on the subprocess override the event handler's 3F window.
        card += """
cp /Herwig/Cuts/InstantonCuts /Herwig/Cuts/SubprocessCuts
set /Herwig/MatrixElements/SubProcess:Cuts /Herwig/Cuts/SubprocessCuts
set /Herwig/Cuts/InstantonCuts:MHatMin 11*GeV
set /Herwig/Cuts/InstantonCuts:MHatMax 12*GeV
"""
    card += "saverun Flavour /Herwig/Generators/EventGenerator\n"
    (directory / "case.in").write_text(card)
    for stage, args in (("read", ["-I", str(ROOT), "case.in"]),
                        ("run", ["-N", str(EVENTS), "-s", str(SEED), "Flavour.run"])):
        result = subprocess.run(["Herwig", stage, *args],
                                cwd=directory, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(f"{label}: Herwig {stage} exited {result.returncode}\n"
                               + (result.stdout + result.stderr)[-2500:])

    log = (directory / f"Flavour-S{SEED}.log").read_text()
    events = re.split(r"^Event number (\d+) \(id:", log, flags=re.MULTILINE)
    records = dict(zip(map(int, events[1::2]), events[2::2]))
    if set(records) != set(range(1, EVENTS + 1)):
        raise AssertionError(f"{label}: unexpected event numbers {sorted(records)}")
    quarks = sorted([*range(1, expected + 1), *range(-expected, 0)])
    for number, event in records.items():
        hard = re.search(r"^Primary sub-process performed by MEInstanton\n--- incoming:\n"
                         r"(.*?)^--- outgoing:\n(.*?)^-----", event, re.DOTALL | re.MULTILINE)
        if not hard:
            raise AssertionError(f"{label}: no primary MEInstanton subprocess in event {number}")
        ids = r"^\s*\d+\s+\S+\s+(-?\d+)\s+\["
        incoming, outgoing = [list(map(int, re.findall(ids, rows, re.MULTILINE)))
                              for rows in hard.groups()]
        if incoming != [21, 21] or sorted(i for i in outgoing if i != 21) != quarks:
            raise AssertionError(f"{label}: event {number} has {incoming} -> {outgoing}")
    print(f"{label}: saved, reloaded and verified {EVENTS} gg events with {expected} pairs")


if __name__ == "__main__":
    for case in CASES:
        with TemporaryDirectory(prefix="herwig-flavour-") as work:
            run_case(Path(work), *case)
