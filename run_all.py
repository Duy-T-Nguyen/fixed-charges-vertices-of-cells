"""Runs all checks (four processes, about one minute) and exits with status 1 if one of them fails.

A line of the output that counts violations must be 0. A line that counts a control must be positive: it applies a
condition that is known to be wrong, so 0 would mean that the check cannot detect anything."""
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
A, B = "check_sections_2_3.py", "check_sections_4_7.py"
JOBS = [(A, "examples", 1), (A, "lemma21", 700), (A, "lemma32", 4000), (A, "theorems", 7000), (A, "remark", 14000),
        (A, "necessity", 30000), (B, "examples", 1), (B, "ex44", 1), (B, "cors", 20000), (B, "thm41", 6000),
        (B, "thm51", 15000), (B, "thm51nec", 9000), (B, "prop52", 4000), (B, "structure", 7000), (B, "lp", 40000)]
CONTROL = re.compile(r"control|classical statement")
ZERO = re.compile(r"violat|mismatch|not optimal|optimal set is not|optimal solution basic|optimum basic|is not 1|exists|"
                  r"attained at a corner|no integral solution|point is basic|does not meet|differs from|not TU$|wrong|"
                  r"!=|moved by more|that change the optimum")


def run(job):
    script, part, rounds = job
    r = subprocess.run([sys.executable, script, part, str(rounds), "1"], cwd=HERE, capture_output=True, text=True)
    bad = [] if r.returncode == 0 else [r.stderr[-500:]]
    for line in r.stdout.splitlines():
        m = re.fullmatch(r"  (.*): (\d+)", line)
        if m:
            label, n = m[1], int(m[2])
            if CONTROL.search(label):
                ok = n > 0
            elif "skipped" in label or label.endswith("of these A not TU"):
                ok = True
            else:
                ok = n == 0 if ZERO.search(label) else n > 0
            if not ok:
                bad.append(line)
    if part in ("examples", "ex44") and r.stdout not in (HERE / "expected_examples.txt").read_text():
        bad.append("output differs from expected_examples.txt")
    return job, r.stdout, bad


if __name__ == "__main__":
    failed = 0
    with ThreadPoolExecutor(4) as pool:
        for (script, part, _), out, bad in pool.map(run, JOBS):
            print(out, end="")
            print("  PASS\n" if not bad else "  FAIL\n    " + "\n    ".join(bad) + "\n")
            failed += bool(bad)
    print("all checks passed" if not failed else f"{failed} checks failed")
    sys.exit(bool(failed))
