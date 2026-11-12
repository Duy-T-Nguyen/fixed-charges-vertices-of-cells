"""Run every check; exit status 0 if all pass."""
import subprocess
import sys
import time
from pathlib import Path

here = Path(__file__).resolve().parent
status = 0
for script in ['check_examples.py', 'check_theorem_B.py', 'check_theorem_A.py', 'check_P3.py']:
    t = time.time()
    r = subprocess.run([sys.executable, script], cwd=here, capture_output=True, text=True)
    last = [line for line in r.stdout.splitlines() if line.strip()]
    print(f'{script:22s} {"PASS" if r.returncode == 0 else "FAIL"}  ({time.time() - t:.1f} s)')
    for line in last[-5:-1]:
        print('    ' + line)
    status |= r.returncode
sys.exit(status)
