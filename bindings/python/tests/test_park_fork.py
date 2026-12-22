"""``fit_park(parallel=True)`` in a forked child process.

A fork copies the memory of the parent but none of its threads, so a thread pool
that outlives a call is useless in the child, which waits for it forever.
"""

import os
import subprocess
import sys

import pytest

SCRIPT = """
import os
import signal

import numpy as np

from isodistrreg import fit_park

rng = np.random.default_rng(0)
x = rng.uniform(size=50)
y = rng.normal(size=50)
observed = np.ones(50, dtype=bool)

parent = fit_park(x, y, observed, parallel=True)
pid = os.fork()
if pid == 0:
    signal.alarm(20)  # kills the child if it hangs
    child = fit_park(x, y, observed, parallel=True)
    equal = all(np.array_equal(p, c, equal_nan=True) for p, c in zip(parent, child))
    os._exit(0 if equal else 1)
_, status = os.waitpid(pid, 0)
print("exit code of the child:", os.waitstatus_to_exitcode(status))
"""


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")
def test_parallel_fit_in_a_forked_child():
    out = subprocess.run(
        [sys.executable, "-W", "ignore", "-c", SCRIPT],
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    assert out.stdout.strip() == "exit code of the child: 0"
