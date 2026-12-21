# xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
#
# Checks the failure reports of xgems:
#  * a failed calculation shows its report as one RuntimeWarning, with the status, the error code and a tip,
#  * the first failed calculation writes a dump (a GEMS3K input set and the report) into the current directory,
#  * only the first report_max reports are shown, then one notice,
#  * xgems.set_failure_report(False) shows no report and writes no dump; lastError() still gives the message,
#  * set_failure_report takes report_bad (BAD results are reported only with report_bad=1).
#
# Each case runs in a fresh Python process in an empty directory, because the report limits are process-wide and
# the dump is written into the current directory. The failure is an element amount of zero.

import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(HERE, "gems3k", "CASHNK1", "1TCi+CH-dat.lst")

PROLOGUE = f"""
import warnings
import numpy as np
import xgems
from xgems import ChemicalEngine
engine = ChemicalEngine({PROJECT!r})
T, P, b = engine.temperature(), engine.pressure(), np.array(engine.elementAmounts())
bad = b.copy(); bad[0] = 0.0
def fail(n):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        status = [engine.equilibrate(T, P, bad.copy()) for _ in range(n)]
    return status, [str(x.message) for x in w if issubclass(x.category, RuntimeWarning)]
def categories(n):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        for _ in range(n):
            engine.equilibrate(T, P, bad.copy())
    return [x.category for x in w]
"""


def run_case(body):
    """Run PROLOGUE + body in a fresh process in an empty directory; return (stdout, files in the directory)."""
    with tempfile.TemporaryDirectory() as tmp:
        script = PROLOGUE + textwrap.dedent(body)
        res = subprocess.run([sys.executable, "-c", script], cwd=tmp, capture_output=True, text=True, timeout=600)
        if res.returncode != 0:
            raise AssertionError(f"case failed:\n{res.stdout}\n{res.stderr}")
        return res.stdout, sorted(os.listdir(tmp))


class TestFailureReport(unittest.TestCase):

    def test_default_report_and_dump(self):
        out, files = run_case("""
            status, msgs = fail(1)
            print("STATUS", status[0])
            print("NWARN", len(msgs))
            print("HAS", "Status 4" in msgs[0], "E20IPM" in msgs[0], "1e-9 mol" in msgs[0])
            print("REPORT", engine.failureReport() == msgs[0])
            """)
        self.assertIn("STATUS 4", out)
        self.assertIn("NWARN 1", out)
        self.assertIn("HAS True True True", out)
        self.assertIn("REPORT True", out)
        self.assertTrue(any(f.endswith("-dat.lst") for f in files), files)
        self.assertTrue(any(f.endswith("-report.txt") for f in files), files)

    def test_report_limit(self):
        out, files = run_case("""
            xgems.set_failure_report(True, 2, 0)
            status, msgs = fail(4)
            print("NWARN", len(msgs))
            print("NOTICE", "later failures are not shown" in msgs[-1])
            print("SWITCH", "set_failure_report(False)" in msgs[-1])
            print("KEPT", engine.failureReport() != "")
            """)
        self.assertIn("NWARN 3", out)
        self.assertIn("NOTICE True", out)
        self.assertIn("SWITCH True", out)
        self.assertIn("KEPT True", out)
        self.assertFalse(any(f.startswith("gems3k-failure") for f in files), files)

    def test_warning_class(self):
        out, _ = run_case("""
            cats = categories(1)
            print("CLASS", cats == [xgems.FailureWarning], issubclass(xgems.FailureWarning, RuntimeWarning))
            """)
        self.assertIn("CLASS True True", out)

    def test_report_bad_argument(self):
        out, files = run_case("""
            xgems.set_failure_report(True, report_bad=1)
            xgems.set_failure_report(True, report_bad=0)
            status, msgs = fail(1)
            print("NWARN", len(msgs))
            """)
        self.assertIn("NWARN 1", out)

    def test_reports_off(self):
        out, files = run_case("""
            xgems.set_failure_report(False)
            status, msgs = fail(2)
            print("NWARN", len(msgs))
            print("EMPTY", engine.failureReport() == "")
            print("ERROR", "E20IPM" in engine.lastError())
            """)
        self.assertIn("NWARN 0", out)
        self.assertIn("EMPTY True", out)
        self.assertIn("ERROR True", out)
        self.assertFalse(any(f.startswith("gems3k-failure") for f in files), files)

    def test_good_calculation_has_no_report(self):
        out, files = run_case("""
            fail(1)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                status = engine.equilibrate(T, P, b.copy())
            print("STATUS", status, "NWARN", len(w), "EMPTY", engine.failureReport() == "", engine.lastError() == "")
            """)
        self.assertIn("STATUS 2 NWARN 0 EMPTY True True", out)

    def test_time_is_set_when_the_warning_is_an_error(self):
        out, files = run_case("""
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                for call in (lambda: engine.equilibrate(T, P, bad.copy()), lambda: engine.reequilibrate()):
                    before = engine.elapsedTime()
                    try:
                        call()
                        print("NO ERROR")
                    except RuntimeWarning:
                        print("RAISED", engine.elapsedTime() != before)
            """)
        self.assertEqual(out.count("RAISED True"), 2, out)


if __name__ == "__main__":
    unittest.main()
