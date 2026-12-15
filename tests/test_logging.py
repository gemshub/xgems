# xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
#
# Checks that logging follows xgems.update_loggers(use_cout, logfile_name, log_level):
#  * the log files (ipmlog.txt, xGEMS.log, or the one named by the user) are created only when a message is written,
#  * the notes of the Optima solver are logged at debug level, so they reach the console, a log file, or
#    nowhere, depending on update_loggers, instead of being printed to the console unconditionally.
#
# Each case runs in a fresh Python process in an empty directory, because the loggers are process-wide and the
# files are created in the current directory. The Optima cases need GEMS3K built with Optima and are skipped
# without it. The trigger is a warm Optima calculation (sop) with a pH target of 25, which makes the Optima line
# search warn that its Newton step is not a descent direction. The result is BAD (pH 25 is not reached), and
# xGEMS shows a BAD result as a Python RuntimeWarning; that warning is ignored here, because it is not a log message.

import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

from xgems import ChemicalEngine

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(HERE, "gems3k", "CASHNK1", "1TCi+CH-dat.lst")
# a system whose ordinary solve logs nothing (CASHNK1 logs a warning: its CSHK phase has members that G cannot tell apart)
QUIET_PROJECT = os.path.join(HERE, "gems3k", "CalDolo", "CalcColumn-dat.lst")

OPTIMA = ChemicalEngine.builtWithOptima()
needs_optima = unittest.skipUnless(OPTIMA, "GEMS3K was built without Optima")

PROLOGUE = """
import numpy as np
import xgems
from xgems import ChemicalEngine
engine = ChemicalEngine({project!r})
T, P, b = engine.temperature(), engine.pressure(), np.array(engine.elementAmounts())
"""

NORMAL_SOLVE = "engine.equilibrate(T, P, b.copy())\n"
UNREACHABLE_PH = """
import warnings
warnings.filterwarnings("ignore", message=r"GEM_run\\(\\): BAD result", category=RuntimeWarning)
engine.equilibrate(T, P, b.copy())
engine.setSolverMode("sop")
engine.setpHTarget(25.0)
engine.equilibrate(T, P, b.copy())
"""


def console(out, err):
    """What was printed, without the line a modified Optima build prints when it is loaded (not a log message)."""
    return "".join(line for line in (out + err).splitlines(keepends=True)
                   if not line.startswith("[Optima] LOCAL MODIFIED BUILD"))


def run(code, project=PROJECT):
    """Run `code` in a new process in an empty directory.

    Returns (stdout, stderr, files created, {file: content}). The files are read after the process has ended,
    because the logger writes them out only then.
    """
    with tempfile.TemporaryDirectory() as cwd:
        proc = subprocess.run([sys.executable, "-c", textwrap.dedent(PROLOGUE.format(project=project) + code)], cwd=cwd,
                              capture_output=True, text=True, timeout=300)
        if proc.returncode != 0:
            raise AssertionError(f"subprocess failed:\n{proc.stderr}")
        files = sorted(os.listdir(cwd))
        contents = {f: open(os.path.join(cwd, f)).read() for f in files}
        return proc.stdout, proc.stderr, files, contents


class TestLogFiles(unittest.TestCase):

    def test_no_log_file_without_messages(self):
        # default logging, an ordinary solve that logs nothing: no file may appear
        out, err, files, contents = run(NORMAL_SOLVE, QUIET_PROJECT)
        self.assertEqual(files, [])

    def test_log_file_when_logging_is_on(self):
        # the control for the next test: with default logging, this solve writes a message to a log file
        out, err, files, contents = run(NORMAL_SOLVE)
        self.assertNotEqual(files, [])

    def test_no_log_file_when_logging_is_off(self):
        # the same solve as in the control: logging off, so no file may appear
        out, err, files, contents = run('xgems.update_loggers(False, "", 6)\n' + NORMAL_SOLVE)
        self.assertEqual(files, [])

    def test_user_log_file_is_created_on_first_message_only(self):
        out, err, files, contents = run('xgems.update_loggers(False, "mylog.txt", 3)\n' + NORMAL_SOLVE, QUIET_PROJECT)
        self.assertNotIn("mylog.txt", files)


@needs_optima
class TestOptimaWarnings(unittest.TestCase):

    def test_warning_is_silent_when_logging_is_off(self):
        out, err, files, contents = run('xgems.update_loggers(False, "", 6)\n' + UNREACHABLE_PH)
        self.assertNotIn("OPTIMA WARNING", console(out, err))
        self.assertNotIn("Optima:", console(out, err))
        self.assertEqual(files, [])

    def test_warning_is_silent_at_warning_level(self):
        # level 3 = warning: the Optima notes are debug messages and are not logged
        out, err, files, contents = run('xgems.update_loggers(True, "", 3)\n' + UNREACHABLE_PH)
        self.assertNotIn("Optima:", console(out, err))
        self.assertNotIn("log.txt", files)

    def test_warning_reaches_the_console_when_asked(self):
        out, err, files, contents = run('xgems.update_loggers(True, "", 1)\n' + UNREACHABLE_PH)
        self.assertIn("Optima:", console(out, err))
        self.assertIn("not a descent direction", console(out, err))
        self.assertNotIn("***OPTIMA WARNING***", console(out, err))   # no longer printed directly by Optima

    def test_warning_goes_to_the_log_file_not_the_console(self):
        out, err, files, contents = run('xgems.update_loggers(False, "log.txt", 1)\n' + UNREACHABLE_PH)
        self.assertEqual(console(out, err).strip(), "")              # nothing on the console
        self.assertIn("log.txt", files)
        self.assertIn("Optima:", contents["log.txt"])
        self.assertIn("not a descent direction", contents["log.txt"])


if __name__ == "__main__":
    unittest.main()
