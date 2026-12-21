# xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
#
# Checks the default minimum amount given to elements that the bulk composition does not contain (1e-11 mol).
# Below the Optima solver's floor, GEMS3K warns "N element(s) have less material than the solver's floor amount
# allows" and repairs the mass balance afterwards; the default is chosen above that for ordinary aqueous systems.

import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
import warnings

import xgems
from xgems import ChemicalEngine, ChemicalEngineDicts, Material

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(HERE, "gems3k", "CASHNK1", "1TCi+CH-dat.lst")
THERMOFUN_PROJECT = os.path.join(HERE, "gems3k", "Kaolinite-funjson", "pHtitr-dat1.lst")

OPTIMA = ChemicalEngine.builtWithOptima()


def recipe(engine):
    """1 kg of water with a little Ca and Si: the element Nit (nitrogen) is not in the recipe."""
    material = Material(engine, "m")
    material.add("H2O", 1.0, "kg")
    material.add({"Ca": 1e-3, "Si": 1e-3, "O": 3e-3})
    return material


class TestDefaultMinAmount(unittest.TestCase):

    def test_material_default(self):
        engine = ChemicalEngineDicts(PROJECT)
        material = recipe(engine)
        self.assertEqual(material.min_amount, 1e-11)
        self.assertEqual(material.b_dict()["Nit"], 1e-11)      # the absent element is at the default

    def test_material_value_can_be_changed(self):
        engine = ChemicalEngineDicts(PROJECT)
        material = recipe(engine)
        material.min_amount = 1e-15
        self.assertEqual(material.b_dict()["Nit"], 1e-15)
        material.min_amount = 0.0                                # no floor at all
        self.assertNotIn("Nit", {k: v for k, v in material.b_dict().items() if v > 0})

    def test_engine_default(self):
        engine = ChemicalEngineDicts(PROJECT)
        engine.clear()                                           # every element at the minimum amount
        self.assertEqual(engine.bulk_composition["Nit"], 1e-11)
        self.assertEqual(engine.bulk_composition["Ca"], 1e-11)


class TestWriteInputBeforeCalculation(unittest.TestCase):
    """A DBR written after a change of the input and before the calculation holds the new input."""

    def check(self, write, read):
        engine = ChemicalEngineDicts(PROJECT)
        new = dict(engine.bulk_composition)
        new["Ca"] = 2.0 * new["Ca"] + 1e-3
        engine.set_bulk_composition(new)
        self.assertTrue(engine.setPT(engine.pressure, engine.temperature))
        other = ChemicalEngineDicts(PROJECT)
        read(other, write(engine))
        for element, amount in new.items():
            self.assertAlmostEqual(other.bulk_composition[element], amount, delta=1e-12 * max(1.0, abs(amount)))

    def test_json_string(self):
        self.check(lambda e: e.writeDbrToJsonString(), lambda e, text: e.readDbrFromJsonString(text))

    def test_file(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "input-dbr.dat")

            def write(engine):
                engine.writeDbrToFile(path)
                return path
            self.check(write, lambda e, name: e.readDbrFromFile(name))

    def writeBoth(self, engine):
        """Writes the DBR as a file and as a string and returns the string."""
        with tempfile.TemporaryDirectory() as folder:
            engine.writeDbrToFile(os.path.join(folder, "input-dbr.dat"))
        return engine.writeDbrToJsonString()

    def test_write_to_a_missing_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "missing", "input-dbr.dat")
            for engine in (ChemicalEngine(PROJECT), ChemicalEngineDicts(PROJECT)):
                with self.assertRaises(RuntimeError):
                    engine.writeDbrToFile(path)

    def test_write_leaves_the_result(self):
        """A write between a change of the input and the calculation does not change the calculated composition."""
        engine = ChemicalEngineDicts(PROJECT)
        engine.equilibrate()
        solids = dict(engine.solids_elements_moles())
        T = engine.temperature
        new = dict(engine.bulk_composition)
        new["Ca"] = 2.0 * new["Ca"] + 1e-3
        engine.set_bulk_composition(new)
        engine.T = T + 5.0
        self.writeBoth(engine)
        self.assertEqual(dict(engine.solids_elements_moles()), solids)
        self.assertEqual(engine.temperature, T)
        self.assertEqual(engine.T, T + 5.0)                      # the new input is still there

    @unittest.skipUnless(ChemicalEngine.builtWithThermoFun(), "GEMS3K was built without ThermoFun")
    def test_write_at_a_temperature_outside_the_table(self):
        """ThermoFun data allow temperatures outside the exported table; such a result can be written."""
        engine = ChemicalEngineDicts(THERMOFUN_PROJECT)
        engine.T = 311.85
        self.assertTrue(engine.equilibrate().startswith("OK"))
        other = ChemicalEngineDicts(THERMOFUN_PROJECT)
        other.readDbrFromJsonString(self.writeBoth(engine))
        self.assertEqual(other.temperature, 311.85)


class TestTemperatureInput(unittest.TestCase):
    """A changed temperature is used by the calculation, and never replaced by the old one."""

    @unittest.skipUnless(ChemicalEngine.builtWithThermoFun(), "GEMS3K was built without ThermoFun")
    def test_thermofun_has_no_table_limit(self):
        self.assertTrue(ChemicalEngine(THERMOFUN_PROJECT).setPT(P=1e5, T=311.85))
        expected = ChemicalEngineDicts(THERMOFUN_PROJECT)
        expected.T = 311.85
        expected.equilibrate()
        for arguments in ((), (False,)):
            with self.subTest(arguments=arguments):
                engine = ChemicalEngineDicts(THERMOFUN_PROJECT)
                engine.T = 311.85
                self.assertTrue(engine.reequilibrate(*arguments).startswith("OK"))
                self.assertEqual(engine.temperature, 311.85)
                self.assertEqual(engine.system_gibbs_energy, expected.system_gibbs_energy)

    @unittest.skipUnless(ChemicalEngine.builtWithThermoFun(), "GEMS3K was built without ThermoFun")
    def test_warning_outside_the_table(self):
        """With ThermoFun data, the first T and P outside the table give one warning; inside the table there is none."""
        code = """
        import copy, numpy as np, xgems
        xgems.update_loggers(False, "log.txt", 3)
        engine = xgems.ChemicalEngine({project!r})
        T, P, b = engine.temperature(), engine.pressure(), np.array(engine.elementAmounts())
        {calls}
        """
        cases = {
            "engine.setPT(P, T); engine.equilibrate(T, P, b); engine.reequilibrate()": 0,
            "assert engine.setPT(P, 311.85)": 1,
            "engine.equilibrate(311.85, P, b)": 1,
            "engine.equilibrate(T, 5e6, b)": 1,
            "engine.setPT(P, 311.85); engine.reequilibrate(); engine.equilibrate(312.85, P, b)": 1,
            "xgems.update_loggers(False, 'log.txt', 4); engine.setPT(P, 311.85); "
            "xgems.update_loggers(False, 'log.txt', 3); engine.setPT(P, 311.85)": 1,
            "xgems.set_table_warning(False); engine.setPT(P, 311.85); engine.equilibrate(311.85, P, b)": 0,
            "xgems.set_table_warning(False); engine.setPT(P, 311.85); "
            "xgems.set_table_warning(True); engine.setPT(P, 311.85)": 1,
            "engine.setPT(P, 311.85); copy.copy(engine).equilibrate(311.85, P, b)": 1,
            f"e = xgems.ChemicalEngineDicts({THERMOFUN_PROJECT!r}); e.T = 311.85; e.reequilibrate()": 1,
            # a second engine: the warning is shown once in the process, and logged once for each engine
            f"e = xgems.ChemicalEngine({THERMOFUN_PROJECT!r}); engine.setPT(P, 311.85); e.setPT(P, 311.85)": (1, 2),
        }
        for calls, expected in cases.items():
            with self.subTest(calls=calls), tempfile.TemporaryDirectory() as folder:
                text = textwrap.dedent(code).format(project=THERMOFUN_PROJECT, calls=calls)
                proc = subprocess.run([sys.executable, "-c", text], cwd=folder, capture_output=True, text=True, timeout=300)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                path = os.path.join(folder, "log.txt")
                log = ""
                if os.path.exists(path):
                    with open(path) as f:
                        log = f.read()
                shown, logged = expected if isinstance(expected, tuple) else (expected, expected)
                self.assertEqual(proc.stderr.count("TableWarning"), shown, proc.stderr)
                self.assertEqual(log.count("is not in the exported table (T 298.15 K, P 100000 Pa)"), logged, log)

    @unittest.skipUnless(ChemicalEngine.builtWithThermoFun(), "GEMS3K was built without ThermoFun")
    def test_python_warning_outside_the_table(self):
        """The warning is also a Python TableWarning (a RuntimeWarning), once in the process."""
        for kind in (ChemicalEngine, ChemicalEngineDicts):
            with self.subTest(kind=kind.__name__), warnings.catch_warnings(record=True) as shown:
                warnings.simplefilter("always")
                xgems.set_table_warning(True)   # an earlier test can have shown it in this process
                engine = kind(THERMOFUN_PROJECT)
                engine.setPT(1e5, 298.15)
                engine.reequilibrate()
                self.assertEqual([str(w.message) for w in shown], [])
                engine.setPT(1e5, 311.85)
                engine.setPT(1e5, 312.85)
                engine.reequilibrate()
                self.assertEqual(len(shown), 1)
                self.assertIs(shown[0].category, xgems.TableWarning)
                self.assertTrue(issubclass(xgems.TableWarning, RuntimeWarning))
                self.assertIn("is not in the exported table", str(shown[0].message))
                self.assertIn("set_table_warning(False)", str(shown[0].message))
                # another engine in the same process: no second warning
                other = kind(THERMOFUN_PROJECT)
                other.setPT(1e5, 311.85)
                self.assertEqual(len(shown), 1)

    @unittest.skipUnless(ChemicalEngine.builtWithThermoFun(), "GEMS3K was built without ThermoFun")
    def test_python_warning_as_an_error(self):
        """With warnings as errors, each call outside the table raises and leaves the temperature unchanged."""
        xgems.set_table_warning(True)   # an earlier test can have shown it in this process
        engine = ChemicalEngine(THERMOFUN_PROJECT)
        T = engine.temperature()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for _ in range(2):
                with self.assertRaises(RuntimeWarning):
                    engine.setPT(1e5, 311.85)
                self.assertEqual(engine.temperature(), T)

    def test_table_limit(self):
        """Outside the table there are no data: the calculation fails and does not use the old temperature."""
        engine = ChemicalEngineDicts(PROJECT)
        self.assertFalse(engine.setPT(engine.pressure, 600.0))
        self.assertTrue(engine.equilibrate().startswith("OK"))
        engine.T = 600.0
        with tempfile.TemporaryDirectory() as folder, warnings.catch_warnings():
            warnings.simplefilter("ignore")                      # the failure report
            here = os.getcwd()
            os.chdir(folder)                                     # the failed input is saved there
            try:
                self.assertTrue(engine.reequilibrate().startswith("Failure"))
            finally:
                os.chdir(here)


@unittest.skipUnless(OPTIMA, "GEMS3K was built without Optima")
class TestFloorWarning(unittest.TestCase):

    CODE = """
    import os, sys, xgems
    from xgems import ChemicalEngineDicts, Material
    engine = ChemicalEngineDicts({project!r})
    {logging}
    engine.setSolverMode("aop")
    material = Material(engine, "m")
    material.add("H2O", 1.0, "kg")
    material.add({{"Ca": 1e-3, "Si": 1e-3, "O": 3e-3}})
    {setting}
    status = engine.equilibrate(298.15, 1e5, material)
    print("status", status, "mode", engine.solverMode(), "converged", engine.converged, "Nit", material.b_dict()["Nit"],
          "engine Nit", engine.bulk_composition["Nit"], "iterations", engine.num_iterations)
    """

    def floor_warnings(self, setting, logging='xgems.update_loggers(False, "log.txt", 3)'):
        with tempfile.TemporaryDirectory() as cwd:
            code = textwrap.dedent(self.CODE).format(project=PROJECT, setting=setting, logging=logging)
            proc = subprocess.run([sys.executable, "-c", code], cwd=cwd, capture_output=True, text=True, timeout=300)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            path = os.path.join(cwd, "log.txt")
            log = "(no log file)"
            if os.path.exists(path):
                with open(path) as f:
                    log = f.read()
            # the run's output and log are shown when an assertion fails
            return log.count("element(s) have less material"), f"{proc.stdout[-6000:]}{proc.stderr[-2000:]}\nlog:\n{log[-3000:]}"

    def test_no_floor_warning_with_the_default(self):
        count, output = self.floor_warnings("")
        self.assertEqual(count, 0, output)

    def test_floor_warning_below_the_floor(self):
        # 1e-17 mol is below the floor of the quick first try (1e-16 mol) and of the full solve,
        # so the warning comes whichever of the two gives the answer
        count, output = self.floor_warnings("material.min_amount = 1e-17")
        if count == 0:
            # show every solver message of the same run on the console
            _, output = self.floor_warnings("material.min_amount = 1e-17", 'xgems.update_loggers(True, "", 1)')
        self.assertGreater(count, 0, output)


    PY_CODE = """
    import xgems
    from xgems import ChemicalEngineDicts, Material
    xgems.update_loggers(False, "log.txt", 3)
    {setting}
    engine = ChemicalEngineDicts({project!r})
    engine.setSolverMode("aop")
    material = Material(engine, "m")
    material.add("H2O", 1.0, "kg")
    material.add({{"Ca": 1e-3, "Si": 1e-3, "O": 3e-3}})
    material.min_amount = 1e-17
    for T in (298.15, 299.15):
        engine.equilibrate(T, 1e5, material)
    other = ChemicalEngineDicts({project!r})
    other.setSolverMode("aop")
    other.equilibrate(298.15, 1e5, material)
    {after}
    """

    def python_floor_warnings(self, setting, after=""):
        with tempfile.TemporaryDirectory() as cwd:
            code = textwrap.dedent(self.PY_CODE).format(project=PROJECT, setting=setting, after=after)
            proc = subprocess.run([sys.executable, "-W", "always", "-c", code], cwd=cwd, capture_output=True, text=True, timeout=300)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            shown = [line for line in proc.stderr.splitlines() if "FloorWarning" in line and "Optima floor amount" in line]
            return len(shown), proc.stderr[-3000:]

    @unittest.skipUnless(OPTIMA, "GEMS3K was built without Optima")
    def test_python_floor_warning_once(self):
        """Elements below the Optima floor give one Python FloorWarning in the process, over two calls and two engines."""
        count, output = self.python_floor_warnings("")
        self.assertEqual(count, 1, output)
        self.assertIn("Nit", output)
        self.assertIn("set_floor_warning(False)", output)

    @unittest.skipUnless(OPTIMA, "GEMS3K was built without Optima")
    def test_python_floor_warning_again(self):
        """set_floor_warning(True) shows the next warning again."""
        count, output = self.python_floor_warnings("", "xgems.set_floor_warning(True); other.equilibrate(299.15, 1e5, material)")
        self.assertEqual(count, 2, output)

    @unittest.skipUnless(OPTIMA, "GEMS3K was built without Optima")
    def test_python_floor_warning_off(self):
        """set_floor_warning(False) switches the Python warning off."""
        count, output = self.python_floor_warnings("xgems.set_floor_warning(False)")
        self.assertEqual(count, 0, output)


if __name__ == "__main__":
    unittest.main()
