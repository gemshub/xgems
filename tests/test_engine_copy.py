# xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
#
# Checks that a copy of an engine calculates as the engine itself, without reading files,
# and that a change to the copy does not change the engine.

import copy
import os
import unittest

import numpy as np
from xgems import ChemicalEngine

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(HERE, "gems3k", "CASHNK1", "1TCi+CH-dat.lst")
THERMOFUN_PROJECT = os.path.join(HERE, "gems3k", "Kaolinite-funjson", "pHtitr-dat1.lst")

OPTIMA = ChemicalEngine.builtWithOptima()
WARM_MODES = ("sia", "sop", "shp") if OPTIMA else ("sia",)

# GEMS3K status codes of a good result
OK = {"aia": 2, "sia": 6, "aop": 11, "sop": 15, "hop": 23, "shp": 27}


class TestEngineCopy(unittest.TestCase):

    def setUp(self):
        self.engine = ChemicalEngine(PROJECT)
        self.T = self.engine.temperature()
        self.P = self.engine.pressure()
        self.b = np.array(self.engine.elementAmounts())
        # a second input, close to the first
        self.b2 = self.b * 1.001

    def assertSameResult(self, a, b):
        self.assertEqual(a.numIterations(), b.numIterations())
        np.testing.assert_array_equal(np.array(a.speciesAmounts()), np.array(b.speciesAmounts()))
        self.assertEqual(a.systemGibbsEnergy(), b.systemGibbsEnergy())

    def test_copy_of_a_new_engine(self):
        other = ChemicalEngine(self.engine)
        self.assertEqual(self.engine.equilibrate(self.T, self.P, self.b.copy()), OK["aia"])
        self.assertEqual(other.equilibrate(self.T, self.P, self.b.copy()), OK["aia"])
        self.assertSameResult(self.engine, other)

    def test_copy_starts_warm_from_the_last_result(self):
        """The first warm call of the copy is warm and gives what the engine gives on the same input."""
        for mode in WARM_MODES:
            with self.subTest(mode=mode):
                engine = ChemicalEngine(PROJECT)
                engine.setSolverMode(mode)
                engine.equilibrate(self.T, self.P, self.b.copy())
                other = ChemicalEngine(engine)
                self.assertEqual(other.solverMode(), mode)
                self.assertEqual(engine.equilibrate(self.T, self.P, self.b2.copy()), OK[mode])
                self.assertEqual(other.equilibrate(self.T, self.P, self.b2.copy()), OK[mode])
                self.assertSameResult(engine, other)

    def test_python_copy_functions(self):
        self.engine.setSolverMode("sia")
        self.engine.equilibrate(self.T, self.P, self.b.copy())
        copies = (copy.copy(self.engine), copy.deepcopy(self.engine))
        self.engine.equilibrate(self.T, self.P, self.b2.copy())
        for other in copies:
            self.assertIsNot(other, self.engine)
            self.assertEqual(other.equilibrate(self.T, self.P, self.b2.copy()), OK["sia"])
            self.assertSameResult(self.engine, other)

    def test_change_to_the_copy_leaves_the_engine(self):
        self.engine.equilibrate(self.T, self.P, self.b.copy())
        amounts = np.array(self.engine.speciesAmounts())
        other = ChemicalEngine(self.engine)
        other.setSolverMode("sia")
        other.equilibrate(self.T, self.P, self.b2.copy())
        self.assertEqual(self.engine.solverMode(), "aia")
        np.testing.assert_array_equal(np.array(self.engine.speciesAmounts()), amounts)
        np.testing.assert_array_equal(np.array(self.engine.elementAmounts()), self.b)

    def test_copy_keeps_the_thermodynamic_data(self):
        """At a temperature between grid points the copy computes the same standard Gibbs energies."""
        self.assertTrue(os.path.isfile(THERMOFUN_PROJECT), THERMOFUN_PROJECT)
        try:
            engine = ChemicalEngine(THERMOFUN_PROJECT)
        except RuntimeError:
            # the file exists, so a failed load means that GEMS3K cannot read ThermoFun data
            self.skipTest("GEMS3K was built without ThermoFun")
        b = np.array(engine.elementAmounts())
        other = ChemicalEngine(engine)
        T, P = engine.temperature() + 13.7, engine.pressure()
        self.assertEqual(engine.equilibrate(T, P, b.copy()), OK["aia"])
        self.assertEqual(other.equilibrate(T, P, b.copy()), OK["aia"])
        for i in range(engine.numSpecies()):
            self.assertEqual(engine.standardMolarGibbsEnergy_i(i), other.standardMolarGibbsEnergy_i(i))
        self.assertSameResult(engine, other)


if __name__ == "__main__":
    unittest.main()
