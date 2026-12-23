// xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
//
// Copyright (C) 2018-2025 Allan Leal, Dmtrii Kulik, G.D. Miron, S.Dmytriieva
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <http://www.gnu.org/licenses/>.

// pybind11 includes
#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>
#include <pybind11/stl.h>
namespace py = pybind11;

// xGEMS includes
#include <xGEMS/ChemicalEngine.hpp>
#include <xGEMS/Material.hpp>
using namespace xGEMS;

void exportChemicalEngine(py::module &m)
{
    auto reequilibrate1 = static_cast<int (ChemicalEngine::*)()>(&ChemicalEngine::reequilibrate);
    auto reequilibrate2 = static_cast<int (ChemicalEngine::*)(bool)>(&ChemicalEngine::reequilibrate);

    // Bind ChemicalEngineOptions
    py::class_<ChemicalEngineOptions>(m, "ChemicalEngineOptions",
        R"doc(
Configuration options for the ChemicalEngine.

Attributes:
    warmstart (bool): Use smart start for faster convergence.
    print_zero_amounts (bool): Whether to print zero-amount species/phases.
    solver_mode (str): ``"aia"`` (default), ``"sia"``, ``"aop"``, ``"sop"``, ``"hop"`` or ``"shp"``; see
        :py:meth:`ChemicalEngine.setSolverMode`.
)doc")
        .def(py::init<>())
        .def_readwrite("warmstart", &ChemicalEngineOptions::warmstart,
            R"doc(
Whether to use smart start for faster convergence (may be less accurate).

:type: bool
)doc")
        .def_readwrite("print_zero_amounts", &ChemicalEngineOptions::print_zero_amounts,
            R"doc(
Whether to include zero-amount species/phases in the printed output.

:type: bool
)doc")
        .def_readwrite("solver_mode", &ChemicalEngineOptions::solver_mode,
            R"doc(
Solver used by equilibrate: ``"aia"``, ``"sia"``, ``"aop"``, ``"sop"``, ``"hop"`` or ``"shp"``.
An unknown mode, or an Optima mode when GEMS3K was built without Optima, is
rejected with ``RuntimeError`` when the options are assigned to the engine.

:type: str

**Example:**

.. code-block:: python

  opts = engine.options
  opts.solver_mode = "aop"
  engine.options = opts
)doc");

    m.def("update_loggers", &update_loggers,
          R"doc(
  Updates logger settings for the ChemicalEngine.
  
  :param bool use_cout: If true, prints log messages to stdout.
  :param str logfile_name: The filename for a rotating log file. If empty, file logging is disabled.
  :param int log_level: Verbosity level for logging (trace=0, debug=1, info=2, warn=3, err=4, critical=5, off=6).

  xGEMS creates the log file when the first message is written to it.
  Thus no empty file stays when nothing is logged (for example with ``log_level=6``).

  The Optima solver writes its warnings at warning level.
  An example is "Proceeding with linear-search algorithm even though current Newton step is not a descent direction".
  These warnings go to the console if ``use_cout`` is true and ``log_level`` <= 3.
  They go to the log file if you give a file name. With ``log_level`` >= 4, xGEMS does not log them.

  The GEMS3K logging documentation describes each value, the loggers and the configuration file:
  `GEMS3K logging documentation <https://github.com/gemshub/GEMS3K/blob/master/Docs/spdlog-doc.md>`_.
  
  **Example:**
  
  .. code-block:: python
  
      update_loggers(True, "chemical_log.txt", 2)
  )doc",
          py::arg("use_cout"), py::arg("logfile_name"), py::arg("log_level"));

    m.def("set_failure_report", &set_failure_report,
          R"doc(
  Switches the failure reports on or off, and sets their limits.

  A failed calculation (an error status, no result) gets a report with the status, the error code, the reason and tips.
  A BAD result (a result that did not pass every check) gets one short message.
  With ``report_bad=1``, it gets a report too.
  xGEMS shows the report or the message as a Python ``RuntimeWarning``.
  The reports are on by default.
  Only the first ``report_max`` reports are shown (default 10), so a long loop is not flooded.
  The same limit applies to the short messages of BAD results.
  The first ``dump_max`` failed calculations also write their input files and the report (default 1).
  The files go into the logs directory, or into the current directory.
  A negative value keeps the current value.

  :param bool on: True to make reports, False for no reports and no dumps.
  :param int report_max: Number of reports to show.
  :param int dump_max: Number of failed calculations that write a dump.
  :param int report_bad: 1 for a report of BAD results too, 0 for a short message only (default).

  **Example:**

  .. code-block:: python

      xgems.set_failure_report(False)          # no reports, no dumps
      xgems.set_failure_report(True, 3, 0)     # show 3 reports, write no dump
      xgems.set_failure_report(True, report_bad=1)   # also report BAD results
  )doc",
          py::arg("on"), py::arg("report_max") = -1, py::arg("dump_max") = -1, py::arg("report_bad") = -1);

    m.def("set_table_warning", &set_table_warning,
          R"doc(
  Switches the warning for a temperature or pressure outside the exported table on or off.

  The warning is a Python ``xgems.TableWarning`` (a ``RuntimeWarning``). It is shown once in the process; later
  ones go only to the log, once for each engine. The warning is on by default. The switch applies to all engines
  and does not change the results. ``set_table_warning(True)`` also shows the next warning again.

  :param bool on: True to give the warning, False for no warning.

  **Example:**

  .. code-block:: python

      xgems.set_table_warning(False)
  )doc",
          py::arg("on"));

    m.def("set_floor_warning", &set_floor_warning,
          R"doc(
  Switches the warning for elements below the Optima floor amount on or off.

  An element can have less material than its species need at the smallest amount the Optima solver uses.
  Then the Optima answer can have wrong saturation indices for the phases of that element, and a call of the
  GEMS3K IPM solver can fail when Optima must finish it. The warning names the elements and the amount to give them.
  The warning is a Python ``xgems.FloorWarning`` (a ``RuntimeWarning``). It is shown once in the process; GEMS3K
  writes each case to the log. The warning is on by default. The switch applies to all engines and does not change
  the results. ``set_floor_warning(True)`` also shows the next warning again.

  :param bool on: True to give the warning, False for no warning.

  **Example:**

  .. code-block:: python

      xgems.set_floor_warning(False)
  )doc",
          py::arg("on"));

    py::class_<TraceRegime>(m, "TraceRegime",
        R"doc(
Result of :meth:`ChemicalEngine.traceRegimes` for one trace element.

Attributes:
    element (int): Element index.
    name (str): Element name.
    amount (float): Bulk amount (mol).
    verdict (str): ``LINEAR``, ``SATURATED``, ``BOUNDARY``, ``NONLINEAR``,
        ``STRANDED`` (may be combined, e.g. ``STRANDED+NONLINEAR``) or ``FAILED``.
    maxFractionChange (float): Largest change of a phase fraction over the factors.
    phases (list[tuple[str, float]]): Fractions of the element per phase, largest first.
    boundaryPhases (list[str]): Phases that appear or disappear across the factors.
)doc")
        .def_readonly("element", &TraceRegime::element)
        .def_readonly("name", &TraceRegime::name)
        .def_readonly("amount", &TraceRegime::amount)
        .def_readonly("verdict", &TraceRegime::verdict)
        .def_readonly("maxFractionChange", &TraceRegime::maxFractionChange)
        .def_readonly("phases", &TraceRegime::phases)
        .def_readonly("boundaryPhases", &TraceRegime::boundaryPhases)
        .def("__repr__", [](const TraceRegime& r) {
            std::string s = "<TraceRegime " + r.name + " " + r.verdict + " amount=" + std::to_string(r.amount);
            for (const auto& p : r.phases)
                s += " " + p.first + ":" + std::to_string(p.second);
            return s + ">";
        });

    py::class_<ChemicalEngine>(m, "ChemicalEngine")
        .def(py::init<>(),
             R"doc(
  Default constructor for the ChemicalEngine.
  
  Creates an empty ChemicalEngine instance. Use one of the initialization routines
  (such as ``initialize()`` or ``initializeFromJsonStrings()``) to configure the system.
  
  **Example:**
  
  .. code-block:: python
  
      engine = ChemicalEngine()
      engine.initialize("my-system-dat.lst")
  )doc")
        .def(py::init<std::string>(), py::arg("filename"),
             R"doc(
  Constructs a ChemicalEngine instance by loading a GEM-Selektor project file.
  
  :param str filename: The file path for the chemical system definition (e.g., "my-system-dat.lst").
  
  **Example:**
  
  .. code-block:: python
  
      engine = ChemicalEngine("my-system-dat.lst")
  )doc")
        .def(py::init<const ChemicalEngine&>(), py::arg("other"),
             R"doc(
  Constructs a copy of another engine.

  The copy has its own chemical system, settings and last result, without reading any file.
  A warm calculation of the copy starts from the last result of the other engine.
  ``copy.copy(engine)`` and ``copy.deepcopy(engine)`` make the same copy.

  :param ChemicalEngine other: The engine to copy.

  **Example:**

  .. code-block:: python

      engine = ChemicalEngine("my-system-dat.lst")
      engine.equilibrate(T, P, b)
      cells = [ChemicalEngine(engine) for _ in range(100)]
  )doc")
        .def("__copy__", [](const ChemicalEngine& self) { return new ChemicalEngine(self); })
        .def("__deepcopy__", [](const ChemicalEngine& self, py::dict) { return new ChemicalEngine(self); },
             py::arg("memo"))
        .def("initialize", &ChemicalEngine::initialize, py::arg("filename"),
             R"doc(
  Initializes the ChemicalEngine from a GEM-Selektor project file.
  
  :param str filename: Path to the system definition file (e.g., "my-system-dat.lst").
  
  **Example:**
  
  .. code-block:: python
  
      engine.initialize("my-system-dat.lst")
  )doc")
        .def("initializeFromJsonStrings", &ChemicalEngine::initializeFromJsonStrings,
             py::arg("dch_json"), py::arg("ipm_json"), py::arg("dbr_json"),
             R"doc(
  Initializes the ChemicalEngine using JSON strings.
  
  :param str dch_json: JSON string describing the chemical system.
  :param str ipm_json: JSON string with parameter and algorithm settings.
  :param str dbr_json: JSON string containing node composition details.
  
  **Example:**
  
  .. code-block:: python
  
      engine.initializeFromJsonStrings(dch, ipm, dbr)
  )doc")
        .def("readDbrFromFile", &ChemicalEngine::readDbrFromFile, py::arg("filename"),
             R"doc(
  Reads the input node composition (DBR) from a file.
  
  :param str filename: Path to the DBR file.
  
  **Example:**
  
  .. code-block:: python
  
      engine.readDbrFromFile("input.dbr")
  )doc")
        .def("readDbrFromJsonString", &ChemicalEngine::readDbrFromJsonString, py::arg("dbr_json"),
             R"doc(
  Reads the input node composition (DBR) from a JSON string.
  
  :param str dbr_json: JSON string containing DBR composition data.
  
  **Example:**
  
  .. code-block:: python
  
      engine.readDbrFromJsonString("{}")
  )doc")
        .def("writeDbrToFile", &ChemicalEngine::writeDbrToFile, py::arg("filename"),
             R"doc(
  Writes the current node composition (DBR) to a file.
  
  :param str filename: Path to the output DBR file.
  
  **Example:**
  
  .. code-block:: python
  
      engine.writeDbrToFile("output.dbr")
  )doc")
        .def("writeDbrToJsonString", &ChemicalEngine::writeDbrToJsonString,
             R"doc(
  Returns the current DBR as a JSON string.
  
  :return: JSON string representing the system composition.
  :rtype: str
  
  **Example:**
  
  .. code-block:: python
  
      json_state = engine.writeDbrToJsonString()
      print(json_state)
  )doc")
        .def("startFromDbrJsonString", &ChemicalEngine::startFromDbrJsonString, py::arg("dbr_json"),
             R"doc(
  Reads a node state (DBR) from a JSON string. The next warm calculation starts from its result.

  Use it to give a new engine the result of an engine that solved the same or a similar composition.
  A new engine then does not need a cold start.
  The next calculation in a warm mode (``sia``, ``sop``, ``shp``) starts from the species amounts of this DBR.
  A cold mode (``aia``, ``aop``, ``hop``) ignores this start.

  :param str dbr_json: JSON string from :py:meth:`writeDbrToJsonString` of a solved engine.

  **Example:**

  .. code-block:: python

      other = ChemicalEngine("my-system-dat.lst")
      other.setSolverMode("sia")
      other.startFromDbrJsonString(engine.writeDbrToJsonString())
      other.equilibrate(T, P, b)
  )doc")
        .def("numElements", &ChemicalEngine::numElements,
             R"doc(
  Returns the number of elements in the chemical system.
  
  **Example:**
  
  .. code-block:: python
  
      num_elements = engine.numElements()
      print(num_elements)
  )doc")
        .def("numSpecies", &ChemicalEngine::numSpecies,
             R"doc(
  Returns the number of species in the chemical system.
  
  **Example:**
  
  .. code-block:: python
  
      num_species = engine.numSpecies()
      print(num_species)
  )doc")
        .def("numPhases", &ChemicalEngine::numPhases,
             R"doc(
  Returns the number of phases in the chemical system.
  
  **Example:**
  
  .. code-block:: python
  
      num_phases = engine.numPhases()
      print(num_phases)
  )doc")
        .def("numSpeciesInPhase", static_cast<Index (ChemicalEngine::*)(Index) const>(&ChemicalEngine::numSpeciesInPhase),
             py::arg("iphase"),
             R"doc(
  Returns the number of species in a given phase.
  Access specified element with bounds checking.
  
  :param int iphase: Index of the phase.
  
  **Example:**
  
  .. code-block:: python
  
      num_species_in_phase = engine.numSpeciesInPhase(0)
      print(num_species_in_phase)
  )doc")
        .def("numSpeciesInPhase", static_cast<Index (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::numSpeciesInPhase),
             py::arg("phase"),
             R"doc(
  Returns the number of species in in a phase identified by name.

  :param str phase: Name of the phase.

  **Example:**

  .. code-block:: python

      num_species_in_phase = engine.numSpeciesInPhase("aq_gen")
      print(num_species_in_phase)
  )doc")
        .def("numSpeciesInPhase_i", &ChemicalEngine::numSpeciesInPhase_i,
             py::arg("iphase"),
             R"doc(
  Returns the number of species in a given phase.
  Access specified element without bounds checking.

  :param int iphase: Index of the phase.

  **Example:**

  .. code-block:: python

      num_species_in_phase = engine.numSpeciesInPhase_i(0)
      print(num_species_in_phase)
  )doc")
        .def("elementName", &ChemicalEngine::elementName, py::arg("index"),
             R"doc(
  Returns the name of an element by its index.
  Access specified element with bounds checking.

  :param int index: Index of the element.

  **Example:**

  .. code-block:: python

      element_name = engine.elementName(0)
      print(element_name)
  )doc")
        .def("elementName_i", &ChemicalEngine::elementName_i, py::arg("index"),
             R"doc(
  Returns the name of an element by its index.
  Access specified element without bounds checking.

  :param int index: Index of the element.

  **Example:**

  .. code-block:: python

      element_name = engine.elementName_i(0)
      print(element_name)
  )doc")
        .def("speciesName", &ChemicalEngine::speciesName, py::arg("index"),
             R"doc(
  Returns the name of a species by its index.
  Access specified element with bounds checking.
  
  :param int index: Index of the species.
  
  **Example:**
  
  .. code-block:: python
  
      species_name = engine.speciesName(0)
      print(species_name)
  )doc")
        .def("speciesName_i", &ChemicalEngine::speciesName_i, py::arg("index"),
             R"doc(
  Returns the name of a species by its index.
  Access specified element without bounds checking.

  :param int index: Index of the species.

  **Example:**

  .. code-block:: python

      species_name = engine.speciesName_i(0)
      print(species_name)
  )doc")
        .def("speciesCharge", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::speciesCharge), py::arg("index"),
             R"doc(
  Returns the electrical charge of a species by its index.
  Access specified element with bounds checking.

  :param int index: Index of the species.

  **Example:**

  .. code-block:: python

      charge = engine.speciesCharge(0)
      print(charge)
  )doc")
        .def("speciesCharge", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::speciesCharge),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
  Returns the electrical charge of a species identified by name.

  :param str species: Name of the species.
  :param str phase: Name of the phase the species was included in. If None get the first index.

  **Example:**

  .. code-block:: python

      charge = engine.speciesCharge("SiO2")
      print(charge)
  )doc")
        .def("speciesCharge_i", &ChemicalEngine::speciesCharge_i, py::arg("index"),
             R"doc(
  Returns the electrical charge of a species by its index.
  Access specified element without bounds checking.

  :param int index: Index of the species.

  **Example:**

  .. code-block:: python

      charge = engine.speciesCharge_i(0)
      print(charge)
  )doc")
        .def("phaseName", &ChemicalEngine::phaseName, py::arg("index"),
             R"doc(
  Returns the name of a phase by its index.
  Access specified element with bounds checking.

  :param int index: Index of the phase.

  **Example:**

  .. code-block:: python

      phase_name = engine.phaseName(0)
      print(phase_name)
  )doc")
        .def("phaseName_i", &ChemicalEngine::phaseName_i, py::arg("index"),
             R"doc(
  Returns the name of a phase by its index.
  Access specified element without bounds checking.

  :param int index: Index of the phase.

  **Example:**

  .. code-block:: python

      phase_name = engine.phaseName_i(0)
      print(phase_name)
  )doc")
        .def("indexElement", &ChemicalEngine::indexElement, py::arg("name"),
             R"doc(
  Returns the index of an element by its name.
  
  :param str name: Name of the element.
  
  **Example:**
  
  .. code-block:: python
  
      index = engine.indexElement("O")
      print(index)
  )doc")
        .def("indexSpecies", &ChemicalEngine::indexSpecies, py::arg("name"), py::arg("phase") = py::none(),
             R"doc(
Returns the index of a species by its name.

:param str name: Name of the species.
:param str phase: Name of the phase the species was included in. If None get the first index.

**Example:**

.. code-block:: python

  index = engine.indexSpecies("H2O@")
  print(index)
)doc")

        .def("indexSpeciesAll", &ChemicalEngine::indexSpeciesAll, py::arg("name"),
             R"doc(
Returns all indices of species matching the specified name.

:param str name: Name of the species.

**Example:**

.. code-block:: python

  indices = engine.indexSpeciesAll("H2O@")
  print(indices)
)doc")
        .def("indexSpeciesMap", &ChemicalEngine::indexSpeciesMap, py::arg("name"),
             R"doc(
Returns dictionary of all phase name and corresponding species index.

:param str name: Name of the species.

**Example:**

.. code-block:: python

  dict = engine.indexSpeciesMap("Anorthite")
  print(dict)
)doc")
        .def("indexPhase", &ChemicalEngine::indexPhase, py::arg("name"),
             R"doc(
Returns the index of a phase by its name.

:param str name: Name of the phase.

**Example:**

.. code-block:: python

  index = engine.indexPhase("aq_gen")
  print(index)
)doc")

        .def("indexPhaseAll", &ChemicalEngine::indexPhaseAll, py::arg("name"),
             R"doc(
Returns all indices of phases matching the specified name.

:param str name: Name of the phase.

**Example:**

.. code-block:: python

  indices = engine.indexPhaseAll("aq_gen")
  print(indices)
)doc")

        .def("indexPhaseWithSpecies", &ChemicalEngine::indexPhaseWithSpecies, py::arg("species_index"),
             R"doc(
Returns the index of the phase containing a given species.

:param int species_index: Index of the species.

**Example:**

.. code-block:: python

  phase_index = engine.indexPhaseWithSpecies(0)
  print(phase_index)
)doc")

        .def("indexFirstSpeciesInPhase", static_cast<Index (ChemicalEngine::*)(Index) const>(&ChemicalEngine::indexFirstSpeciesInPhase),
             py::arg("iphase"),
             R"doc(
Returns the index of the first species in a specified phase.
Access specified element with bounds checking.

:param int iphase: Index of the phase.

**Example:**

.. code-block:: python

  species_index = engine.indexFirstSpeciesInPhase(0)
  print(species_index)
)doc")
        .def("indexFirstSpeciesInPhase", static_cast<Index (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::indexFirstSpeciesInPhase),
             py::arg("phase"),
             R"doc(
Returns the index of the first species in a specified phase.

:param str phase: Name of the phase.

**Example:**

.. code-block:: python

  species_index = engine.indexFirstSpeciesInPhase("aq_gen")
  print(species_index)
)doc")
        .def("indexFirstSpeciesInPhase_i", &ChemicalEngine::indexFirstSpeciesInPhase_i, py::arg("iphase"),
             R"doc(
Returns the index of the first species in a specified phase.
Access specified element without bounds checking.

:param int iphase: Index of the phase.

**Example:**

.. code-block:: python

  species_index = engine.indexFirstSpeciesInPhase_i(0)
  print(species_index)
)doc")

        .def("elementMolarMasses", &ChemicalEngine::elementMolarMasses,
             R"doc(
Returns the molar masses of all elements in the system (kg/mol).

**Example:**

.. code-block:: python

  molar_masses = engine.elementMolarMasses()
  print(molar_masses)
)doc",
             py::return_value_policy::reference_internal)

        .def("speciesMolarMasses", &ChemicalEngine::speciesMolarMasses,
             R"doc(
Returns the molar masses of all species in the system (kg/mol).

**Example:**

.. code-block:: python

  species_molar_masses = engine.speciesMolarMasses()
  print(species_molar_masses)
)doc",
             py::return_value_policy::reference_internal)

        .def("formulaMatrix", &ChemicalEngine::formulaMatrix,
             R"doc(
Returns the formula matrix of the system.

The formula matrix represents the stoichiometric coefficients of elements in species.

**Example:**

.. code-block:: python

  formula_matrix = engine.formulaMatrix()
  print(formula_matrix)
)doc",
             py::return_value_policy::reference_internal)
             .def_property("options",
                &ChemicalEngine::options,
                &ChemicalEngine::setOptions,
                R"doc(
            Gets or sets the options used by the ChemicalEngine.
            
            :type: ChemicalEngineOptions
            
            **Example (get):**
            
            .. code-block:: python
            
              opts = engine.options
              print("Warmstart:", opts.warmstart)
            
            **Example (set):**
            
            .. code-block:: python
            
              opts = engine.options
              opts.warmstart = False
              opts.print_zero_amounts = True # prints phases and species with zero amounts
              engine.options = opts
            )doc")

        .def("setWarmStart", &ChemicalEngine::setWarmStart,
             R"doc(
Enables warm start for the ChemicalEngine.

Warm start uses the previous solution as an initial guess for faster convergence.

**Example:**

.. code-block:: python

  engine.setWarmStart()
)doc")

        .def("setColdStart", &ChemicalEngine::setColdStart,
             R"doc(
Enables cold start for the ChemicalEngine.

Cold start resets the initial guess to default values for robust convergence.

**Example:**

.. code-block:: python

  engine.setColdStart()
)doc")

        .def("setSolverMode", &ChemicalEngine::setSolverMode, py::arg("mode"),
             R"doc(
Selects the solver for the next equilibrations.

:param str mode: One of ``"aia"``, ``"sia"``, ``"aop"``, ``"sop"``, ``"hop"``, ``"shp"`` (case-insensitive).
    The default is ``"aia"``.

- ``"aia"`` -- GEMS3K IPM solver, cold start (automatic initial approximation)
- ``"sia"`` -- GEMS3K IPM solver, warm start (starts from the previous result)
- ``"aop"`` -- Optima solver, cold start
- ``"sop"`` -- Optima solver, warm start
- ``"hop"`` -- the GEMS3K IPM solver from scratch, then Optima refines and checks the result.
  If Optima fails, xGEMS keeps the GEMS3K IPM result and flags it.
- ``"shp"`` -- the same as ``"hop"``, but the GEMS3K IPM solver starts from the previous result

A warm start (:py:meth:`setWarmStart`, ``options.warmstart`` or ``reequilibrate(True)``)
changes ``"aia"`` to ``"sia"``, ``"aop"`` to ``"sop"`` and ``"hop"`` to ``"shp"``.
:py:meth:`solverMode` returns the mode that runs. :py:meth:`setColdStart` changes each warm mode to a cold mode.

:raises RuntimeError: for an unknown mode, or for an Optima mode when GEMS3K was
    built without Optima.

**Example:**

.. code-block:: python

  engine.setSolverMode("aop")
)doc")

        .def("solverMode", &ChemicalEngine::solverMode,
             R"doc(
Returns the solver mode that runs: ``"aia"``, ``"sia"``, ``"aop"``, ``"sop"``, ``"hop"`` or ``"shp"``.
A set ``warmstart`` changes ``"aia"`` to ``"sia"``, ``"aop"`` to ``"sop"`` and ``"hop"`` to ``"shp"``.
)doc")

        .def_static("builtWithThermoFun", &ChemicalEngine::builtWithThermoFun,
            "Returns True if GEMS3K was built with ThermoFun, which reads projects with ThermoFun data.")
        .def_static("builtWithOptima", &ChemicalEngine::builtWithOptima,
             R"doc(
Whether the linked GEMS3K was built with the Optima solver.
)doc")

        .def("setpHTarget", &ChemicalEngine::setpHTarget,
             py::arg("pH_target"), py::arg("tolerance") = -1.,
             R"doc(
Fixes the pH. The solver finds the titrant amount in the equilibrium calculation.

The target applies to the Optima modes (``"aop"``, ``"sop"``, ``"hop"`` and ``"shp"``).
It stays active until :py:meth:`clearControlConditions`.
The modes ``"aia"`` and ``"sia"`` ignore the target and do not raise an error. Then the pH is free and the titrant is 0.

:param float pH_target: Requested pH.
:param float tolerance: Tolerance on the achieved pH; negative uses the default.

:raises RuntimeError: if GEMS3K was built without Optima.

.. note::
   The titrant is added to the engine's own bulk composition. The array returned by
   :py:meth:`elementAmounts` is a live view of it, so it changes too. To restart from
   the original composition, keep a copy: ``b0 = numpy.array(engine.elementAmounts())``,
   and pass ``b0`` to :py:meth:`equilibrate`. Read the amount added with
   :py:meth:`controlConditionTitrant`.

**Example:**

.. code-block:: python

  engine.setSolverMode("aop")
  engine.setpHTarget(7.0)
  engine.setEhTarget(0.2)
  engine.equilibrate(298.15, 1e5, b)
)doc")

        .def("setEhTarget", &ChemicalEngine::setEhTarget,
             py::arg("Eh_target"), py::arg("tolerance") = -1.,
             R"doc(
Fixes the Eh (in volts); see :py:meth:`setpHTarget`.

:raises RuntimeError: if GEMS3K was built without Optima.
)doc")

        .def("clearControlConditions", &ChemicalEngine::clearControlConditions,
             R"doc(
Removes every registered pH/Eh control condition.
)doc")

        .def("controlConditionTitrant", &ChemicalEngine::controlConditionTitrant,
             py::arg("name"),
             R"doc(
Titrant amount (mol) solved for the named condition in the last equilibration;
0 if the condition was not active.

:param str name: ``"pH"`` or ``"Eh"``.
)doc")

        .def("traceRegimes", &ChemicalEngine::traceRegimes,
             py::arg("factors") = std::vector<double>{0.1, 10.}, py::arg("trace_rel") = 1e-6,
             py::arg("tol") = 1e-3, py::arg("of_interest") = std::vector<std::string>{},
             R"doc(
Classifies how each trace element partitions between phases.

Re-solves the system cold, in the current solver mode, with all trace element
amounts scaled by each factor, and compares the phase fractions. The engine
state is restored afterwards.

:param list[float] factors: Multipliers applied to the trace amounts.
:param float trace_rel: An element is trace when its amount is at most
    ``trace_rel`` times the total bulk amount; ignored when ``of_interest`` is given.
:param float tol: Largest phase-fraction change counted as ``LINEAR``.
:param list[str] of_interest: Element names to check; empty checks every trace element.
:returns: ``list[TraceRegime]``, in element order.

**Example:**

.. code-block:: python

    engine.equilibrate(T, P, b)
    for r in engine.traceRegimes(of_interest=["Cs", "Sr"]):
        print(r.name, r.verdict, r.phases)
)doc")

        .def("setSpeciesUpperLimit", static_cast<void (ChemicalEngine::*)(std::string, double, std::optional<std::string>)>(&ChemicalEngine::setSpeciesUpperLimit),
             py::arg("name"), py::arg("limit"), py::arg("phase") = py::none(),
             R"doc(
Sets the upper limit for a species by its name.

:param str name: Name of the species.
:param float limit: Upper limit for the species amount, in moles (mol).
:param str phase: Name of the phase the species was included in. If None get the first index.

**Example:**

.. code-block:: python

  engine.setSpeciesUpperLimit("H2O@", 10.0)
)doc")
        .def("setSpeciesUpperLimit", static_cast<void (ChemicalEngine::*)(Index, double)>(&ChemicalEngine::setSpeciesUpperLimit),
             py::arg("index"), py::arg("limit"),
             R"doc(
Sets the upper limit for a species by its index.
Access specified element with bounds checking.

:param int index: Index of the species.
:param float limit: Upper limit for the species amount, in moles (mol).

**Example:**

.. code-block:: python

  engine.setSpeciesUpperLimit(0, 10.0)
)doc")
        .def("setSpeciesUpperLimit_i", &ChemicalEngine::setSpeciesUpperLimit_i, py::arg("index"), py::arg("limit"),
             R"doc(
Sets the upper limit for a species by its index.
Access specified element without bounds checking.


:param int index: Index of the species.
:param float limit: Upper limit for the species amount, in moles (mol).

**Example:**

.. code-block:: python

  engine.setSpeciesUpperLimit_i(0, 10.0)
)doc")
        .def("setSpeciesLowerLimit", static_cast<void (ChemicalEngine::*)(std::string, double, std::optional<std::string>)>(&ChemicalEngine::setSpeciesLowerLimit),
             py::arg("name"), py::arg("limit"), py::arg("phase") = py::none(),
             R"doc(
Sets the lower limit for a species by its name.

:param str name: Name of the species.
:param float limit: Lower limit for the species amount, in moles (mol).
:param str phase: Name of the phase the species was included in. If None get the first index.

**Example:**

.. code-block:: python

  engine.setSpeciesLowerLimit("SiO2", 0.1)
)doc")
        .def("setSpeciesLowerLimit", static_cast<void (ChemicalEngine::*)(Index, double)>(&ChemicalEngine::setSpeciesLowerLimit),
             py::arg("index"), py::arg("limit"),
             R"doc(
Sets the lower limit for a species by its index.
Access specified element with bounds checking.

:param int index: Index of the species.
:param float limit: Lower limit for the species amount, in moles (mol).

**Example:**

.. code-block:: python

  engine.setSpeciesLowerLimit(0, 0.1)
)doc")
        .def("setSpeciesLowerLimit_i", &ChemicalEngine::setSpeciesLowerLimit_i,
             py::arg("index"), py::arg("limit"),
             R"doc(
Sets the lower limit for a species by its index.
Access specified element without bounds checking.

:param int index: Index of the species.
:param float limit: Lower limit for the species amount, in moles (mol).

**Example:**

.. code-block:: python

  engine.setSpeciesLowerLimit_i(0, 0.1)
)doc")
        .def("setSpeciesAmount", static_cast<void (ChemicalEngine::*)(std::string, double, std::optional<std::string>)>(&ChemicalEngine::setSpeciesAmount),
             py::arg("name"), py::arg("amount"), py::arg("phase") = py::none(),
             R"doc(
Sets the amount of a species by its name.

:param str name: Name of the species.
:param float amount: Amount of the species in moles.
:param str phase: Name of the phase the species was included in. If None get the first index.

**Example:**

.. code-block:: python

  engine.setSpeciesAmount("SiO2", 1.0)
)doc")
        .def("setSpeciesAmount", static_cast<void (ChemicalEngine::*)(Index, double)>(&ChemicalEngine::setSpeciesAmount),
             py::arg("ispecies"), py::arg("amount"),
             R"doc(
Sets the amount of a species by its index.
Access specified element with bounds checking.

:param int ispecies: Index of the species.
:param float amount: Amount of the species in moles.

**Example:**

.. code-block:: python

  engine.setSpeciesAmount(0, 1.0)
)doc")
        .def("setSpeciesAmount_i", &ChemicalEngine::setSpeciesAmount_i, py::arg("ispecies"), py::arg("amount"),
             R"doc(
Sets the amount of a species by its index.
Access specified element without bounds checking.

:param int ispecies: Index of the species.
:param float amount: Amount of the species in moles.

**Example:**

.. code-block:: python

  engine.setSpeciesAmount_i(0, 1.0)
)doc")

        .def("setStandardMolarGibbsEnergy", static_cast<void (ChemicalEngine::*)(std::string, double, std::optional<std::string>)>(&ChemicalEngine::setStandardMolarGibbsEnergy),
py::arg("name"), py::arg("value"), py::arg("phase") = py::none(),
             R"doc(
Sets the standard molar Gibbs energy for a species (J/mol).

:param str name: Name of the species.
:param float value: Standard molar Gibbs energy value (J/mol).
:param str phase: Name of the phase the species was included in. If None get the first index.

**Example:**

.. code-block:: python

  engine.setStandardMolarGibbsEnergy("H2O", -237.13)
)doc")
        .def("setStandardMolarGibbsEnergy", static_cast<void (ChemicalEngine::*)(Index, double)>(&ChemicalEngine::setStandardMolarGibbsEnergy),
             py::arg("ispecies"), py::arg("value"),
             R"doc(
Sets the standard molar Gibbs energy for a species (J/mol).
Access specified element with bounds checking.

:param int ispecies: Index of the species.
:param float value: Standard molar Gibbs energy value (J/mol).

**Example:**

.. code-block:: python

  engine.setStandardMolarGibbsEnergy(0, -237.13)
)doc")
        .def("setStandardMolarGibbsEnergy_i", &ChemicalEngine::setStandardMolarGibbsEnergy_i,
             py::arg("ispecies"), py::arg("value"),
             R"doc(
Sets the standard molar Gibbs energy for a species (J/mol).
Access specified element with bounds checking.

:param int ispecies: Index of the species.
:param float value: Standard molar Gibbs energy value (J/mol).

**Example:**

.. code-block:: python

  engine.setStandardMolarGibbsEnergy_i(0, -237.13)
)doc")
    .def("setPT", &ChemicalEngine::setPT,
             R"doc(
                   Sets the pressure and temperature of the system. The pressure is the first argument.
                   
                   :param float P: Pressure in Pascals (Pa).
                   :param float T: Temperature in Kelvin (K).
                   :return bool: True if PT was set correctly, False if outside the exported table of T and P.
                     With ThermoFun data the result is always True, and a warning is written once outside the table.
                   
                   **Example:**
                   
                   .. code-block:: python
                   
                       engine.setPT(101325, 298.15)
              )doc",
             py::arg("P"), py::arg("T"))

    .def("setB", &ChemicalEngine::setB,
             R"doc(
                   Sets the bulk composition of the system.
                   
                   :param list[float] composition: List of element amounts (mol).
                   
                   Set element amounts of a solution with 0.001 M MgCl2 and 0.001 M CO2:
                   - **elements order:** C, Ca, Cl, H, Mg, O, Zz (charge)
                   - **Note:** The order of elements in the list should match the order in the chemical system.
                   
                   **Example:**
                   
                   .. code-block:: python
                   
                       engine.setB([0.001, 1e-09, 0.004, 110.6837, 0.002, 55.34405, 0])
              )doc",
             py::arg("composition"))

    .def("reequilibrate", reequilibrate1,
             R"doc(
                   Re-equilibrates the system using the current state as the initial guess. Default with automatic inital guess.
                   
                   **Example:**
                   
                   .. code-block:: python
                   
                       engine.reequilibrate()
                  
                   **Return Codes**

                   The function returns an integer code indicating the status:
                   
                   - 0: No GEM re-calculation needed
                   - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.

                   For the other results, the code depends on the solver mode that ran (see ``setSolverMode``):

                   ======  ======  ====================================  ======================
                   Mode    OK      Bad (result not fully trustworthy)    Failure (no result)
                   ======  ======  ====================================  ======================
                   aia     2       3                                     4
                   sia     6       7                                     8
                   aop     11      12                                    13
                   sop     15      16                                    17
                   hop     23      24                                    25
                   shp     27      28                                    29
                   ======  ======  ====================================  ======================

                   OK: the result can be used. Bad: there is a result, but check it. The modes ``aop``, ``sop``, ``hop`` and
                   ``shp`` need GEMS3K built with Optima.
                   
                   This is a number, so ``print(ret)`` shows for example ``2``. ``ChemicalEngineDicts`` returns the same information as text.
                   The solver modes are explained in the :doc:`solver_guide`.

              )doc")

    .def("reequilibrate", reequilibrate2,
             R"doc(
                   Re-equilibrates the system using the current state as the initial guess.
   
                   :param bool warmstart: equilibration with smart initial guess.
                   
                   **Example:**
                   
                   .. code-block:: python
                   
                       engine.reequilibrate(True)
                  
                   **Return Codes**

                   The function returns an integer code indicating the status:
                   
                   - 0: No GEM re-calculation needed
                   - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.

                   For the other results, the code depends on the solver mode that ran (see ``setSolverMode``):

                   ======  ======  ====================================  ======================
                   Mode    OK      Bad (result not fully trustworthy)    Failure (no result)
                   ======  ======  ====================================  ======================
                   aia     2       3                                     4
                   sia     6       7                                     8
                   aop     11      12                                    13
                   sop     15      16                                    17
                   hop     23      24                                    25
                   shp     27      28                                    29
                   ======  ======  ====================================  ======================

                   OK: the result can be used. Bad: there is a result, but check it. The modes ``aop``, ``sop``, ``hop`` and
                   ``shp`` need GEMS3K built with Optima.
                   
                   This is a number, so ``print(ret)`` shows for example ``2``. ``ChemicalEngineDicts`` returns the same information as text.
                   The solver modes are explained in the :doc:`solver_guide`.

              )doc")

    .def("equilibrate",
         static_cast<int(ChemicalEngine::*)(double, double, VectorConstRef)>(&ChemicalEngine::equilibrate),
         py::arg("T"), py::arg("P"), py::arg("b"),
                R"doc(
           Compute the chemical equilibrium state from temperature, pressure, and element amounts.
           
           This method resets any existing state and computes a new equilibrium based on the
           provided temperature (in Kelvin), pressure (in Pascals), and vector of element amounts (in mol).
           The order of the elements in the vector must match the chemical system's element ordering.
           
           :param float T: Temperature in Kelvin.
           :param float P: Pressure in Pascals.
           :param b: Vector of element amounts (in mol). Must be a NumPy array or Eigen vector of correct length.
           :type b: numpy.ndarray or Eigen::VectorXd
           :returns: Integer return code indicating the status of the equilibrium computation.
           :rtype: int
           
           **Example**
           
           .. code-block:: python
           
               import numpy as np
           
               # Element amounts in mol (order: C, Ca, Cl, H, Mg, O, Zz)
               b = np.array([0.001, 1e-9, 0.004, 110.6837, 0.002, 55.34405, 0.0])
           
               # Compute equilibrium
               ret = engine.equilibrate(298.15, 101325, b)
           
           **Return Codes**
           
           The function returns an integer code indicating the status:
           
           - 0: No GEM re-calculation needed
           - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.

           For the other results, the code depends on the solver mode that ran (see ``setSolverMode``):

           ======  ======  ====================================  ======================
           Mode    OK      Bad (result not fully trustworthy)    Failure (no result)
           ======  ======  ====================================  ======================
           aia     2       3                                     4
           sia     6       7                                     8
           aop     11      12                                    13
           sop     15      16                                    17
           hop     23      24                                    25
           shp     27      28                                    29
           ======  ======  ====================================  ======================

           OK: the result can be used. Bad: there is a result, but check it. The modes ``aop``, ``sop``, ``hop`` and
           ``shp`` need GEMS3K built with Optima.
           
           This is a number, so ``print(ret)`` shows for example ``2``. ``ChemicalEngineDicts`` returns the same information as text.
           The solver modes are explained in the :doc:`solver_guide`.
           
           .. note::
              Ensure the `b` vector is properly ordered and matches the number of elements
              defined in the chemical system.
           )doc")

    .def("equilibrate",
         static_cast<int(ChemicalEngine::*)(double, double, const Material&)>(&ChemicalEngine::equilibrate),
         py::arg("T"), py::arg("P"), py::arg("material"),
         R"doc(
Compute the equilibrium state from temperature, pressure, and a Material recipe.

Convenience overload that extracts the element-amount vector from *material* and
forwards to ``equilibrate(T, P, b)``.

:param float T: Temperature in Kelvin.
:param float P: Pressure in Pascals.
:param Material material: A Material object whose element amounts define the bulk composition.
:returns: Integer return code (same as ``equilibrate(T, P, b)``).
:rtype: int

**Example**

.. code-block:: python

    rock = Material(engine, "rock")
    rock.add("SiO2", 1.0, "mol").add("CaCO3", 0.5, "mol")
    ret = engine.equilibrate(298.15, 101325, rock)
)doc")

        .def("converged", &ChemicalEngine::converged,
             R"doc(
            Checks if the equilibrium computation has converged.
            
            :return bool: True if the last calculation ended with a good result in any solver mode, False otherwise.
            
            **Example:**
            
            .. code-block:: python
            
                is_converged = engine.converged()
                print(is_converged)
            )doc")

        .def("rescueStep", &ChemicalEngine::rescueStep,
             R"doc(
            Returns the rescue step that made the last result.

            GEMS3K tries a failed call again in steps. The setting ``pa_FailRescue`` in the ``-ipm`` file controls this.

            :return int: 0 = the call itself. 1 = a warm restart. 2 = a composition that changes by a very small amount.
                3 = a walk from the previous result. 4 = looser settings. 5 = the other solver.
                6 = the best balanced attempt. Its status is always BAD.

            **Example:**

            .. code-block:: python

                engine.reequilibrate()
                if engine.rescueStep() == 6:
                    print("no good result; the best balanced attempt was returned")
            )doc")

        .def("presentPhasesRel", &ChemicalEngine::presentPhasesRel, py::arg("relFloor") = 0.,
             R"doc(
            Returns the names of the present phases.

            Both solvers decide by the same rule when a phase is absent.
            An absent phase that Optima keeps at a very small floor amount is not in the list.

            :param float relFloor: If above 0, a phase below this share of the total phase amount is also absent (default 0, off).
            :return list[str]: Names of present phases.

            **Example:**

            .. code-block:: python

                print(engine.presentPhasesRel())
            )doc")

        .def("numIterations", &ChemicalEngine::numIterations,
             R"doc(
            Returns the number of iterations performed during the last equilibrium computation.
            
            :return int: Number of iterations.
            
            **Example:**
            
            .. code-block:: python
            
                iterations = engine.numIterations()
                print(iterations)
            )doc")

        .def("elapsedTime", &ChemicalEngine::elapsedTime,
             R"doc(
            Returns the elapsed time for the last equilibrium computation (in seconds).
            
            :return float: Elapsed time in seconds.
            
            **Example:**
            
            .. code-block:: python
            
                time = engine.elapsedTime()
                print(time)
            )doc")

        .def("lastError", &ChemicalEngine::lastError,
             R"doc(
            Returns the error message of the last calculation, or an empty string.

            **Example:**

            .. code-block:: python

                if engine.reequilibrate() != 2:
                    print(engine.lastError())
            )doc")

        .def("failureReport", &ChemicalEngine::failureReport,
             R"doc(
            Returns the failure report of the last calculation, or an empty string.

            The report gives the status, the error code, the reason and tips.
            It is empty after a good calculation, or when the failure reports are off
            (see :func:`set_failure_report`).
            )doc")

        .def("temperature", &ChemicalEngine::temperature,
             R"doc(
            Returns the current temperature of the system (K).
            
            :return float: Temperature in Kelvin.
            
            **Example:**
            
            .. code-block:: python
            
                temp = engine.temperature()
                print(temp)
            )doc")

        .def("pressure", &ChemicalEngine::pressure,
             R"doc(
            Returns the current pressure of the system (Pa).
            
            :return float: Pressure in Pascals.
            
            **Example:**
            
            .. code-block:: python
            
                pressure = engine.pressure()
                print(pressure)
            )doc")

        .def("elementAmounts", &ChemicalEngine::elementAmounts,
             R"doc(
            Returns the amounts of all elements in the system (mol).
            
            **Example:**
            
            .. code-block:: python
            
                amounts = engine.elementAmounts()
                print(amounts)
            )doc",
             py::return_value_policy::reference_internal)

        .def("elementAmountsInPhase", static_cast<Vector (ChemicalEngine::*)(Index) const>(&ChemicalEngine::elementAmountsInPhase),
             py::arg("iphase"),
             R"doc(
            Returns the amounts of all elements in a specific phase (mol).
            Access specified element with bounds checking.
            
            :param int phase_index: Index of the phase.
            
            **Example:**
            
            .. code-block:: python
            
                amounts = engine.elementAmountsInPhase(0)
                print(amounts)
            )doc")
        .def("elementAmountsInPhase", static_cast<Vector (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::elementAmountsInPhase),
             py::arg("phase"),
             R"doc(
            Returns the amounts of all elements in a specific phase (mol).

            :param str phase: Name of the phase.

            **Example:**

            .. code-block:: python

                amounts = engine.elementAmountsInPhase("aq_gen"")
                print(amounts)
            )doc")
        .def("elementAmountsInPhase_i", &ChemicalEngine::elementAmountsInPhase_i,
             py::arg("iphase"),
             R"doc(
            Returns the amounts of all elements in a specific phase (mol).
            Access specified element without bounds checking.

            :param int iphase: Index of the phase.

            **Example:**

            .. code-block:: python

                amounts = engine.elementAmountsInPhase_i(0)
                print(amounts)
            )doc")

        .def("elementAmountsInSpecies", &ChemicalEngine::elementAmountsInSpecies,
             R"doc(
            Returns the amounts of all elements in a specific species (mol).
            
            :param int species_index: Index of the species.
            
            **Example:**
            
            .. code-block:: python
            
                amounts = engine.elementAmountsInSpecies(0)
                print(amounts)
            )doc",
             py::arg("species_index"))

        .def("speciesAmount", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::speciesAmount),
             py::arg("ispecies"),
             R"doc(
            Returns the amount of a species by its index (mol).
            Access specified element with bounds checking.
            
            :param int ispecies: Index of the species.
            
            **Example:**
            
            .. code-block:: python
            
                amount = engine.speciesAmount(0)
                print(amount)
            )doc")
        .def("speciesAmount", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::speciesAmount),
            py::arg("name"), py::arg("phase") = py::none(),
             R"doc(
            Returns the amount of a species by its name (mol).
            
            :param str name: Name of the species.
            :param str phase: Name of the phase the species was included in. If None get the first index.
            
            **Example:**
            
            .. code-block:: python
            
                amount = engine.speciesAmount("H2O@")
                print(amount)
            )doc")
        .def("speciesAmount_i", &ChemicalEngine::speciesAmount_i, py::arg("ispecies"),
             R"doc(
            Returns the amount of a species by its index (mol).
            Access specified element without bounds checking.

            :param int ispecies: Index of the species.

            **Example:**

            .. code-block:: python

                amount = engine.speciesAmount_i(0)
                print(amount)
            )doc")

        .def("setSpeciesAmounts", &ChemicalEngine::setSpeciesAmounts,
             R"doc(
            Sets the amounts of all species in the system (mol).
            
            :param list[float] amounts: List of species amounts.
            
            **Example:**
            
            .. code-block:: python
            
                engine.setSpeciesAmounts([1.0, 0.5, 0.2])
            )doc",
             py::arg("amounts"), py::return_value_policy::reference_internal)

        .def("speciesAmounts", &ChemicalEngine::speciesAmounts,
             R"doc(
            Returns the amounts of all species in the system (mol).
            
            **Example:**
            
            .. code-block:: python
            
                amounts = engine.speciesAmounts()
                print(amounts)
            )doc",
             py::return_value_policy::reference_internal)

        .def("setSpeciesUpperLimits", &ChemicalEngine::setSpeciesUpperLimits,
             R"doc(
            Sets the upper limits for all species in the system (mol).
            
            :param list[float] limits: List of upper limits for species amounts.
            
            **Example:**
            
            .. code-block:: python
            
                engine.setSpeciesUpperLimits([10.0, 5.0, 2.0])
            )doc",
             py::arg("limits"), py::return_value_policy::reference_internal)

        .def("setSpeciesLowerLimits", &ChemicalEngine::setSpeciesLowerLimits,
             R"doc(
            Sets the lower limits for all species in the system (mol).
            
            :param list[float] limits: List of lower limits for species amounts.
            
            **Example:**
            
            .. code-block:: python
            
                engine.setSpeciesLowerLimits([0.1, 0.05, 0.02])
            )doc",
             py::arg("limits"), py::return_value_policy::reference_internal)

        .def("speciesUpperLimits", &ChemicalEngine::speciesUpperLimits,
             R"doc(
            Returns the upper limits for all species in the system (mol).
            
            **Example:**
            
            .. code-block:: python
            
                limits = engine.speciesUpperLimits()
                print(limits)
            )doc",
             py::return_value_policy::reference_internal)

        .def("speciesLowerLimits", &ChemicalEngine::speciesLowerLimits,
             R"doc(
            Returns the lower limits for all species in the system (mol).
            
            **Example:**
            
            .. code-block:: python
            
                limits = engine.speciesLowerLimits()
                print(limits)
            )doc",
             py::return_value_policy::reference_internal)

        .def("moleFractions", &ChemicalEngine::moleFractions,
             R"doc(
            Returns the mole fractions of all species in the system.
            
            **Example:**
            
            .. code-block:: python
            
                fractions = engine.moleFractions()
                print(fractions)
            )doc",
             py::return_value_policy::reference_internal)

        .def("speciesMolalities", &ChemicalEngine::speciesMolalities,
             R"doc(
            Returns the molalities of all species in the system (mol/kg).
            
            **Example:**
            
            .. code-block:: python
            
                molalities = engine.speciesMolalities()
                print(molalities)
            )doc",
             py::return_value_policy::reference_internal)

        .def("lnActivityCoefficients", &ChemicalEngine::lnActivityCoefficients,
             R"doc(
            Returns the natural logarithms of activity coefficients for all species.
            
            **Example:**
            
            .. code-block:: python
            
                ln_coeffs = engine.lnActivityCoefficients()
                print(ln_coeffs)
            )doc",
             py::return_value_policy::reference_internal)

        .def("lnActivities", &ChemicalEngine::lnActivities,
             R"doc(
            Returns the natural logarithms of activities for all species.
            
            **Example:**
            
            .. code-block:: python
            
                ln_activities = engine.lnActivities()
                print(ln_activities)
            )doc",
             py::return_value_policy::reference_internal)

        .def("lnConcentrations", &ChemicalEngine::lnConcentrations,
             R"doc(
            Returns the natural logarithms of concentrations for all species.
            
            **Example:**
            
            .. code-block:: python
            
                ln_concentrations = engine.lnConcentrations()
                print(ln_concentrations)
            )doc",
             py::return_value_policy::reference_internal)

        .def("chemicalPotentials", &ChemicalEngine::chemicalPotentials,
             R"doc(
                Returns the chemical potentials of all species in the system (J/mol).
                
                **Example:**
                
                .. code-block:: python
                
                    potentials = engine.chemicalPotentials()
                    print(potentials)
                )doc",
             py::return_value_policy::reference_internal)

        .def("standardMolarGibbsEnergy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::standardMolarGibbsEnergy),
            py::arg("ispecies"),
             R"doc(
                Returns the standard molar Gibbs energy of a specific species by its index (J/mol).
                Access specified element with bounds checking.
                
                :param int ispecies: Index of the species.
                
                **Example:**
                
                .. code-block:: python
                
                    gibbs_energy = engine.standardMolarGibbsEnergy(0)
                    print(gibbs_energy)
                )doc")
        .def("standardMolarGibbsEnergy", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::standardMolarGibbsEnergy),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
                Returns the standard molar Gibbs energy of a specific species by its index (J/mol).

                :param str species: Name of the species.
                :param str phase: Name of the phase the species was included in. If None get the first index.

                **Example:**

                .. code-block:: python

                    gibbs_energy = engine.standardMolarGibbsEnergy("SiO2")
                    print(gibbs_energy)
                )doc")
        .def("standardMolarGibbsEnergy_i", &ChemicalEngine::standardMolarGibbsEnergy_i,
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar Gibbs energy of a specific species by its index (J/mol).
                Access specified element without bounds checking.

                :param int ispecies: Index of the species.

                **Example:**

                .. code-block:: python

                    gibbs_energy = engine.standardMolarGibbsEnergy_i(0)
                    print(gibbs_energy)
                )doc")

        .def("standardMolarEnthalpy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::standardMolarEnthalpy),
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar enthalpy of a specific species by its index (J/mol).
                Access specified element with bounds checking.
                
                :param int ispecies: Index of the species.
                
                **Example:**
                
                .. code-block:: python
                
                    enthalpy = engine.standardMolarEnthalpy(0)
                    print(enthalpy)
                )doc")
        .def("standardMolarEnthalpy", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::standardMolarEnthalpy),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
                Returns the standard molar enthalpy of a specific species by its index (J/mol).

                :param str species: Name of the species.
                :param str phase: Name of the phase the species was included in. If None get the first index.

                **Example:**

                .. code-block:: python

                    enthalpy = engine.standardMolarEnthalpy("SiO2")
                    print(enthalpy)
                )doc")
        .def("standardMolarEnthalpy_i", &ChemicalEngine::standardMolarEnthalpy_i,
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar enthalpy of a specific species by its index (J/mol).
                Access specified element without bounds checking.

                :param int ispecies: Index of the species.

                **Example:**

                .. code-block:: python

                    enthalpy = engine.standardMolarEnthalpy_i(0)
                    print(enthalpy)
                )doc")

        .def("standardMolarVolume", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::standardMolarVolume),
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar volume of a species by its index. (m³/mol).
                Access specified element without bounds checking.

                :param int ispecies: Index of the species.

                **Example:**

                .. code-block:: python

                    volume = engine.standardMolarVolume(0)
                    print(volume)
                )doc")
        .def("standardMolarVolume", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::standardMolarVolume),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
                Returns the standard molar volume of a species by its index. (m³/mol).

                :param str species: Name of the species.
                :param str phase: Name of the phase the species was included in. If None get the first index.

                **Example:**

                .. code-block:: python

                    volume = engine.standardMolarVolume("SiO2")
                    print(volume)
                )doc")
        .def("standardMolarVolume_i", &ChemicalEngine::standardMolarVolume_i,
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar volume of a species by its index. (m³/mol).
                Access specified element without bounds checking.

                :param int ispecies: Index of the species.

                **Example:**

                .. code-block:: python

                    volume = engine.standardMolarVolume_i(0)
                    print(volume)
                )doc")

        .def("standardMolarEntropy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::standardMolarEntropy),
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar entropy of a specific species by its index (J/K/mol).
                Access specified element with bounds checking.

                :param int ispecies: Index of the species.
                
                **Example:**
                
                .. code-block:: python
                
                    entropy = engine.standardMolarEntropy(1)
                    print(entropy)
                )doc")
        .def("standardMolarEntropy", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::standardMolarEntropy),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
                Returns the standard molar entropy of a specific species by its index (J/K/mol).

                :param str species: Name of the species.
                :param str phase: Name of the phase the species was included in. If None get the first index.

                **Example:**

                .. code-block:: python

                    entropy = engine.standardMolarEntropy("SiO2")
                    print(entropy)
                )doc")
        .def("standardMolarEntropy_i", &ChemicalEngine::standardMolarEntropy_i,
             py::arg("ispecies"),
             R"doc(
                Returns the standard molar entropy of a specific species by its index (J/K/mol).
                Access specified element without bounds checking.

                :param int ispecies: Index of the species.

                **Example:**

                .. code-block:: python

                    entropy = engine.standardMolarEntropy_i(1)
                    print(entropy)
                )doc")

        //   .def("standardMolarInternalEnergy", &ChemicalEngine::standardMolarInternalEnergy)
        //   .def("standardMolarHelmholtzEnergy", &ChemicalEngine::standardMolarHelmholtzEnergy)
        .def("standardMolarHeatCapacityConstP",static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::standardMolarHeatCapacityConstP),
             py::arg("ispecies"),
             R"doc(
        Returns the standard molar heat capacity at constant pressure for species (J/K/mol).
        Access specified element with bounds checking.

        :param int ispecies: Index of the species.

        **Example:**
        
        .. code-block:: python
        
            heat_capacity = engine.standardMolarHeatCapacityConstP(0)
            print(heat_capacity)
        )doc")
        .def("standardMolarHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(std::string, std::optional<std::string>) const>(&ChemicalEngine::standardMolarHeatCapacityConstP),
             py::arg("species"), py::arg("phase") = py::none(),
             R"doc(
        Returns the standard molar heat capacity at constant pressure for species (J/K/mol).

       :param str species: Name of the species.
       :param str phase: Name of the phase the species was included in. If None get the first index.

        **Example:**

        .. code-block:: python

            heat_capacity = engine.standardMolarHeatCapacityConstP("SiO2")
            print(heat_capacity)
        )doc")
        .def("standardMolarHeatCapacityConstP_i", &ChemicalEngine::standardMolarHeatCapacityConstP_i,
             py::arg("ispecies"),
             R"doc(
        Returns the standard molar heat capacity at constant pressure for species (J/K/mol).
        Access specified element without bounds checking.

        :param int ispecies: Index of the species.

        **Example:**

        .. code-block:: python

            heat_capacity = engine.standardMolarHeatCapacityConstP_i(0)
            print(heat_capacity)
        )doc")
        //   .def("standardMolarHeatCapacityConstV", &ChemicalEngine::standardMolarHeatCapacityConstV)
        .def("phaseMolarGibbsEnergy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMolarGibbsEnergy),
             py::arg("iphase"),
             R"doc(
        Returns the molar Gibbs energy of a specific phase by its index (J/mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_gibbs_energy = engine.phaseMolarGibbsEnergy(0)
            print(molar_gibbs_energy)
        )doc")
        .def("phaseMolarGibbsEnergy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMolarGibbsEnergy),
             py::arg("phase"),
             R"doc(
        Returns the molar Gibbs energy of a specific phase by its index (J/mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            molar_gibbs_energy = engine.phaseMolarGibbsEnergy("aq_gen")
            print(molar_gibbs_energy)
        )doc")
        .def("phaseMolarGibbsEnergy_i", &ChemicalEngine::phaseMolarGibbsEnergy_i,
             py::arg("iphase"),
             R"doc(
        Returns the molar Gibbs energy of a specific phase by its index (J/mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_gibbs_energy = engine.phaseMolarGibbsEnergy_i(0)
            print(molar_gibbs_energy)
        )doc")

        .def("phaseMolarEnthalpy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMolarEnthalpy),
             py::arg("iphase"),
             R"doc(
        Returns the molar enthalpy of a specific phase by its index (J/mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_enthalpy = engine.phaseMolarEnthalpy(0)
            print(molar_enthalpy)
        )doc")
        .def("phaseMolarEnthalpy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMolarEnthalpy),
             py::arg("phase"),
             R"doc(
        Returns the molar enthalpy of a specific phase (J/mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            molar_enthalpy = engine.phaseMolarEnthalpy("aq_gen")
            print(molar_enthalpy)
        )doc")
        .def("phaseMolarEnthalpy_i", &ChemicalEngine::phaseMolarEnthalpy_i,
             py::arg("iphase"),
             R"doc(
        Returns the molar enthalpy of a specific phase by its index (J/mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_enthalpy = engine.phaseMolarEnthalpy_i(0)
            print(molar_enthalpy)
        )doc")

        .def("phaseMolarVolume", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMolarVolume),
             py::arg("iphase"),
             R"doc(
        Returns the molar volume of a specific phase by its index (m³/mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            molar_volume = engine.phaseMolarVolume(0)
            print(molar_volume)
        )doc")
        .def("phaseMolarVolume", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMolarVolume),
             py::arg("phase"),
             R"doc(
        Returns the molar volume of a specific phase (m³/mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            molar_volume = engine.phaseMolarVolume("aq_gen")
            print(molar_volume)
        )doc")
        .def("phaseMolarVolume_i", &ChemicalEngine::phaseMolarVolume_i,
             py::arg("iphase"),
             R"doc(
        Returns the molar volume of a specific phase by its index (m³/mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_volume = engine.phaseMolarVolume_i(0)
            print(molar_volume)
        )doc")

        .def("phaseMolarEntropy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMolarEntropy),
             py::arg("iphase"),
             R"doc(
        Returns the molar entropy of a specific phase by its index (J/K/mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_entropy = engine.phaseMolarEntropy(0)
            print(molar_entropy)
        )doc")
        .def("phaseMolarEntropy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMolarEntropy),
             py::arg("phase"),
             R"doc(
        Returns the molar entropy of a specific phase (J/K/mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            molar_entropy = engine.phaseMolarEntropy("aq_gen")
            print(molar_entropy)
        )doc")
        .def("phaseMolarEntropy_i", &ChemicalEngine::phaseMolarEntropy_i,
             py::arg("iphase"),
             R"doc(
        Returns the molar entropy of a specific phase by its index (J/K/mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            molar_entropy = engine.phaseMolarEntropy_i(0)
            print(molar_entropy)
        )doc")

        //    .def("phaseMolarInternalEnergy", &ChemicalEngine::phaseMolarInternalEnergy)
        //    .def("phaseMolarHelmholtzEnergy", &ChemicalEngine::phaseMolarHelmholtzEnergy)
        .def("phaseMolarHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMolarHeatCapacityConstP),
             py::arg("iphase"),
             R"doc(
        Returns the molar heat capacity at constant pressure of a specific species by its index (J/K/mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the species.

        **Example:**

        .. code-block:: python

            molar_heat_capacity = engine.phaseMolarHeatCapacityConstP(0)
            print(molar_heat_capacity)
        )doc")
        .def("phaseMolarHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMolarHeatCapacityConstP),
             py::arg("phase"),
             R"doc(
        Returns the molar heat capacity at constant pressure of a specific species (J/K/mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            molar_heat_capacity = engine.phaseMolarHeatCapacityConstP("aq_gen")
            print(molar_heat_capacity)
        )doc")
        .def("phaseMolarHeatCapacityConstP_i", &ChemicalEngine::phaseMolarHeatCapacityConstP_i,
             py::arg("iphase"),
             R"doc(
        Returns the molar heat capacity at constant pressure of a specific species by its index (J/K/mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the species.

        **Example:**

        .. code-block:: python

            molar_heat_capacity = engine.phaseMolarHeatCapacityConstP_i(0)
            print(molar_heat_capacity)
        )doc")

        //    .def("phaseMolarHeatCapacityConstV", &ChemicalEngine::phaseMolarHeatCapacitiesConstV)
        .def("phaseSpecificGibbsEnergy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSpecificGibbsEnergy),
             py::arg("iphase"),
             R"doc(
        Returns the specific Gibbs energy of a specific phase by its index (J/kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_gibbs_energy = engine.phaseSpecificGibbsEnergy(0)
            print(specific_gibbs_energy)
        )doc")
        .def("phaseSpecificGibbsEnergy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSpecificGibbsEnergy),
             py::arg("phase"),
             R"doc(
        Returns the specific Gibbs energy of a specific phase (J/kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            specific_gibbs_energy = engine.phaseSpecificGibbsEnergy("aq_gen")
            print(specific_gibbs_energy)
        )doc")
        .def("phaseSpecificGibbsEnergy_i", &ChemicalEngine::phaseSpecificGibbsEnergy_i,
             R"doc(
        Returns the specific Gibbs energy of a specific phase by its index (J/kg).
        Access specified element without bounds checking.

        :param int index: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_gibbs_energy = engine.phaseSpecificGibbsEnergy_i(0)
            print(specific_gibbs_energy)
        )doc")

        .def("phaseSpecificEnthalpy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSpecificEnthalpy),
             py::arg("iphase"),
             R"doc(
        Returns the specific enthalpy of a specific phase by its index (J/kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            specific_enthalpy = engine.phaseSpecificEnthalpy(0)
            print(specific_enthalpy)
        )doc")
        .def("phaseSpecificEnthalpy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSpecificEnthalpy),
             py::arg("phase"),
             R"doc(
        Returns the specific enthalpy of a specific phase (J/kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            specific_enthalpy = engine.phaseSpecificEnthalpy("aq_gen")
            print(specific_enthalpy)
        )doc")
        .def("phaseSpecificEnthalpy_i", &ChemicalEngine::phaseSpecificEnthalpy_i,
             py::arg("iphase"),
             R"doc(
        Returns the specific enthalpy of a specific phase by its index (J/kg).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_enthalpy = engine.phaseSpecificEnthalpy_i(0)
            print(specific_enthalpy)
        )doc")

        .def("phaseSpecificVolume", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSpecificVolume),
             py::arg("iphase"),
             R"doc(
        Returns the specific volume of a specific phase by its index (m³/kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_volume = engine.phaseSpecificVolume(0)
            print(specific_volume)
        )doc")
        .def("phaseSpecificVolume", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSpecificVolume),
             py::arg("phase"),
             R"doc(
        Returns the specific volume of a specific phase (m³/kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            specific_volume = engine.phaseSpecificVolume("aq_gen")
            print(specific_volume)
        )doc")
        .def("phaseSpecificVolume_i", &ChemicalEngine::phaseSpecificVolume_i,
             R"doc(
        Returns the specific volume of a specific phase by its index (m³/kg).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_volume = engine.phaseSpecificVolume_i(0)
            print(specific_volume)
        )doc")

        .def("phaseSpecificEntropy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSpecificEntropy),
             py::arg("iphase"),
             R"doc(
        Returns the specific entropy of a specific phase by its index (J/K/kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            specific_entropy = engine.phaseSpecificEntropy(0)
            print(specific_entropy)
        )doc")
        .def("phaseSpecificEntropy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSpecificEntropy),
             py::arg("phase"),
             R"doc(
        Returns the specific entropy of a specific phase (J/K/kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            specific_entropy = engine.phaseSpecificEntropy("aq_gen")
            print(specific_entropy)
        )doc")
        .def("phaseSpecificEntropy_i", &ChemicalEngine::phaseSpecificEntropy_i,
             py::arg("iphase"),
             R"doc(
        Returns the specific entropy of a specific phase by its index (J/K/kg).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_entropy = engine.phaseSpecificEntropy_i(0)
            print(specific_entropy)
        )doc")

        //    .def("phaseSpecificInternalEnergy", &ChemicalEngine::phaseSpecificInternalEnergy)
        //    .def("phaseSpecificHelmholtzEnergy", &ChemicalEngine::phaseSpecificHelmholtzEnergy)
        .def("phaseSpecificHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSpecificHeatCapacityConstP),
             py::arg("iphase"),
             R"doc(
        Returns the specific heat capacity at constant pressure of a specific phase by its index (J/K/kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_heat_capacity = engine.phaseSpecificHeatCapacityConstP(0)
            print(specific_heat_capacity)
        )doc")
        .def("phaseSpecificHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSpecificHeatCapacityConstP),
             py::arg("phase"),
             R"doc(
        Returns the specific heat capacity at constant pressure of a specific phase (J/K/kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            specific_heat_capacity = engine.phaseSpecificHeatCapacityConstP("aq_gen")
            print(specific_heat_capacity)
        )doc")
        .def("phaseSpecificHeatCapacityConstP_i", &ChemicalEngine::phaseSpecificHeatCapacityConstP_i,
             py::arg("iphase"),
             R"doc(
        Returns the specific heat capacity at constant pressure of a specific phase by its index (J/K/kg).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            specific_heat_capacity = engine.phaseSpecificHeatCapacityConstP_i(0)
            print(specific_heat_capacity)
        )doc")

        //    .def("phaseSpecificHeatCapacityConstV", &ChemicalEngine::phaseSpecificHeatCapacityConstVl)
        .def("phaseDensities", &ChemicalEngine::phaseDensities,
             R"doc(
        Returns the densities of all phases in the system (kg/m³).
        
        **Example:**
        
        .. code-block:: python
        
            densities = engine.phaseDensities()
            print(densities)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseDensity", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseDensity),
             py::arg("iphase"),
             R"doc(
        Returns the density of a specific phase by its index (kg/m³).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            density = engine.phaseDensity(0)
            print(density)
        )doc")
        .def("phaseDensity", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseDensity),
             py::arg("phase"),
             R"doc(
        Returns the density of a specific phase (kg/m³).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            density = engine.phaseDensity("aq_gen")
            print(density)
        )doc")
        .def("phaseDensity_i", &ChemicalEngine::phaseDensity_i,
             py::arg("iphase"),
             R"doc(
        Returns the density of a specific phase by its index (kg/m³).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            density = engine.phaseDensity_i(0)
            print(density)
        )doc")

        .def("phaseMasses", &ChemicalEngine::phaseMasses,
             R"doc(
        Returns the masses of all phases in the system (kg).
        
        **Example:**
        
        .. code-block:: python
        
            masses = engine.phaseMasses()
            print(masses)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseMass", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseMass),
             py::arg("iphase"),
             R"doc(
        Returns the mass of a specific phase by its index (kg).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            mass = engine.phaseMass(0)
            print(mass)
        )doc")
        .def("phaseMass", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseMass),
             py::arg("phase"),
             R"doc(
        Returns the mass of a specific phase (kg).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            mass = engine.phaseMass("aq_gen")
            print(mass)
        )doc")
        .def("phaseMass_i", &ChemicalEngine::phaseMass_i,
             py::arg("iphase"),
             R"doc(
        Returns the mass of a specific phase by its index (kg).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            mass = engine.phaseMass_i(0)
            print(mass)
        )doc")

        .def("phaseAmounts", &ChemicalEngine::phaseAmounts,
             R"doc(
        Returns the amounts of all phases in the system (mol).
        
        **Example:**
        
        .. code-block:: python
        
            amounts = engine.phaseAmounts()
            print(amounts)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseAmount", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseAmount),
             py::arg("iphase"),
             R"doc(
        Returns the amount of a specific phase by its index (mol).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            amount = engine.phaseAmount(0)
            print(amount)
        )doc")
        .def("phaseAmount", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseAmount),
             py::arg("phase"),
             R"doc(
        Returns the amount of a specific phase (mol).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            amount = engine.phaseAmount("aq_gen")
            print(amount)
        )doc")
        .def("phaseAmount_i", &ChemicalEngine::phaseAmount_i,
             py::arg("iphase"),
             R"doc(
        Returns the amount of a specific phase by its index (mol).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            amount = engine.phaseAmount_i(0)
            print(amount)
        )doc")

        .def("phaseVolumes", &ChemicalEngine::phaseVolumes,
             R"doc(
        Returns the volumes of all phases in the system (m³).
        
        **Example:**
        
        .. code-block:: python
        
            volumes = engine.phaseVolumes()
            print(volumes)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseVolume", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseVolume),
             py::arg("iphase"),
             R"doc(
        Returns the volume of a specific phase by its index (m³).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            volume = engine.phaseVolume(0)
            print(volume)
        )doc")
        .def("phaseVolume", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseVolume),
             py::arg("phase"),
             R"doc(
        Returns the volume of a specific phase (m³).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            volume = engine.phaseVolume("aq_gen")
            print(volume)
        )doc")
        .def("phaseVolume_i", &ChemicalEngine::phaseVolume_i,
             py::arg("iphase"),
             R"doc(
        Returns the iphase of a specific phase by its index (m³).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            volume = engine.phaseVolume_i(0)
            print(volume)
        )doc")

        .def("phaseEnthalpies", &ChemicalEngine::phaseEnthalpies,
             R"doc(
        Returns the enthalpies of all phases in the system (J).
        
        **Example:**
        
        .. code-block:: python
        
            enthalpies = engine.phaseEnthalpies()
            print(enthalpies)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseEnthalpy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseEnthalpy),
             py::arg("iphase"),
             R"doc(
        Returns the enthalpy of a specific phase by its index (J).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            enthalpy = engine.phaseEnthalpy(0)
            print(enthalpy)
        )doc")
        .def("phaseEnthalpy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseEnthalpy),
             py::arg("phase"),
             R"doc(
        Returns the enthalpy of a specific phase (J).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            enthalpy = engine.phaseEnthalpy("aq_gen")
            print(enthalpy)
        )doc")
        .def("phaseEnthalpy_i", &ChemicalEngine::phaseEnthalpy_i,
             py::arg("iphase"),
             R"doc(
        Returns the enthalpy of a specific phase by its index (J).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            enthalpy = engine.phaseEnthalpy_i(0)
            print(enthalpy)
        )doc")

        .def("phaseEntropies", &ChemicalEngine::phaseEntropies,
             R"doc(
        Returns the entropies of all phases in the system (J/K).
        
        **Example:**
        
        .. code-block:: python
        
            entropies = engine.phaseEntropies()
            print(entropies)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseEntropy", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseEntropy),
             py::arg("iphase"),
             R"doc(
        Returns the entropy of a specific phase by its index (J/K).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            entropy = engine.phaseEntropy(0)
            print(entropy)
        )doc")
        .def("phaseEntropy", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseEntropy),
             py::arg("phase"),
             R"doc(
        Returns the entropy of a specific phase (J/K).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            entropy = engine.phaseEntropy("aq_gen")
            print(entropy)
        )doc")
        .def("phaseEntropy_i", &ChemicalEngine::phaseEntropy_i,
             py::arg("iphase"),
             R"doc(
        Returns the entropy of a specific phase by its index (J/K).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            entropy = engine.phaseEntropy_i(0)
            print(entropy)
        )doc")

        .def("phaseHeatCapacitiesConstP", &ChemicalEngine::phaseHeatCapacitiesConstP,
             R"doc(
        Returns the isobaric heat capacities of all phases in the system (J/K).
        
        **Example:**
        
        .. code-block:: python
        
            heat_capacities = engine.phaseHeatCapacitiesConstP()
            print(heat_capacities)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseHeatCapacityConstP),
             py::arg("iphase"),
             R"doc(
        Returns the isobaric heat capacity of a specific phase by its index (J/K).
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.
        
        **Example:**
        
        .. code-block:: python
        
            heat_capacity = engine.phaseHeatCapacityConstP(0)
            print(heat_capacity)
        )doc")
        .def("phaseHeatCapacityConstP", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseHeatCapacityConstP),
             py::arg("phase"),
             R"doc(
        Returns the isobaric heat capacity of a specific phase (J/K).

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            heat_capacity = engine.phaseHeatCapacityConstP("aq_gen")
            print(heat_capacity)
        )doc")
        .def("phaseHeatCapacityConstP_i", &ChemicalEngine::phaseHeatCapacityConstP_i,
             py::arg("iphase"),
             R"doc(
        Returns the isobaric heat capacity of a specific phase by its index (J/K).
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            heat_capacity = engine.phaseHeatCapacityConstP_i(0)
            print(heat_capacity)
        )doc")

        .def("phaseSatIndices", &ChemicalEngine::phaseSatIndices,
             R"doc(
        Returns the saturation indices of all phases in the system.
        
        **Example:**
        
        .. code-block:: python
        
            sat_indices = engine.phaseSatIndices()
            print(sat_indices)
        )doc",
             py::return_value_policy::reference_internal)

        .def("phaseSatIndex", static_cast<double (ChemicalEngine::*)(Index) const>(&ChemicalEngine::phaseSatIndex),
             py::arg("iphase"),
             R"doc(
        Returns the saturation index of a specific phase by its index.
        Access specified element with bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            sat_index = engine.phaseSatIndex(0)
            print(sat_index)
        )doc")
        .def("phaseSatIndex", static_cast<double (ChemicalEngine::*)(std::string) const>(&ChemicalEngine::phaseSatIndex),
             py::arg("phase"),
             R"doc(
        Returns the saturation index of a specific phase.

        :param str phase: Name of the phase.

        **Example:**

        .. code-block:: python

            sat_index = engine.phaseSatIndex("aq_gen")
            print(sat_index)
        )doc")
        .def("phaseSatIndex_i", &ChemicalEngine::phaseSatIndex_i,
             py::arg("iphase"),
             R"doc(
        Returns the saturation index of a specific phase by its index.
        Access specified element without bounds checking.

        :param int iphase: Index of the phase.

        **Example:**

        .. code-block:: python

            sat_index = engine.phaseSatIndex_i(0)
            print(sat_index)
        )doc")

        .def("systemMass", &ChemicalEngine::systemMass,
             R"doc(
        Returns the total mass of the system (kg).
        
        **Example:**
        
        .. code-block:: python
        
            mass = engine.systemMass()
            print(mass)
        )doc")

        .def("systemVolume", &ChemicalEngine::systemVolume,
             R"doc(
        Returns the total volume of the system (m³).
        
        **Example:**
        
        .. code-block:: python
        
            volume = engine.systemVolume()
            print(volume)
        )doc")

        .def("systemGibbsEnergy", &ChemicalEngine::systemGibbsEnergy,
             R"doc(
        Returns the total Gibbs energy of the system (J).
        
        **Example:**
        
        .. code-block:: python
        
            gibbs_energy = engine.systemGibbsEnergy()
            print(gibbs_energy)
        )doc")

        .def("systemEnthalpy", &ChemicalEngine::systemEnthalpy,
             R"doc(
        Returns the total enthalpy of the system (J).
        
        **Example:**
        
        .. code-block:: python
        
            enthalpy = engine.systemEnthalpy()
            print(enthalpy)
        )doc")

        .def("systemEntropy", &ChemicalEngine::systemEntropy,
             R"doc(
        Returns the total entropy of the system (J/K).
        
        **Example:**
        
        .. code-block:: python
        
            entropy = engine.systemEntropy()
            print(entropy)
        )doc")

        .def("systemHeatCapacityConstP", &ChemicalEngine::systemHeatCapacityConstP,
             R"doc(
        Returns the total isobaric heat capacity of the system (J/K).
        
        **Example:**
        
        .. code-block:: python
        
            heat_capacity = engine.systemHeatCapacityConstP()
            print(heat_capacity)
        )doc")

        .def("ionicStrength", &ChemicalEngine::ionicStrength,
             R"doc(
        Returns the ionic strength of the system (mol/L).
        
        **Example:**
        
        .. code-block:: python
        
            ionic_strength = engine.ionicStrength()
            print(ionic_strength)
        )doc")

        .def("pH", &ChemicalEngine::pH,
             R"doc(
        Returns the pH of the system (dimensionless).
        
        **Example:**
        
        .. code-block:: python
        
            ph_value = engine.pH()
            print(ph_value)
        )doc")

        .def("pe", &ChemicalEngine::pe,
             R"doc(
        Returns the pe (electron activity) of the system (dimensionless).
        
        **Example:**
        
        .. code-block:: python
        
            pe_value = engine.pe()
            print(pe_value)
        )doc")

        .def("Eh", &ChemicalEngine::Eh,
             R"doc(
        Returns the redox potential (Eh) of the system (V).
        
        **Example:**
        
        .. code-block:: python
        
            eh_value = engine.Eh()
            print(eh_value)
        )doc")

        .def("aqueousPhaseName", &ChemicalEngine::aqueousPhaseName,
              R"doc(
        Returns the aqueous phase name. If empty, the aqueous phase is not in system.

        **Example:**

        .. code-block:: python

            name = engine.aqueousPhaseName()
            print(name)
        )doc")

        .def("gasPhaseName", &ChemicalEngine::gasPhaseName,
             R"doc(
        Returns the gaseous phase name. If empty, the gaseous phase is not in system.

        **Example:**

        .. code-block:: python

            name = engine.gasPhaseName()
            print(name)
        )doc")


        .def("__repr__", [](const ChemicalEngine &self)
             {
            std::stringstream ss;
            ss << self;
            return ss.str(); }, R"doc(
        Returns a string representation of the ChemicalEngine instance.
        
        **Example:**
        
        .. code-block:: python
        
            print(engine)
        )doc");
}
