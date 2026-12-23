/**
 * @file ChemicalEngine.hpp
 * @brief Header file for the ChemicalEngine class.
 *
 * xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
 * This file defines the classes and functions for Gibbs-energy minimization
 * thermodynamic modeling with xGEMS. Units used throughout the API are:
 * - Temperature: Kelvin (K)
 * - Pressure: Pascals (Pa)
 * - Amounts: moles (mol)
 * - Mass: kilograms (kg)
 * - Volume: cubic meters (m³)
 * - Energies: Joules (J) or Joules per mole (J/mol) as appropriate.
 *
 * Example applications of these functions can be found in the demos at:
 * /demos/
 *
 * @note The examples below are indicative; please ensure that your vectors
 *       and matrices (such as VectorConstRef) are properly defined (e.g., using Eigen).
 *
 * @author Allan Leal, Dmtrii Kulik, G.D. Miron
 * @date 2025
 *
 * license GNU General Public License v3 or later
 */

#pragma once

// C++ includes
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <optional>
#include <map>
#include <utility>
#include <vector>

// xGEMS includes (assumed to define Index and Eigen-based vector/matrix types)
#include <xGEMS/Index.hpp>
#include <xGEMS/Eigen.hpp>

namespace xGEMS
{

// Forward declaration to avoid circular dependency with Material.hpp
class Material;

  /**
   * @brief Default minimum amount (mol) given to an element that the bulk composition does not contain.
   *
   * Each element of the chemical system needs an amount larger than zero in the solver.
   * Thus xGEMS gives a small amount to each element that is not in the bulk composition.
   *
   * The Optima solver modes keep each species above a floor amount.
   * If the amount of an element is smaller than its species need at this floor, GEMS3K repairs the mass balance
   * after the solve. GEMS3K then writes the warning "N element(s) have less material than the solver's floor amount allows".
   * The default 1e-11 mol is large enough for most systems.
   * Use `min_amount` (or `Material::min_amount`) to set another value.
   */
  constexpr double default_min_element_amount = 1.0e-11;

  /**
   * @brief Updates logger settings.
   *
   * Configures logging behavior for the ChemicalEngine.
   *
   * @param use_cout If true, prints log messages to stdout.
   * @param logfile_name The filename for a rotating log file. If empty, file logging is disabled.
   * @param log_level Verbosity level for logging (trace = 0, debug = 1, info = 2, warn = 3, err = 4, critical = 5, off = 6 ).
   *
   * xGEMS creates the log file when the first message is written to it.
   * Thus no empty file stays when nothing is logged (for example with `log_level` = 6).
   *
   * The Optima solver writes its warnings at warning level.
   * An example is "Proceeding with linear-search algorithm even though current Newton step is not a descent direction".
   * These warnings go to the console if `use_cout` is true and `log_level` <= 3.
   * They go to the log file if you give a file name. With `log_level` >= 4, xGEMS does not log them.
   *
   * The GEMS3K logging documentation describes each value, the loggers and the configuration file:
   * https://github.com/gemshub/GEMS3K/blob/master/Docs/spdlog-doc.md
   *
   * @code
   * // Example: Enable stdout logging and log to "chemical_log.txt" with verbosity level 2.
   * xGEMS::update_loggers(true, "chemical_log.txt", 2);
   * @endcode
   */
  void update_loggers(bool use_cout, const std::string &logfile_name, size_t log_level);

  /**
   * @brief Switch the failure reports on or off, and set their limits.
   *
   * A failed calculation gets a report with the status, the error code, the reason and tips.
   * The reports are on by default. Only the first `report_max` reports are shown (default 10).
   * The first `dump_max` failed calculations also write their input files and the report (default 1).
   * A BAD result gets one short message, with the same limit. It gets a report if `report_bad` is 1 (default 0).
   * A negative value keeps the current value.
   *
   * @code
   * xGEMS::set_failure_report(false);              // no reports, no dumps
   * xGEMS::set_failure_report(true, 3, 0);         // show 3 reports, write no dump
   * xGEMS::set_failure_report(true, -1, -1, 1);    // also report BAD results
   * @endcode
   */
  void set_failure_report(bool on, long report_max = -1, long dump_max = -1, int report_bad = -1);

  /**
   * @brief Set the function that shows a failure report.
   *
   * The default function writes the report to the standard error stream.
   * The Python module shows the report as a Python warning.
   */
  void set_failure_notifier(std::function<void(const std::string&)> notifier);

  /**
   * @brief Switch the warning for a temperature or pressure outside the exported table on or off.
   *
   * The warning goes to the log once for each engine (logger "tnode", level warn), and to the notifier once in the process.
   * The warning is on by default. The switch applies to all engines and does not change the results.
   * set_table_warning(true) also gives the next warning to the notifier again.
   *
   * @code
   * xGEMS::set_table_warning(false);
   * @endcode
   */
  void set_table_warning(bool on);

  /**
   * @brief Set a function that also shows the warning for a temperature or pressure outside the exported table.
   *
   * By default there is no function. The Python module shows the warning as a Python warning.
   */
  void set_table_notifier(std::function<void(const std::string&)> notifier);

  /**
   * @brief Switch the warning for elements below the Optima floor amount on or off.
   *
   * An element can have less material than its species need at the smallest amount the Optima solver uses.
   * Then the Optima answer can have wrong saturation indices for the phases of that element, and a call of the
   * GEMS3K IPM solver can fail when Optima must finish it. The notifier gets this warning once in the process; GEMS3K
   * writes it to the log on each such call. The warning is on by default. The switch applies to all engines and does
   * not change the results. set_floor_warning(true) also gives the next warning to the notifier again.
   *
   * @code
   * xGEMS::set_floor_warning(false);
   * @endcode
   */
  void set_floor_warning(bool on);

  /**
   * @brief Set a function that shows the warning for elements below the Optima floor amount.
   *
   * By default there is no function. The Python module shows the warning as a Python warning.
   */
  void set_floor_notifier(std::function<void(const std::string&)> notifier);

  /**
   * @brief Options for configuring a ChemicalEngine instance.
   *
   * This structure contains settings (e.g., initial approximation method) that affect
   * the performance and accuracy of the equilibrium computations.
   *
   * @note The member `warmstart` indicates whether a "smart" (fast but possibly less
   *       accurate) initial approximation is used.
   *
   * @code
   * // Example: Disable warm start when a more robust (cold start) solution is needed.
   * xGEMS::ChemicalEngineOptions options;
   * options.warmstart = false;
   * @endcode
   */
  struct ChemicalEngineOptions
  {
    /// Use smart start initial approximation (faster convergence, may be less accurate).
    bool warmstart = false;
    bool print_zero_amounts = false; // print zero amounts in the output

    /// Solver mode. "aia": GEMS3K IPM solver, cold start. "sia": GEMS3K IPM solver, warm start.
    /// "aop": Optima solver, cold start. "sop": Optima solver, warm start.
    /// "hop": IPM solver, then an Optima check, cold start. "shp": the same, warm start.
    /// If `warmstart` is set, "aia" runs as "sia", "aop" as "sop" and "hop" as "shp".
    std::string solver_mode = "aia";
  };

  /**
   * @brief Result of ChemicalEngine::traceRegimes() for one trace element.
   */
  struct TraceRegime
  {
    /// Element index (the index setB()/elementAmounts() use).
    Index element = -1;
    /// Element name.
    std::string name;
    /// Bulk amount as given (mol).
    double amount = 0.;
    /// LINEAR (phase fractions unchanged at every factor), SATURATED (a pure
    /// phase of the element is present and its dissolved amount is constant),
    /// BOUNDARY (a pure phase of the element appears or disappears), NONLINEAR,
    /// STRANDED (all of it is in one multi-species phase present in a trace
    /// amount; may be combined, e.g. "STRANDED+NONLINEAR") or FAILED.
    std::string verdict;
    /// Largest change of a phase fraction over the factors.
    double maxFractionChange = 0.;
    /// Fractions of the element per phase (> 1e-4), largest first.
    std::vector<std::pair<std::string, double>> phases;
    /// Phases that appear or disappear across the factors.
    std::vector<std::string> boundaryPhases;
  };

  /**
   * @class ChemicalEngine
   * @brief Class for equilibrium computations and thermodynamic analysis.
   *
   * The ChemicalEngine performs Gibbs energy minimization to compute the equilibrium
   * state of a chemical system. Its API provides methods to load system data, update
   * component amounts, set options, and query resulting thermodynamic properties.
   */
  class ChemicalEngine
  {
  public:
    // Initialization and Configuration
    /**
     * @brief Default constructor.
     *
     * Creates an empty ChemicalEngine instance. Use one of the initialization routines
     * (such as initialize() or initializeFromJsonStrings()) to configure the system.
     *
     * @code
     * // Example: Create an engine and then initialize it with a system file.
     * xGEMS::ChemicalEngine engine;
     * engine.initialize("my-system-dat.lst"); // Temperature in K, Pressure in Pa.
     * @endcode
     */
    ChemicalEngine();

    /**
     * @brief Constructs a ChemicalEngine instance by loading a GEM-Selektor project file.
     *
     * @param filename The file path for the chemical system definition (e.g., "my-system-dat.lst").
     *
     * @code
     * // Example: Directly initialize the engine from a project file.
     * xGEMS::ChemicalEngine engine("my-system-dat.lst");
     * @endcode
     */
    ChemicalEngine(std::string filename);

    /**
     * @brief Destructor.
     *
     * Cleans up resources. No explicit example is necessary.
     */
    virtual ~ChemicalEngine();

    /**
     * @brief Constructs a copy of another engine.
     *
     * The copy has its own chemical system, settings and last result, without reading any file.
     * A warm calculation of the copy starts from the last result of the other engine.
     *
     * @code
     * xGEMS::ChemicalEngine engine("my-system-dat.lst");
     * engine.equilibrate(T, P, b);
     * xGEMS::ChemicalEngine cell(engine);
     * @endcode
     */
    ChemicalEngine(const ChemicalEngine &other);

    /// @brief Deleted assignment operator.
    auto operator=(ChemicalEngine other) -> ChemicalEngine & = delete;

    /**
     * @brief Reallocates internal arrays.
     *
     * Should be invoked after the system composition changes to ensure proper memory
     * configuration.
     *
     * @code
     * // Example: After modifying system composition, reallocate arrays.
     * engine.reallocateEngineArrays();
     * @endcode
     */
    auto reallocateEngineArrays() -> void;

    /**
     * @brief Initializes the ChemicalEngine from a GEM-Selektor project file.
     *
     * Reads the file and configures the chemical system defined inside it.
     *
     * @param filename Path to the system definition file (e.g., "my-system-dat.lst").
     *
     * @code
     * // Example: Initialize using the system definition file.
     * xGEMS::ChemicalEngine engine;
     * engine.initialize("my-system-dat.lst");
     * @endcode
     */
    auto initialize(std::string filename) -> void;

    /**
     * @brief Initializes the ChemicalEngine using JSON strings.
     *
     * Configures the engine from three JSON strings:
     * - dch_json: Defines the chemical system.
     * - ipm_json: Contains calculation parameters and settings.
     * - dbr_json: Specifies the input node composition.
     * These strings can be obtained from the GEM-Selektor exported GEMS3K system files as JSON (*-imp.json, *-dbc.json, *-dbr.json).
     *
     * @param dch_json JSON string describing the chemical system.
     * @param ipm_json JSON string with parameter and algorithm settings.
     * @param dbr_json JSON string containing node composition details.
     *
     * @code
     * // Example: Initialize using JSON-based input.
     * std::string dch = "{}";
     * std::string ipm = "{}";
     * std::string dbr = "{}";
     * engine.initializeFromJsonStrings(dch, ipm, dbr);
     * @endcode
     */
    auto initializeFromJsonStrings(std::string dch_json, std::string ipm_json, std::string dbr_json) -> void;

    /**
     * @brief Reads a DBR file from disk.
     *
     * Loads system composition and parameter data from a DBR file.
     *
     * @param filename Path to the input DBR file (e.g., "*-dbr.json/.dat").
     *
     * @code
     * // Example: Read system composition from a DBR file.
     * engine.readDbrFromFile("my-system-dbr-0-0000.json");
     * @endcode
     */
    auto readDbrFromFile(std::string filename) -> void;

    /**
     * @brief Reads System DBR composition from a JSON string.
     *
     * Updates the system composition using JSON information.
     *
     * @param dbr_json JSON string containing DBR composition data.
     *
     * @code
     * // Example: Update composition dynamically from a JSON string.
     * engine.readDbrFromJsonString("{}");
     * @endcode
     */
    auto readDbrFromJsonString(std::string dbr_json) -> void;

    /**
     * @brief Writes the current DBR to a file (key-value format).
     *
     * Saves the state of the system (after equilibrium calculations) into a DBR file.
     *
     * @param filename Path to the output DBR file (e.g., "my-system-dbr-0-0001.dat").
     *
     * @code
     * // Example: Save the current state to"my-system-dbr-0-0001.dat".
     * engine.writeDbrToFile("my-system-dbr-0-0001.dat");
     * @endcode
     */
    auto writeDbrToFile(std::string filename) -> void;

    /**
     * @brief Returns the current DBR as a JSON string.
     *
     * @return A JSON string representing the system composition.
     *
     * @code
     * // Example: Retrieve the system state as JSON.
     * std::string json_state = engine.writeDbrToJsonString();
     * std::cout << json_state << std::endl;
     * @endcode
     */
    auto writeDbrToJsonString() -> const std::string;

    /**
     * @brief Writes a DBR file with the given input (T in K, P in Pa, element amounts in mol).
     * The engine keeps its own temperature, pressure, composition and results.
     * T and P are written as given: the calculation checks them.
     */
    auto writeInputDbrToFile(double T, double P, VectorConstRef b, std::string filename) -> void;

    /// Writes a DBR JSON string with the given input, in the same way as writeInputDbrToFile().
    auto writeInputDbrToJsonString(double T, double P, VectorConstRef b) -> const std::string;

    /**
     * @brief Reads a node state (DBR) from a JSON string. The next warm calculation starts from its result.
     *
     * Use it to give a new engine the result of an engine that solved the same or a similar composition.
     * A new engine then does not need a cold start.
     * The next calculation in a warm mode (sia, sop, shp) starts from the species amounts of this DBR.
     * A cold mode (aia, aop, hop) ignores this start.
     *
     * @param dbr_json JSON string from writeDbrToJsonString() of a solved engine.
     *
     * @code
     * // Example: start a new engine from the result of a solved engine.
     * other.startFromDbrJsonString(engine.writeDbrToJsonString());
     * other.equilibrate(T, P, b);
     * @endcode
     */
    auto startFromDbrJsonString(std::string dbr_json) -> void;

    /**
     * @brief Returns the number of elements in the system.
     *
     * @return (Index) Total number of elements.
     *
     * @code
     * // Example: Get the number of elements.
     * Index nElements = engine.numElements();
     * std::cout << "Elements: " << nElements << std::endl;
     * @endcode
     */
    auto numElements() const -> Index;

    /**
     * @brief Returns the number of species in the system.
     *
     * @return (Index) Total number of chemical species.
     *
     * @code
     * // Example: Display the number of species.
     * Index speciesCount = engine.numSpecies();
     * std::cout << "Species: " << speciesCount << std::endl;
     * @endcode
     */
    auto numSpecies() const -> Index;

    /**
     * @brief Returns the number of phases in the system.
     *
     * @return (Index) Total number of phases.
     *
     * @code
     * // Example: Print the number of phases.
     * Index phases = engine.numPhases();
     * std::cout << "Phases: " << phases << std::endl;
     * @endcode
     */
    auto numPhases() const -> Index;

    /**
     * @brief Returns the number of species in a given phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (Index) Number of species in that phase.
     *
     * @code
     * // Example: For phase with index 0.
     * Index sppInPhase = engine.numSpeciesInPhase(0);
     * std::cout << "Species in phase 0: " << sppInPhase << std::endl;
     * @endcode
     */
    auto numSpeciesInPhase(Index iphase) const -> Index;

    /**
     * @brief Returns the number of species in a phase identified by name.
     *
     * @param phase (std::string) Phases name.
     * @return (Index) Number of species in that phase.
     *
     * @code
     * // Example: For phase with index 0.
     * Index sppInPhase = engine.numSpeciesInPhase("aq_gen");
     * std::cout << "Species in phase aq_gen: " << sppInPhase << std::endl;
     * @endcode
     */
    auto numSpeciesInPhase(std::string phase) const -> Index;

    /**
     * @brief Returns the number of species in a given phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (Index) Number of species in that phase.
     *
     * @code
     * // Example: For phase with index 0.
     * Index sppInPhase = engine.numSpeciesInPhase_i(0);
     * std::cout << "Species in phase 0: " << sppInPhase << std::endl;
     * @endcode
     */
    auto numSpeciesInPhase_i(Index iphase) const -> Index;

    /**
     * @brief Returns the name of an element.
     * Access specified element with bounds checking.
     *
     * @param ielement (Index) Index of the element.
     * @return (std::string) Element name.
     *
     * @code
     * // Example: Get the name of the first element.
     * std::string element = engine.elementName(0);
     * std::cout << "Element 0: " << element << std::endl;
     * @endcode
     */
    auto elementName(Index ielement) const -> std::string;

    /**
     * @brief Returns the name of an element.
     * Access specified element without bounds checking.
     *
     * @param ielement (Index) Index of the element.
     * @return (std::string) Element name.
     *
     * @code
     * // Example: Get the name of the first element.
     * std::string element = engine.elementName_i(0);
     * std::cout << "Element 0: " << element << std::endl;
     * @endcode
     */
    auto elementName_i(Index ielement) const -> std::string;

    /**
     * @brief Returns the name of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (std::string) Species name.
     *
     * @code
     * // Example: Retrieve the name of species 0.
     * std::string spName = engine.speciesName(0);
     * std::cout << "Species 0: " << spName << std::endl;
     * @endcode
     */
    auto speciesName(Index ispecies) const -> std::string;

    /**
     * @brief Returns the name of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (std::string) Species name.
     *
     * @code
     * // Example: Retrieve the name of species 0.
     * std::string spName = engine.speciesName_i(0);
     * std::cout << "Species 0: " << spName << std::endl;
     * @endcode
     */
    auto speciesName_i(Index ispecies) const -> std::string;

    /**
     * @brief Returns the electrical charge of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (double) Charge of the species.
     *
     * @code
     * // Example: Get the charge of species with index 0.
     * double charge = engine.speciesCharge(0);
     * std::cout << "Charge: " << charge << std::endl;
     * @endcode
     */
    auto speciesCharge(Index ispecies) const -> double;

    /**
     * @brief Returns the electrical charge of a species identified by name.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Charge of the species.
     *
     * @code
     * // Example: Get the charge of species with index 0.
     * double charge = engine.speciesCharge("SiO2");
     * std::cout << "Charge: " << charge << std::endl;
     * @endcode
     */
    auto speciesCharge(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the electrical charge of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (double) Charge of the species.
     *
     * @code
     * // Example: Get the charge of species with index 0.
     * double charge = engine.speciesCharge_i(0);
     * std::cout << "Charge: " << charge << std::endl;
     * @endcode
     */
    auto speciesCharge_i(Index ispecies) const -> double;

    /**
     * @brief Returns the name of the phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (std::string) Phase name.
     *
     * @code
     * // Example: Retrieve the name of phase 0.
     * std::string phase = engine.phaseName(0);
     * std::cout << "Phase 0: " << phase << std::endl;
     * @endcode
     */
    auto phaseName(Index iphase) const -> std::string;

    /**
     * @brief Returns the name of the phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (std::string) Phase name.
     *
     * @code
     * // Example: Retrieve the name of phase 0.
     * std::string phase = engine.phaseName_i(0);
     * std::cout << "Phase 0: " << phase << std::endl;
     * @endcode
     */
    auto phaseName_i(Index iphase) const -> std::string;

    /**
     * @brief Returns the index of an element by name.
     *
     * @param element (std::string) Element symbol or name.
     * @return (Index) Index of the element (or total elements if not found).
     *
     * @code
     * // Example: Get the index of Oxygen ("O").
     * Index idx = engine.indexElement("O");
     * std::cout << "Index of O: " << idx << std::endl;
     * @endcode
     */
    auto indexElement(std::string element) const -> Index;

    /**
     * @brief Returns the index of a species by name.
     *
     * @param species (std::string) Name of the species.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (Index) Index of the species (or total species if not found).
     *
     * @code
     * // Example: Get the index of water ("H2O@").
     * Index idx = engine.indexSpecies("H2O@");
     * std::cout << "Index of H2O@: " << idx << std::endl;
     * @endcode
     */
    auto indexSpecies(std::string species, std::optional<std::string> phase = std::nullopt) const -> Index;

    /**
     * @brief Returns all species indexes and the corresponding phase names matching the specified name.
     *
     * @param species (std::string) Name of the species.
     * @return (Map) Dictionary of phases and corresponding species index.
     *
     * @code
     * // Example: Retrieve all phase and indices where the species "Anorthite" appears.
     * std::map<std::string, long int> allIndices = engine.indexSpeciesAll("Anorthite");
     * @endcode
     */
    auto indexSpeciesMap(std::string species) const -> std::map<std::string, long int>;

    /**
     * @brief Returns all indices of species matching the specified name.
     *
     * @param species (std::string) Name of the species.
     * @return (VectorXi) Vector of indices.
     *
     * @code
     * // Example: Retrieve all indices where the species "H2O@" appears.
     * VectorXi allIndices = engine.indexSpeciesAll("H2O@");
     * @endcode
     */
    auto indexSpeciesAll(std::string species) const -> VectorXi;

    /**
     * @brief Returns the index of a phase by name.
     *
     * @param phase (std::string) Name of the phase.
     * @return (Index) Index of the phase.
     *
     * @code
     * // Example: Get index for the "aq_gen" phase.
     * Index aqueousIndex = engine.indexPhase("aq_gen");
     * @endcode
     */
    auto indexPhase(std::string phase) const -> Index;

    /**
     * @brief Returns all indices for phases that match the given name.
     *
     * @param phase (std::string) Name of the phase.
     * @return (VectorXi) Vector of indices for matching phases.
     *
     * @code
     * // Example: Retrieve all indices for phase "SiO2".
     * VectorXi phaseIndices = engine.indexPhaseAll("SiO2");
     * @endcode
     */
    auto indexPhaseAll(std::string phase) const -> VectorXi;

    /**
     * @brief Returns the index of the phase containing a given species.
     *
     * @param ispecies (Index) Index of the species.
     * @return (Index) Index of the phase that contains the species.
     *
     * @code
     * // Example: Find the phase of the species with index 0.
     * Index phaseIdx = engine.indexPhaseWithSpecies(0);
     * @endcode
     */
    auto indexPhaseWithSpecies(Index ispecies) const -> Index;

    /**
     * @brief Returns the index of the first species in a specified phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (Index) Index of the first species in that phase or numSpecies if illegal iphase.
     *
     * @code
     * // Example: Get the first species index in phase 0.
     * Index firstSpec = engine.indexFirstSpeciesInPhase(0);
     * @endcode
     */
    auto indexFirstSpeciesInPhase(Index iphase) const -> Index;

    /**
     * @brief Returns the index of the first species in a specified by name phase.
     *
     * @param phase (std::string) Phase name.
     * @return (Index) Index of the first species in that phase or numSpecies if illegal iphase.
     *
     * @code
     * // Example: Get the first species index in phase aq_gen.
     * Index firstSpec = engine.indexFirstSpeciesInPhase("aq_gen");
     * @endcode
     */
    auto indexFirstSpeciesInPhase(std::string phase) const -> Index;

    /**
     * @brief Returns the index of the first species in a specified phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Index of the phase.
     * @return (Index) Index of the first species in that phase or numSpecies if illegal iphase.
     *
     * @code
     * // Example: Get the first species index in phase 0.
     * Index firstSpec = engine.indexFirstSpeciesInPhase_i(0);
     * @endcode
     */
    auto indexFirstSpeciesInPhase_i(Index iphase) const -> Index;

    /**
     * @brief Returns molar masses of elements.
     *
     * @return (VectorConstRef) Vector of molar masses (kg/mol) for each element.
     *
     * @code
     * // Example: Retrieve the element molar masses vector.
     * auto molarMasses = engine.elementMolarMasses();
     * @endcode
     */
    auto elementMolarMasses() const -> VectorConstRef;

    /**
     * @brief Returns molar masses of species.
     *
     * @return (VectorConstRef) Vector of species molar masses (kg/mol).
     *
     * @code
     * // Example: Get the species molar masses.
     * auto spMolarMasses = engine.speciesMolarMasses();
     * @endcode
     */
    auto speciesMolarMasses() const -> VectorConstRef;

    /**
     * @brief Returns the formula matrix (elements x species).
     *
     * @return (MatrixConstRef) Formula matrix where rows correspond to elements and
     * columns correspond to species.
     *
     * @code
     * // Example: Retrieve the formula matrix.
     * auto fMatrix = engine.formulaMatrix();
     * @endcode
     */
    auto formulaMatrix() const -> MatrixConstRef;

    /**
     * @brief Sets the complete species amounts vector.
     *
     * @param n (VectorConstRef) Vector of species amounts (mol).
     *
     * @code
     * // Example: Set all species amounts to 1.0 mol.
     * Eigen::VectorXd n(engine.numSpecies());
     * n.setOnes();
     * engine.setSpeciesAmounts(n);
     * @endcode
     */
    auto setSpeciesAmounts(VectorConstRef n) -> void;

    /**
     * @brief Sets the amount for a species identified by name (as in the GEMS system).
     *
     * @param name (std::string) Species name.
     * @param amount (double) New amount in mol.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     *
     * @code
     * // Example: Set the amount of "CaSO4@" to 0.01 mol.
     * engine.setSpeciesAmount("CaSO4@", 0.01);
     * @endcode
     */
    auto setSpeciesAmount(std::string name, double amount, std::optional<std::string> phase = std::nullopt) -> void;

    /**
     * @brief Sets the amount for a species identified by its index.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @param amount (double) New amount in mol.
     *
     * @code
     * // Example: Set species at index 0 to 0.01 mol.
     * engine.setSpeciesAmount(0, 0.01);
     * @endcode
     */
    auto setSpeciesAmount(Index ispecies, double amount) -> void;

    /**
     * @brief Sets the amount for a species identified by its index.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @param amount (double) New amount in mol.
     *
     * @code
     * // Example: Set species at index 0 to 0.01 mol.
     * engine.setSpeciesAmount_i(0, 0.01);
     * @endcode
     */
    auto setSpeciesAmount_i(Index ispecies, double amount) -> void;

    /**
     * @brief Sets the options for the ChemicalEngine.
     *
     * @param options (const ChemicalEngineOptions&) Configuration options.
     *
     * @code
     * // Example: Disable warm start for higher accuracy.
     * xGEMS::ChemicalEngineOptions opt;
     * opt.warmstart = false;
     * engine.setOptions(opt);
     * @endcode
     */
    auto setOptions(const ChemicalEngineOptions &options) -> void;

    /**
     * @brief Get the current chemical engine options.
     *
     * Returns a constant reference to the internal ChemicalEngineOptions,
     * which control solver behavior, convergence criteria, and output flags.
     * These options can be inspected or copied for modification.
     *
     * @code
     * // Example: Disable warm start for higher accuracy.
     * xGEMS::ChemicalEngineOptions opt = engine.options();
     * opt.warmstart = false;
     * engine.setOptions(opt);
     * @endcode
     *
     * @return const ChemicalEngineOptions& The current engine options.
     */
    auto options() const -> const ChemicalEngineOptions &;

    /**
     * @brief Configures the engine to use a warm (smart) start.
     *
     * Uses previous equilibrium as initial guess (faster convergence).
     *
     * @code
     * // Example: Set smart initial approximation.
     * engine.setWarmStart();
     * @endcode
     */
    auto setWarmStart() -> void;

    /**
     * @brief Configures the engine to use a cold start.
     *
     * Uses a simplex LP initial guess (slower but may yield more accurate results).
     *
     * @code
     * // Example: Force a cold start.
     * engine.setColdStart();
     * @endcode
     */
    auto setColdStart() -> void;

    /**
     * @brief Selects the solver used by subsequent equilibrations.
     *
     * @param mode "aia", "sia", "aop", "sop", "hop" or "shp" (case-insensitive). The default is "aia".
     * @throws std::runtime_error for an unknown mode, or for an Optima mode
     *         when GEMS3K was built without Optima.
     *
     * @code
     * engine.setSolverMode("aop");
     * @endcode
     */
    auto setSolverMode(const std::string& mode) -> void;

    /// Returns the solver mode that runs: "aia", "sia", "aop", "sop", "hop" or "shp".
    /// A set `warmstart` changes "aia" to "sia", "aop" to "sop" and "hop" to "shp".
    auto solverMode() const -> std::string;

    /// Whether the linked GEMS3K was built with the Optima solver.
    static auto builtWithOptima() -> bool;

    /// Returns true if GEMS3K was built with ThermoFun, which reads projects with ThermoFun data.
    static auto builtWithThermoFun() -> bool;

    /**
     * @brief Fixes the pH. The solver finds the titrant amount in the equilibrium calculation.
     *
     * The target applies to the Optima modes ("aop", "sop", "hop" and "shp"). It stays active until clearControlConditions().
     * The modes "aia" and "sia" ignore the target and do not raise an error.
     * Then the pH is free and controlConditionTitrant() returns 0.
     *
     * The titrant becomes part of the bulk composition of the engine.
     * elementAmounts() returns a live view of this composition.
     * Copy the original amounts first if the next calculation must start from them.
     * controlConditionTitrant() gives the amount added.
     *
     * @param pH_target Requested pH.
     * @param tolerance Tolerance on the achieved pH; negative uses the default.
     * @throws std::runtime_error if GEMS3K was built without Optima.
     */
    auto setpHTarget(double pH_target, double tolerance = -1.) -> void;

    /**
     * @brief Constrains Eh (V); see setpHTarget().
     * @throws std::runtime_error if GEMS3K was built without Optima.
     */
    auto setEhTarget(double Eh_target, double tolerance = -1.) -> void;

    /// Removes every registered pH/Eh control condition.
    auto clearControlConditions() -> void;

    /// Returns the titrant amount (mol) for the "pH" or "Eh" condition in the last equilibration.
    /// The value is 0 if the condition was not active.
    auto controlConditionTitrant(const std::string& name) const -> double;

    /**
     * @brief Classifies how each trace element partitions between phases.
     *
     * Re-solves the system cold, in the current solver mode, with all trace
     * element amounts scaled by each factor, and compares the phase fractions.
     * The engine state is restored afterwards.
     *
     * @param factors Multipliers applied to the trace amounts.
     * @param traceRel An element is trace when its amount is at most traceRel
     *                 times the total bulk amount; ignored when ofInterest is given.
     * @param tol Largest phase-fraction change counted as LINEAR.
     * @param ofInterest Element names to check; empty checks every trace element.
     * @return One TraceRegime per checked element, in element order.
     *
     * @code
     * engine.equilibrate(T, P, b);
     * for (auto& r : engine.traceRegimes({0.1, 10.}, 1e-6, 1e-3, {"Cs", "Sr"}))
     *     std::cout << r.name << " " << r.verdict << "\n";
     * @endcode
     */
    auto traceRegimes(const std::vector<double>& factors = {0.1, 10.}, double traceRel = 1e-6,
                      double tol = 1e-3, const std::vector<std::string>& ofInterest = {})
        -> std::vector<TraceRegime>;

    /**
     * @brief Sets an upper bound for a species identified by name.
     *
     * If amount < 0, resets to default 1e6.
     *
     * @param name (std::string) Species name.
     * @param amount (double) Upper limit in mol.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     *
     * @code
     * // Example: Set the upper limit for "SiO2" to 0.1 mol.
     * engine.setSpeciesUpperLimit("SiO2", 0.1);
     * @endcode
     */
    auto setSpeciesUpperLimit(std::string name, double amount, std::optional<std::string> phase = std::nullopt) -> void;

    /**
     * @brief Sets a lower bound for a species identified by name.
     *
     * If amount < 0, resets to default 0.
     *
     * @param name (std::string) Species name.
     * @param amount (double) Lower limit in mol.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     *
     * @code
     * // Example: Set the lower limit for "SiO2" to 0.05 mol.
     * engine.setSpeciesLowerLimit("SiO2", 0.05);
     * @endcode
     */
    auto setSpeciesLowerLimit(std::string name, double amount, std::optional<std::string> phase = std::nullopt) -> void;

    /**
     * @brief Sets an upper bound (maximum amount allowed to form) for a species identified by its index.
     * Access specified element with bounds checking.
     *
     * If amount < 0, resets to default 1e6.
     *
     * @param ispecies (Index) Species index.
     * @param amount (double) Upper limit in mol.
     *
     * @code
     * // Example: Set upper limit for species index 0.
     * engine.setSpeciesUpperLimit(0, 0.1);
     * @endcode
     */
    auto setSpeciesUpperLimit(Index ispecies, double amount) -> void;

    /**
     * @brief Sets a lower bound (minimum amount allowed to form) for a species identified by its index.
     * Access specified element with bounds checking.
     *
     * If amount < 0, resets to default 0.
     *
     * @param ispecies (Index) Species index.
     * @param amount (double) Lower limit in mol.
     *
     * @code
     * // Example: Set lower limit for species index 0.
     * engine.setSpeciesLowerLimit(0, 0.05);
     * @endcode
     */
    auto setSpeciesLowerLimit(Index ispecies, double amount) -> void;

    /**
     * @brief Sets an upper bound (maximum amount allowed to form) for a species identified by its index.
     * Access specified element without bounds checking.
     *
     * If amount < 0, resets to default 1e6.
     *
     * @param ispecies (Index) Species index.
     * @param amount (double) Upper limit in mol.
     *
     * @code
     * // Example: Set upper limit for species index 0.
     * engine.setSpeciesUpperLimit_i(0, 0.1);
     * @endcode
     */
    auto setSpeciesUpperLimit_i(Index ispecies, double amount) -> void;

    /**
     * @brief Sets a lower bound (minimum amount allowed to form) for a species identified by its index.
     * Access specified element without bounds checking.
     *
     * If amount < 0, resets to default 0.
     *
     * @param ispecies (Index) Species index.
     * @param amount (double) Lower limit in mol.
     *
     * @code
     * // Example: Set lower limit for species index 0.
     * engine.setSpeciesLowerLimit_i(0, 0.05);
     * @endcode
     */
    auto setSpeciesLowerLimit_i(Index ispecies, double amount) -> void;

    /**
     * @brief Sets the standard molar Gibbs energy for a species (@ T, P of the system).
     *
     * @param name (std::string) Species name.
     * @param value (double) Standard molar Gibbs energy in J/mol.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     *
     * @code
     * // Example: Set the standard molar Gibbs energy of H2O.
     * engine.setStandardMolarGibbsEnergy("H2O", -237140); // Value in J/mol.
     * @endcode
     */
    auto setStandardMolarGibbsEnergy(std::string name, double value, std::optional<std::string> phase = std::nullopt) -> void;

    /**
     * @brief Sets the standard molar Gibbs energy for a species (@ T, P of the system).
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @param value (double) Standard molar Gibbs energy in J/mol.
     *
     * @code
     * // Example: Set the standard molar Gibbs energy of H2O.
     * engine.setStandardMolarGibbsEnergy(0, -237.13); // Value in J/mol.
     * @endcode
     */
    auto setStandardMolarGibbsEnergy(Index ispecies, double value) -> void;

    /**
     * @brief Sets the standard molar Gibbs energy for a species (@ T, P of the system).
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @param value (double) Standard molar Gibbs energy in J/mol.
     *
     * @code
     * // Example: Set the standard molar Gibbs energy of H2O.
     * engine.setStandardMolarGibbsEnergy_i(0, -237.13); // Value in J/mol.
     * @endcode
     */
    auto setStandardMolarGibbsEnergy_i(Index ispecies, double value) -> void;

    /**
     * @brief Sets upper limits for all species.
     *
     * @param n (VectorConstRef) Vector of upper limits in mol.
     *
     * @code
     * // Example: Set all species' upper limits to values provided in vector "limits".
     * engine.setSpeciesUpperLimits(limits);
     * @endcode
     */
    auto setSpeciesUpperLimits(VectorConstRef n) -> void;

    /**
     * @brief Sets lower limits for all species.
     *
     * @param n (VectorConstRef) Vector of lower limits in mol.
     *
     * @code
     * // Example: Set all species' lower limits.
     * engine.setSpeciesLowerLimits(lowerLimits);
     * @endcode
     */
    auto setSpeciesLowerLimits(VectorConstRef n) -> void;

    /**
     * @brief Sets the pressure and temperature without computing equilibrium.
     *
     * @param P Pressure in Pascals (Pa).
     * @param T Temperature in Kelvin (K).
     * @return (bool) true if PT was set correctly, false if outside the exported table of T and P.
     * With ThermoFun data the result is always true, and a warning is written once outside the table.
     *
     * @code
     * // Example: Set PT to 101325 Pa and 298.15 K.
     * bool no_error = engine.setPT(101325, 298.15);
     * std::cout << (no_error ? "PT set correctly" : "PT error") << std::endl;
     * @endcode
     */
    auto setPT(double P, double T) const -> bool;

    /**
     * @brief Sets the input of the next calculation (T in K, P in Pa, element amounts in mol).
     * T and P are taken as given, as in equilibrate(): the calculation fails if it has no data for them.
     */
    auto setInput(double T, double P, VectorConstRef b) -> void;

    /**
     * @brief Sets the amounts of elements (vector b) without computing equilibrium.
     *
     * @param b (VectorConstRef) Vector of element amounts in mol (order based on the index of elements in the chemical system).
     *
     * @code
     * // Example: Set elements amounts of a solution with 0.001 M MgCl2 0.001 M CO2
     * // elements order: C, Ca, Cl, H, Mg, O, Zz (charge)
     * Eigen::VectorXd b(7);
     * b << 0.001, 1e-09, 0.004, 110.6837, 0.002, 55.34405, 0;  // in mol
     * engine.setB(b);
     * @endcode
     */
    auto setB(VectorConstRef b) -> void;

    /**
     * @brief Re-equilibrates the system with (or without) a warm start.
     *
     * @param warmstart (bool) If true, uses previous data as an initial guess.
     * @return (int) Return code of the re-equilibration.
     *
     * @code
     * // Example: Re-equilibrate with a warm start.
     * int status = engine.reequilibrate(true);
     * @endcode
     *
     * - 0: No GEM re-calculation needed
     * - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.
     *
     * For the other results, the code depends on the solver mode that ran (see setSolverMode()):
     *
     * | Mode | OK | Bad (result not fully trustworthy) | Failure (no result) |
     * |------|----|------------------------------------|---------------------|
     * | aia | 2 | 3 | 4 |
     * | sia | 6 | 7 | 8 |
     * | aop | 11 | 12 | 13 |
     * | sop | 15 | 16 | 17 |
     * | hop | 23 | 24 | 25 |
     * | shp | 27 | 28 | 29 |
     *
     * OK: the result can be used. Bad: there is a result, but check it. The modes aop, sop, hop and shp need
     * GEMS3K built with Optima.
     * The solver modes are explained in the Solver Guide page of the documentation.
     */
    auto reequilibrate(bool warmstart) -> int;

    /**
     * @brief Re-equilibrates the system with (or without) a warm start.
     *
     * @return (int) Return code of the re-equilibration.
     *
     * @code
     * // Example: Re-equilibrate.
     * int status = engine.reequilibrate();
     * @endcode
     *
     * - 0: No GEM re-calculation needed
     * - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.
     *
     * For the other results, the code depends on the solver mode that ran (see setSolverMode()):
     *
     * | Mode | OK | Bad (result not fully trustworthy) | Failure (no result) |
     * |------|----|------------------------------------|---------------------|
     * | aia | 2 | 3 | 4 |
     * | sia | 6 | 7 | 8 |
     * | aop | 11 | 12 | 13 |
     * | sop | 15 | 16 | 17 |
     * | hop | 23 | 24 | 25 |
     * | shp | 27 | 28 | 29 |
     *
     * OK: the result can be used. Bad: there is a result, but check it. The modes aop, sop, hop and shp need
     * GEMS3K built with Optima.
     * The solver modes are explained in the Solver Guide page of the documentation.
     */
    auto reequilibrate() -> int;

    /**
     * @brief Computes the equilibrium state.
     *
     * Uses temperature (K), pressure (Pa), and element amounts (in mol) to compute equilibrium.
     *
     * @param T Temperature in Kelvin (K).
     * @param P Pressure in Pascals (Pa).
     * @param b Vector of element amounts (mol).
     * @return (int) Return code of the equilibrium solver.
     *
     * @code
     * // Example: This vector need to be defined and assembled by the user with the number of elements in the system.
     * // The order of the elements in the vector is based on the index of elements in the chemical system.
     * // Example: Set elements amounts of a solution with 0.001 M MgCl2 0.001 M CO2
     * // elements order: C, Ca, Cl, H, Mg, O, Zz (charge)
     * Eigen::VectorXd b(7);
     * b << 0.001, 1e-09, 0.004, 110.6837, 0.002, 55.34405, 0;  // in mol
     *
     * int retcode = engine.equilibrate(298.15, 101325, b);
     * @endcode
     * - 0: No GEM re-calculation needed
     * - 9: Terminal error in GEMS3K (e.g., memory corruption). Restart required.
     *
     * For the other results, the code depends on the solver mode that ran (see setSolverMode()):
     *
     * | Mode | OK | Bad (result not fully trustworthy) | Failure (no result) |
     * |------|----|------------------------------------|---------------------|
     * | aia | 2 | 3 | 4 |
     * | sia | 6 | 7 | 8 |
     * | aop | 11 | 12 | 13 |
     * | sop | 15 | 16 | 17 |
     * | hop | 23 | 24 | 25 |
     * | shp | 27 | 28 | 29 |
     *
     * OK: the result can be used. Bad: there is a result, but check it. The modes aop, sop, hop and shp need
     * GEMS3K built with Optima.
     * The solver modes are explained in the Solver Guide page of the documentation.
     */
    auto equilibrate(double T, double P, VectorConstRef b) -> int;

    /**
     * @brief Computes the equilibrium state from a Material recipe object.
     *
     * Convenience overload: extracts the element-amount vector from @p material
     * and forwards to equilibrate(T, P, b).
     *
     * @param T Temperature in Kelvin.
     * @param P Pressure in Pascals.
     * @param material A Material object whose b() vector defines the bulk composition.
     * @return Integer return code (same as equilibrate(T, P, b)).
     *
     * @code
     * Material rock(engine);
     * rock.add("SiO2", 1.0, "mol").add("CaCO3", 0.5, "mol");
     * int ret = engine.equilibrate(298.15, 101325, rock);
     * @endcode
     */
    auto equilibrate(double T, double P, const Material& material) -> int;

    /**
     * @brief Checks if the equilibrium calculation converged.
     *
     * @return (bool) True if the last calculation ended with a good result in any solver mode, false otherwise.
     *
     * @code
     * // Example: Check convergence status.
     * bool isConverged = engine.converged();
     * @endcode
     */
    auto converged() const -> bool;

    /**
     * @brief Returns the number of iterations performed during equilibrium.
     *
     * @return (Index) The number of iterations.
     *
     * @code
     * // Example: Display the number of iterations.
     * Index iters = engine.numIterations();
     * std::cout << "Iterations: " << iters << std::endl;
     * @endcode
     */
    auto numIterations() const -> Index;

    /**
     * @brief Returns the rescue step that made the last result.
     *
     * GEMS3K tries a failed call again in steps. The setting `pa_FailRescue` in the `-ipm` file controls this.
     * - 0: the call itself
     * - 1: a warm restart
     * - 2: a composition that changes by a very small amount
     * - 3: a walk from the previous result
     * - 4: looser settings
     * - 5: the other solver
     * - 6: the best balanced attempt. Its status is always BAD.
     *
     * @return (Index) The rescue step, from 0 to 6.
     *
     * @code
     * engine.reequilibrate();
     * if (engine.rescueStep() == 6)
     *     std::cerr << "no good result; the best balanced attempt was returned" << std::endl;
     * @endcode
     */
    auto rescueStep() const -> Index;

    /**
     * @brief Returns the elapsed time of the equilibrium computation.
     *
     * @return (double) Elapsed time in seconds.
     *
     * @code
     * // Example: Get the computation time.
     * double timeSec = engine.elapsedTime();
     * std::cout << "Time: " << timeSec << " s" << std::endl;
     * @endcode
     */
    auto elapsedTime() const -> double;

    /**
     * @brief Returns the error message of the last calculation, or an empty string.
     *
     * @code
     * if (engine.reequilibrate() != 2) std::cout << engine.lastError() << std::endl;
     * @endcode
     */
    auto lastError() const -> std::string;

    /**
     * @brief Returns the failure report of the last calculation, or an empty string.
     *
     * The report gives the status, the error code, the reason and tips.
     * It is empty after a good calculation, or when the failure reports are off.
     */
    auto failureReport() const -> std::string;

    /**
     * @brief Returns the current temperature of the system.
     *
     * @return (double) Temperature in Kelvin (K).
     *
     * @code
     * // Example: Get the system temperature.
     * double temp = engine.temperature();
     * std::cout << "Temperature: " << temp << " K" << std::endl;
     * @endcode
     */
    auto temperature() const -> double;

    /**
     * @brief Returns the current pressure of the system.
     *
     * @return (double) Pressure in Pascals (Pa).
     *
     * @code
     * // Example: Retrieve the system pressure.
     * double press = engine.pressure();
     * std::cout << "Pressure: " << press << " Pa" << std::endl;
     * @endcode
     */
    auto pressure() const -> double;

    /**
     * @brief Returns the amounts of the elements.
     *
     * The order of the elements in the vector is based on the index of elements in the chemical system.
     *
     * @return (VectorConstRef) Vector of element amounts in mol.
     *
     * @code
     * // Example: Get element amounts.
     * auto eAmounts = engine.elementAmounts();
     * @endcode
     */
    auto elementAmounts() const -> VectorConstRef;

    /**
     * @brief Returns the amounts of elements in a specified phase.
     * Access specified element with bounds checking.
     *
     * The order of the elements in the vector is based on the index of elements in the chemical system.
     *
     * @param iphase Index of the phase.
     * @return A vector containing the amounts of each element in the phase (in mol).
     *
     * **Example usage:**
     * @code
     * // Retrieve the element amounts in phase index 0.
     * Eigen::VectorXd elementAmounts = engine.elementAmountsInPhase(0);
     * std::cout << "Element amounts in phase 0: " << elementAmounts.transpose() << std::endl;
     * @endcode
     */
    auto elementAmountsInPhase(Index iphase) const -> Vector;

    /**
     * @brief Returns the amounts of elements in a specified phase.
     *
     * The order of the elements in the vector is based on the index of elements in the chemical system.
     *
     * @param phase Name of the phase.
     * @return A vector containing the amounts of each element in the phase (in mol).
     *
     * **Example usage:**
     * @code
     * // Retrieve the element amounts in phase aq_gen.
     * Eigen::VectorXd elementAmounts = engine.elementAmountsInPhase("aq_gen");
     * std::cout << "Element amounts in phase aq_gen: " << elementAmounts.transpose() << std::endl;
     * @endcode
     */
    auto elementAmountsInPhase(std::string phase) const -> Vector;

    /**
     * @brief Returns the amounts of elements in a specified phase.
     * Access specified element without bounds checking.
     *
     * The order of the elements in the vector is based on the index of elements in the chemical system.
     *
     * @param iphase Index of the phase.
     * @return A vector containing the amounts of each element in the phase (in mol).
     *
     * **Example usage:**
     * @code
     * // Retrieve the element amounts in phase index 0.
     * Eigen::VectorXd elementAmounts = engine.elementAmountsInPhase_i(0);
     * std::cout << "Element amounts in phase 0: " << elementAmounts.transpose() << std::endl;
     * @endcode
     */
    auto elementAmountsInPhase_i(Index iphase) const -> Vector;

    /**
     * @brief Returns the amounts of elements in a specified group of species.
     *
     * The order of the elements in the vector is based on the index of elements in the chemical system.
     *
     * @param ispecies A vector containing the indices of the species whose elemental amounts should be retrieved.
     * @return A vector containing the amounts of each element corresponding to the selected species (in mol).
     *
     * **Example usage:**
     * @code
     * // Retrieve element amounts contributed by species indices {0, 2, 5}.
     * Eigen::VectorXi speciesIndices(3);
     * speciesIndices << 0, 2, 5;
     * Eigen::VectorXd elementAmounts = engine.elementAmountsInSpecies(speciesIndices);
     * std::cout << "Element amounts from selected species: " << elementAmounts.transpose() << std::endl;
     * @endcode
     */
    auto elementAmountsInSpecies(VectorXiConstRef ispecies) const -> Vector;

    /**
     * @brief Returns the amounts of the species.
     *
     * @return (VectorConstRef) Vector of species amounts in mol.
     *
     * @code
     * // Example: Retrieve the species amounts.
     * auto spAmounts = engine.speciesAmounts();
     * @endcode
     */
    auto speciesAmounts() const -> VectorConstRef;

    /**
     * @brief Returns the amount of a species by index.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (double) Amount in mol.
     *
     * @code
     * // Example: Get the species amount at index 0.
     * double amount = engine.speciesAmount(0);
     * @endcode
     */
    auto speciesAmount(Index ispecies) const -> double;

    /**
     * @brief Returns the amount of a species identified by name.
     *
     * @param name (std::string) Species name.
     * @return (double) Amount in mol.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     *
     * @code
     * // Example: Get the amount of "OH-".
     * double waterAmt = engine.speciesAmount("OH-");
     * @endcode
     */
    auto speciesAmount(std::string name, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the amount of a species by index.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Index of the species.
     * @return (double) Amount in mol.
     *
     * @code
     * // Example: Get the species amount at index 0.
     * double amount = engine.speciesAmount_i(0);
     * @endcode
     */
    auto speciesAmount_i(Index ispecies) const -> double;

    /**
     * @brief Returns the upper limits for all species.
     *
     * @return (VectorConstRef) Vector of upper limits in mol.
     *
     * @code
     * // Example: Fetch all species upper limits.
     * auto upperLimits = engine.speciesUpperLimits();
     * @endcode
     */
    auto speciesUpperLimits() const -> VectorConstRef;

    /**
     * @brief Returns the lower limits for all species.
     *
     * @return (VectorConstRef) Vector of lower limits in mol.
     *
     * @code
     * // Example: Get the species lower limits.
     * auto lowerLimits = engine.speciesLowerLimits();
     * @endcode
     */
    auto speciesLowerLimits() const -> VectorConstRef;

    /**
     * @brief Returns the molalities of the species.
     *
     * Assumes the aqueous phase is the first phase.
     *
     * @return (VectorConstRef) Species molalities (mol/kg H2O@).
     *
     * @code
     * // Example: Retrieve species molalities.
     * auto molalities = engine.speciesMolalities();
     * @endcode
     */
    auto speciesMolalities() const -> VectorConstRef;

    /**
     * @brief Returns the mole fractions of the species.
     *
     * @return (VectorConstRef) Mole fractions.
     *
     * @code
     * // Example: Get species mole fractions.
     * auto moleFrac = engine.moleFractions();
     * @endcode
     */
    auto moleFractions() const -> VectorConstRef;

    /**
     * @brief Returns the ln activity coefficients of the species (mole fraction scale).
     *
     * @return (VectorConstRef) ln Activity coefficients.
     *
     * @code
     * // Example: Retrieve ln activity coefficients.
     * auto lnActCoeff = engine.lnActivityCoefficients();
     * @endcode
     */
    auto lnActivityCoefficients() const -> VectorConstRef;

    /**
     * @brief Returns the ln activities of the species.
     *
     * @return (VectorConstRef) ln Activities.
     *
     * @code
     * // Example: Fetch ln activities.
     * auto lnActivities = engine.lnActivities();
     * @endcode
     */
    auto lnActivities() const -> VectorConstRef;

    /**
     * @brief Returns the ln of species concentrations.
     *
     * @return (VectorConstRef) ln concentrations.
     *
     * @code
     * // Example: Get ln concentrations.
     * auto lnConcs = engine.lnConcentrations();
     * @endcode
     */
    auto lnConcentrations() const -> VectorConstRef;

    /**
     * @brief Returns the chemical potentials of the species.
     *
     * @return (VectorConstRef) Chemical potentials in J/mol.
     *
     * @code
     * // Example: Retrieve species chemical potentials.
     * auto chemPot = engine.chemicalPotentials();
     * @endcode
     */
    auto chemicalPotentials() const -> VectorConstRef;

    /**
     * @brief Returns the standard molar Gibbs energy of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar Gibbs energy in J/mol.
     *
     * @code
     * // Example: For species 0.
     * double stdGibbs = engine.standardMolarGibbsEnergy(0);
     * @endcode
     */
    auto standardMolarGibbsEnergy(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar Gibbs energy of a species.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Standard molar Gibbs energy in J/mol.
     *
     * @code
     * // Example: For species 0.
     * double stdGibbs = engine.standardMolarGibbsEnergy("SiO2");
     * @endcode
     */
    auto standardMolarGibbsEnergy(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the standard molar Gibbs energy of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar Gibbs energy in J/mol.
     *
     * @code
     * // Example: For species 0.
     * double stdGibbs = engine.standardMolarGibbsEnergy_i(0);
     * @endcode
     */
    auto standardMolarGibbsEnergy_i(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar enthalpy of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar enthalpy in J/mol.
     *
     * @code
     * double stdEnthalpy = engine.standardMolarEnthalpy(0);
     * @endcode
     */
    auto standardMolarEnthalpy(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar enthalpy of a species.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Standard molar enthalpy in J/mol.
     *
     * @code
     * double stdEnthalpy = engine.standardMolarEnthalpy("SiO2");
     * @endcode
     */
    auto standardMolarEnthalpy(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the standard molar enthalpy of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar enthalpy in J/mol.
     *
     * @code
     * double stdEnthalpy = engine.standardMolarEnthalpy_i(0);
     * @endcode
     */
    auto standardMolarEnthalpy_i(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar volume of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar volume in m³/mol.
     *
     * @code
     * double stdVolume = engine.standardMolarVolume(0);
     * @endcode
     */
    auto standardMolarVolume(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar volume of a species.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Standard molar volume in m³/mol.
     *
     * @code
     * double stdVolume = engine.standardMolarVolume("SiO2");
     * @endcode
     */
    auto standardMolarVolume(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the standard molar volume of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar volume in m³/mol.
     *
     * @code
     * double stdVolume = engine.standardMolarVolume_i(0);
     * @endcode
     */
    auto standardMolarVolume_i(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar entropy of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar entropy in J/(mol·K).
     *
     * @code
     * double stdEntropy = engine.standardMolarEntropy(0);
     * @endcode
     */
    auto standardMolarEntropy(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar entropy of a species.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Standard molar entropy in J/(mol·K).
     *
     * @code
     * double stdEntropy = engine.standardMolarEntropy("SiO2");
     * @endcode
     */
    auto standardMolarEntropy(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the standard molar entropy of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Standard molar entropy in J/(mol·K).
     *
     * @code
     * double stdEntropy = engine.standardMolarEntropy_i(0);
     * @endcode
     */
    auto standardMolarEntropy_i(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar isobaric heat capacity of a species.
     * Access specified element with bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double heatCap = engine.standardMolarHeatCapacityConstP(0);
     * @endcode
     */
    auto standardMolarHeatCapacityConstP(Index ispecies) const -> double;

    /**
     * @brief Returns the standard molar isobaric heat capacity of a species.
     *
     * @param species (std::string) Species name.
     * @param phase (optional, std::string) Name of the phase the species was included in. If default get the first index.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double heatCap = engine.standardMolarHeatCapacityConstP("SiO2");
     * @endcode
     */
    auto standardMolarHeatCapacityConstP(std::string species, std::optional<std::string> phase = std::nullopt) const -> double;

    /**
     * @brief Returns the standard molar isobaric heat capacity of a species.
     * Access specified element without bounds checking.
     *
     * @param ispecies (Index) Species index.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double heatCap = engine.standardMolarHeatCapacityConstP_i(0);
     * @endcode
     */
    auto standardMolarHeatCapacityConstP_i(Index ispecies) const -> double;

    /**
     * @brief Returns the molar Gibbs energy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar Gibbs energy in J/mol.
     *
     * @code
     * double phaseGibbs = engine.phaseMolarGibbsEnergy(0);
     * @endcode
     */
    auto phaseMolarGibbsEnergy(Index iphase) const -> double;

    /**
     * @brief Returns the molar Gibbs energy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Molar Gibbs energy in J/mol.
     *
     * @code
     * double phaseGibbs = engine.phaseMolarGibbsEnergy("aq_gen");
     * @endcode
     */
    auto phaseMolarGibbsEnergy(std::string phase) const -> double;

    /**
     * @brief Returns the molar Gibbs energy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar Gibbs energy in J/mol.
     *
     * @code
     * double phaseGibbs = engine.phaseMolarGibbsEnergy_i(0);
     * @endcode
     */
    auto phaseMolarGibbsEnergy_i(Index iphase) const -> double;

    /**
     * @brief Returns the molar enthalpy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar enthalpy in J/mol.
     *
     * @code
     * double phaseEnthalpy = engine.phaseMolarEnthalpy(0);
     * @endcode
     */
    auto phaseMolarEnthalpy(Index iphase) const -> double;

    /**
     * @brief Returns the molar enthalpy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Molar enthalpy in J/mol.
     *
     * @code
     * double phaseEnthalpy = engine.phaseMolarEnthalpy("aq_gen");
     * @endcode
     */
    auto phaseMolarEnthalpy(std::string phase) const -> double;

    /**
     * @brief Returns the molar enthalpy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar enthalpy in J/mol.
     *
     * @code
     * double phaseEnthalpy = engine.phaseMolarEnthalpy_i(0);
     * @endcode
     */
    auto phaseMolarEnthalpy_i(Index iphase) const -> double;

    /**
     * @brief Returns the molar volume of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar volume in m³/mol.
     *
     * @code
     * double phaseVol = engine.phaseMolarVolume(0);
     * @endcode
     */
    auto phaseMolarVolume(Index iphase) const -> double;

    /**
     * @brief Returns the molar volume of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Molar volume in m³/mol.
     *
     * @code
     * double phaseVol = engine.phaseMolarVolume("aq_gen");
     * @endcode
     */
    auto phaseMolarVolume(std::string phase) const -> double;

    /**
     * @brief Returns the molar volume of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar volume in m³/mol.
     *
     * @code
     * double phaseVol = engine.phaseMolarVolume_i(0);
     * @endcode
     */
    auto phaseMolarVolume_i(Index iphase) const -> double;

    /**
     * @brief Returns the molar entropy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar entropy in J/(mol·K).
     *
     * @code
     * double phaseEnt = engine.phaseMolarEntropy(0);
     * @endcode
     */
    auto phaseMolarEntropy(Index iphase) const -> double;

    /**
     * @brief Returns the molar entropy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Molar entropy in J/(mol·K).
     *
     * @code
     * double phaseEnt = engine.phaseMolarEntropy("aq_gen");
     * @endcode
     */
    auto phaseMolarEntropy(std::string phase) const -> double;

    /**
     * @brief Returns the molar entropy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Molar entropy in J/(mol·K).
     *
     * @code
     * double phaseEnt = engine.phaseMolarEntropy_i(0);
     * @endcode
     */
    auto phaseMolarEntropy_i(Index iphase) const -> double;

    /**
     * @brief Returns the molar isobaric heat capacity of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double phaseCp = engine.phaseMolarHeatCapacityConstP(0);
     * @endcode
     */
    auto phaseMolarHeatCapacityConstP(Index iphase) const -> double;

    /**
     * @brief Returns the molar isobaric heat capacity of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double phaseCp = engine.phaseMolarHeatCapacityConstP("aq_gen");
     * @endcode
     */
    auto phaseMolarHeatCapacityConstP(std::string phase) const -> double;


    /**
     * @brief Returns the molar isobaric heat capacity of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/(mol·K).
     *
     * @code
     * double phaseCp = engine.phaseMolarHeatCapacityConstP_i(0);
     * @endcode
     */
    auto phaseMolarHeatCapacityConstP_i(Index iphase) const -> double;

    /**
     * @brief Returns the specific Gibbs energy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific Gibbs energy in J/kg.
     *
     * @code
     * double specGibbs = engine.phaseSpecificGibbsEnergy(0);
     * @endcode
     */
    auto phaseSpecificGibbsEnergy(Index iphase) const -> double;

    /**
     * @brief Returns the specific Gibbs energy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Specific Gibbs energy in J/kg.
     *
     * @code
     * double specGibbs = engine.phaseSpecificGibbsEnergy("aq_gen");
     * @endcode
     */
    auto phaseSpecificGibbsEnergy(std::string phase) const -> double;

    /**
     * @brief Returns the specific Gibbs energy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific Gibbs energy in J/kg.
     *
     * @code
     * double specGibbs = engine.phaseSpecificGibbsEnergy_i(0);
     * @endcode
     */
    auto phaseSpecificGibbsEnergy_i(Index iphase) const -> double;

    /**
     * @brief Returns the specific enthalpy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific enthalpy in J/kg.
     *
     * @code
     * double specEnthalpy = engine.phaseSpecificEnthalpy(0);
     * @endcode
     */
    auto phaseSpecificEnthalpy(Index iphase) const -> double;

    /**
     * @brief Returns the specific enthalpy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Specific enthalpy in J/kg.
     *
     * @code
     * double specEnthalpy = engine.phaseSpecificEnthalpy("aq_gen");
     * @endcode
     */
    auto phaseSpecificEnthalpy(std::string phase) const -> double;

    /**
     * @brief Returns the specific enthalpy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific enthalpy in J/kg.
     *
     * @code
     * double specEnthalpy = engine.phaseSpecificEnthalpy_i(0);
     * @endcode
     */
    auto phaseSpecificEnthalpy_i(Index iphase) const -> double;

    /**
     * @brief Returns the specific volume of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific volume in m³/kg.
     *
     * @code
     * double specVolume = engine.phaseSpecificVolume(0);
     * @endcode
     */
    auto phaseSpecificVolume(Index iphase) const -> double;

    /**
     * @brief Returns the specific volume of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Specific volume in m³/kg.
     *
     * @code
     * double specVolume = engine.phaseSpecificVolume("aq_gen");
     * @endcode
     */
    auto phaseSpecificVolume(std::string phase) const -> double;

    /**
     * @brief Returns the specific volume of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific volume in m³/kg.
     *
     * @code
     * double specVolume = engine.phaseSpecificVolume_i(0);
     * @endcode
     */
    auto phaseSpecificVolume_i(Index iphase) const -> double;

    /**
     * @brief Returns the specific entropy of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific entropy in J/(kg·K).
     *
     * @code
     * double specEntropy = engine.phaseSpecificEntropy(0);
     * @endcode
     */
    auto phaseSpecificEntropy(Index iphase) const -> double;

    /**
     * @brief Returns the specific entropy of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Specific entropy in J/(kg·K).
     *
     * @code
     * double specEntropy = engine.phaseSpecificEntropy("aq_gen");
     * @endcode
     */
    auto phaseSpecificEntropy(std::string phase) const -> double;

    /**
     * @brief Returns the specific entropy of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Specific entropy in J/(kg·K).
     *
     * @code
     * double specEntropy = engine.phaseSpecificEntropy_i(0);
     * @endcode
     */
    auto phaseSpecificEntropy_i(Index iphase) const -> double;

    /**
     * @brief Returns the specific isobaric heat capacity of a phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/(kg·K).
     *
     * @code
     * double specCp = engine.phaseSpecificHeatCapacityConstP(0);
     * @endcode
     */
    auto phaseSpecificHeatCapacityConstP(Index iphase) const -> double;

    /**
     * @brief Returns the specific isobaric heat capacity of a phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Heat capacity in J/(kg·K).
     *
     * @code
     * double specCp = engine.phaseSpecificHeatCapacityConstP("aq_gen");
     * @endcode
     */
    auto phaseSpecificHeatCapacityConstP(std::string phase) const -> double;

    /**
     * @brief Returns the specific isobaric heat capacity of a phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/(kg·K).
     *
     * @code
     * double specCp = engine.phaseSpecificHeatCapacityConstP_i(0);
     * @endcode
     */
    auto phaseSpecificHeatCapacityConstP_i(Index iphase) const -> double;

    /**
     * @brief Returns the densities of all phases.
     *
     * @return (VectorConstRef) Vector of densities in kg/m³.
     *
     * @code
     * auto densities = engine.phaseDensities();
     * @endcode
     */
    auto phaseDensities() const -> VectorConstRef;

    /**
     * @brief Returns the density of a specified phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Density in kg/m³.
     *
     * @code
     * double density = engine.phaseDensity(0);
     * @endcode
     */
    auto phaseDensity(Index iphase) const -> double;

    /**
     * @brief Returns the density of a specified phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Density in kg/m³.
     *
     * @code
     * double density = engine.phaseDensity("aq_gen");
     * @endcode
     */
    auto phaseDensity(std::string phase) const -> double;

    /**
     * @brief Returns the density of a specified phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Density in kg/m³.
     *
     * @code
     * double density = engine.phaseDensity_i(0);
     * @endcode
     */
    auto phaseDensity_i(Index iphase) const -> double;

    /**
     * @brief Returns the masses of all phases.
     *
     * @return (VectorConstRef) Vector of masses in kg.
     *
     * @code
     * auto masses = engine.phaseMasses();
     * @endcode
     */
    auto phaseMasses() const -> VectorConstRef;

    /**
     * @brief Returns the mass of a specified phase.
     *  Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Mass in kg.
     *
     * @code
     * double mass = engine.phaseMass(0);
     * @endcode
     */
    auto phaseMass(Index iphase) const -> double;

    /**
     * @brief Returns the mass of a specified phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Mass in kg.
     *
     * @code
     * double mass = engine.phaseMass("aq_gen");
     * @endcode
     */
    auto phaseMass(std::string phase) const -> double;

    /**
     * @brief Returns the mass of a specified phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Mass in kg.
     *
     * @code
     * double mass = engine.phaseMass_i(0);
     * @endcode
     */
    auto phaseMass_i(Index iphase) const -> double;

    /**
     * @brief Returns the molar amounts of all phases.
     *
     * @return (VectorConstRef) Vector of phase amounts in mol.
     *
     * @code
     * auto phaseMol = engine.phaseAmounts();
     * @endcode
     */
    auto phaseAmounts() const -> VectorConstRef;

    /**
     * @brief Returns the molar amount of a specific phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Amount in mol.
     *
     * @code
     * double amt = engine.phaseAmount(0);
     * @endcode
     */
    auto phaseAmount(Index iphase) const -> double;

    /**
     * @brief Returns the molar amount of a specific phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Amount in mol.
     *
     * @code
     * double amt = engine.phaseAmount("aq_gen");
     * @endcode
     */
    auto phaseAmount(std::string phase) const -> double;

    /**
     * @brief Returns the molar amount of a specific phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Amount in mol.
     *
     * @code
     * double amt = engine.phaseAmount_i(0);
     * @endcode
     */
    auto phaseAmount_i(Index iphase) const -> double;

    /**
     * @brief Returns the volumes of all phases.
     *
     * @return (VectorConstRef) Vector of volumes in m³.
     *
     * @code
     * auto volumes = engine.phaseVolumes();
     * @endcode
     */
    auto phaseVolumes() const -> VectorConstRef;

    /**
     * @brief Returns the volume of a specific phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Volume in m³.
     *
     * @code
     * double vol = engine.phaseVolume(0);
     * @endcode
     */
    auto phaseVolume(Index iphase) const -> double;

    /**
     * @brief Returns the volume of a specific phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Volume in m³.
     *
     * @code
     * double vol = engine.phaseVolume("aq_gen");
     * @endcode
     */
    auto phaseVolume(std::string phase) const -> double;

    /**
     * @brief Returns the volume of a specific phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Volume in m³.
     *
     * @code
     * double vol = engine.phaseVolume_i(0);
     * @endcode
     */
    auto phaseVolume_i(Index iphase) const -> double;

    /**
     * @brief Returns the enthalpies of all phases.
     *
     * @return (VectorConstRef) Vector of enthalpies in J.
     *
     * @code
     * auto enth = engine.phaseEnthalpies();
     * @endcode
     */
    auto phaseEnthalpies() const -> VectorConstRef;

    /**
     * @brief Returns the enthalpy of a specific phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Enthalpy in J.
     *
     * @code
     * double enth0 = engine.phaseEnthalpy(0);
     * @endcode
     */
    auto phaseEnthalpy(Index iphase) const -> double;

    /**
     * @brief Returns the enthalpy of a specific phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Enthalpy in J.
     *
     * @code
     * double enth0 = engine.phaseEnthalpy("aq_gen");
     * @endcode
     */
    auto phaseEnthalpy(std::string phase) const -> double;

    /**
     * @brief Returns the enthalpy of a specific phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Enthalpy in J.
     *
     * @code
     * double enth0 = engine.phaseEnthalpy_i(0);
     * @endcode
     */
    auto phaseEnthalpy_i(Index iphase) const -> double;

    /**
     * @brief Returns the entropies of all phases.
     *
     * @return (VectorConstRef) Vector of entropies in J/K.
     *
     * @code
     * auto ents = engine.phaseEntropies();
     * @endcode
     */
    auto phaseEntropies() const -> VectorConstRef;

    /**
     * @brief Returns the entropy of a specified phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Entropy in J/(K).
     *
     * @code
     * double ent0 = engine.phaseEntropy(0);
     * @endcode
     */
    auto phaseEntropy(Index iphase) const -> double;

    /**
     * @brief Returns the entropy of a specified phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Entropy in J/(K).
     *
     * @code
     * double ent0 = engine.phaseEntropy("aq_gen");
     * @endcode
     */
    auto phaseEntropy(std::string phase) const -> double;

    /**
     * @brief Returns the entropy of a specified phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Entropy in J/(K).
     *
     * @code
     * double ent0 = engine.phaseEntropy_i(0);
     * @endcode
     */
    auto phaseEntropy_i(Index iphase) const -> double;

    /**
     * @brief Returns the heat capacities (Cp) of all phases.
     *
     * @return (VectorConstRef) Vector of heat capacities in J/K.
     *
     * @code
     * auto cps = engine.phaseHeatCapacitiesConstP();
     * @endcode
     */
    auto phaseHeatCapacitiesConstP() const -> VectorConstRef;

    /**
     * @brief Returns the heat capacity of a specified phase.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/K.
     *
     * @code
     * double cp0 = engine.phaseHeatCapacityConstP(0);
     * @endcode
     */
    auto phaseHeatCapacityConstP(Index iphase) const -> double;

    /**
     * @brief Returns the heat capacity of a specified phase.
     *
     * @param phase (std::string) Phase name.
     * @return (double) Heat capacity in J/K.
     *
     * @code
     * double cp0 = engine.phaseHeatCapacityConstP("aq_gen");
     * @endcode
     */
    auto phaseHeatCapacityConstP(std::string phase) const -> double;

    /**
     * @brief Returns the heat capacity of a specified phase.
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Heat capacity in J/K.
     *
     * @code
     * double cp0 = engine.phaseHeatCapacityConstP_i(0);
     * @endcode
     */
    auto phaseHeatCapacityConstP_i(Index iphase) const -> double;

    /**
     * @brief Returns the saturation indices of all phases (log₁₀ units).
     *
     * @return (VectorConstRef) Vector of saturation indices.
     *
     * @code
     * auto satIdx = engine.phaseSatIndices();
     * @endcode
     */
    auto phaseSatIndices() const -> VectorConstRef;

    /**
     * @brief Returns the saturation index of a specific phase (log₁₀ units).
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Saturation index.
     *
     * @code
     * double sat0 = engine.phaseSatIndex(0);
     * @endcode
     */
    auto phaseSatIndex(Index iphase) const -> double;

    /**
     * @brief Returns the saturation index of a specific phase (log₁₀ units).
     *
     * @param phase (std::string) Phase name.
     * @return (double) Saturation index.
     *
     * @code
     * double sat0 = engine.phaseSatIndex("aq_gen");
     * @endcode
     */
    auto phaseSatIndex(std::string phase) const -> double;

    /**
     * @brief Returns the saturation index of a specific phase (log₁₀ units).
     * Access specified element without bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @return (double) Saturation index.
     *
     * @code
     * double sat0 = engine.phaseSatIndex_i(0);
     * @endcode
     */
    auto phaseSatIndex_i(Index iphase) const -> double;

    /**
     * @brief Returns the total mass of the system.
     *
     * @return (double) System mass in kg.
     *
     * @code
     * double sysMass = engine.systemMass();
     * std::cout << "System mass: " << sysMass << " kg" << std::endl;
     * @endcode
     */
    auto systemMass() const -> double;

    /**
     * @brief Returns the total volume of the system.
     *
     * @return (double) Volume in m³.
     *
     * @code
     * double sysVol = engine.systemVolume();
     * std::cout << "System volume: " << sysVol << " m³" << std::endl;
     * @endcode
     */
    auto systemVolume() const -> double;

    /**
     * @brief Returns the ionic strength of the aqueous phase.
     *
     * @return (double) Ionic strength in molal.
     *
     * @code
     * double ionicStr = engine.ionicStrength();
     * @endcode
     */
    auto ionicStrength() const -> double;

    /**
     * @brief Returns the pH of the aqueous phase.
     *
     * @return (double) pH (in the activity scale (-log10 molal)).
     *
     * @code
     * double ph = engine.pH();
     * @endcode
     */
    auto pH() const -> double;

    /**
     * @brief Returns the pe of the aqueous phase.
     *
     * @return (double) pe (in the activity scale (-log10 molal)).
     *
     * @code
     * double pe = engine.pe();
     * @endcode
     */
    auto pe() const -> double;

    /**
     * @brief Returns the Eh of the aqueous phase.
     *
     * @return (double) Eh (V).
     *
     * @code
     * double eh = engine.Eh();
     * @endcode
     */
    auto Eh() const -> double;

    /**
     * @brief Returns the activity of water (H2O@) in the aqueous phase.
     *
     * @return (double) Water activity (dimensionless). Returns 1.0 if no aqueous phase.
     *
     * @code
     * double aw = engine.waterActivity();
     * @endcode
     */
    auto waterActivity() const -> double;

    /**
     * @brief Returns the osmotic coefficient of the aqueous phase.
     *
     * Computed as Φ = −ln(a_w) × n_water / n_solutes, where n_water is the
     * moles of H2O@ and n_solutes is the sum of all other aqueous species amounts.
     * Returns 1.0 for pure water or if no aqueous phase is present.
     *
     * @return (double) Osmotic coefficient (dimensionless).
     *
     * @code
     * double phi = engine.osmoticCoefficient();
     * @endcode
     */
    auto osmoticCoefficient() const -> double;

    /**
     * @brief Returns the total Gibbs energy of the system.
     *
     * @return (double) Gibbs energy in J/mol.
     *
     * @code
     * double sysGibbs = engine.systemGibbsEnergy();
     * @endcode
     */
    auto systemGibbsEnergy() const -> double;

    /**
     * @brief Returns the total enthalpy of the system.
     *
     * @return (double) Enthalpy in J.
     *
     * @code
     * double sysEnthalpy = engine.systemEnthalpy();
     * @endcode
     */
    auto systemEnthalpy() const -> double;

    /**
     * @brief Returns the total entropy of the system.
     *
     * @return (double) Entropy in J/K.
     *
     * @code
     * double sysEntropy = engine.systemEntropy();
     * @endcode
     */
    auto systemEntropy() const -> double;

    /**
     * @brief Returns the total isobaric heat capacity of the system.
     *
     * @return (double) Heat capacity in J/K.
     *
     * @code
     * double sysCp = engine.systemHeatCapacityConstP();
     * @endcode
     */
    auto systemHeatCapacityConstP() const -> double;

    /**
     * @brief Returns the per-element mass balance residual (mol) after equilibration.
     *
     * Computes W·n − b, where W is the formula matrix, n is the species amounts
     * vector, and b is the input element amounts (bulk composition). Values near
     * zero confirm a well-converged result; large values signal solver failure or
     * an inconsistent system.
     *
     * @return (Vector) Residuals in mol, same element order as elementAmounts().
     *
     * @code
     * auto errors = engine.massBalanceErrors();
     * @endcode
     */
    auto massBalanceErrors() const -> Vector;

    /**
     * @brief Returns the per-element relative mass balance residual after equilibration.
     *
     * Computes (W·n − b) / b element-wise. Elements whose input amount b ≈ 0
     * (e.g., the charge row Zz) are returned as 0.
     *
     * @return (Vector) Dimensionless relative residuals, same order as elementAmounts().
     *
     * @code
     * auto rel = engine.massBalanceRelativeErrors();
     * @endcode
     */
    auto massBalanceRelativeErrors() const -> Vector;

    /**
     * @brief Returns the aqueous phase name.
     *
     * @return (string) aqueous phase name. If empty, the aqueous phase is not in system.
     *
     * @code
     * auto aqueous_name = engine.aqueousPhaseName();
     * @endcode
    */
    auto aqueousPhaseName() const -> std::string;

    /**
     * @brief Returns the gaseous phase name.
     *
     * @return (string) gaseous phase name. If empty, the gaseous phase is not in system.
     *
     * @code
     * auto gaseous_name = engine.gasPhaseName();
     * @endcode
    */
    auto gasPhaseName() const -> std::string;

    // -----------------------------------------------------------------------
    // Phase existence queries
    // -----------------------------------------------------------------------

    /**
     * @brief Returns true if a phase has a molar amount above the threshold.
     * Access specified element with bounds checking.
     *
     * @param iphase (Index) Phase index.
     * @param threshold (double) Minimum amount in mol, default 1e-12.
     * @return (bool) True if the phase amount exceeds the threshold.
     *
     * @code
     * bool calcite_present = engine.phaseIsPresent(engine.indexPhase("Calcite"));
     * @endcode
     */
    auto phaseIsPresent(Index iphase, double threshold = 1e-12) const -> bool;

    /**
     * @brief Returns true if a phase identified by name has a molar amount above the threshold.
     *
     * @param phase (std::string) Phase name.
     * @param threshold (double) Minimum amount in mol, default 1e-12.
     * @return (bool) True if the phase amount exceeds the threshold.
     *
     * @code
     * bool calcite_present = engine.phaseIsPresent("Calcite");
     * @endcode
     */
    auto phaseIsPresent(std::string phase, double threshold = 1e-12) const -> bool;

    /**
     * @brief Returns the names of all phases whose molar amount exceeds the threshold.
     *
     * @param threshold (double) Minimum amount in mol, default 1e-12.
     * @return (std::vector<std::string>) Names of present phases.
     *
     * @code
     * auto active = engine.presentPhases();
     * @endcode
     */
    auto presentPhases(double threshold = 1e-12) const -> std::vector<std::string>;

    /**
     * @brief Returns true if a phase is present.
     *
     * A phase is present when its amount is above 0 and the solver did not mark it as absent.
     * Both solvers decide by the same rule when a phase is absent. The Optima solver can keep an absent
     * phase at a very small floor amount; such a phase is not present.
     *
     * @param iphase (Index) Phase index.
     * @param relFloor (double) If above 0, a phase below this share of the total phase amount is also
     *        absent. Default 0 (off). This test can also hide real trace phases.
     * @return (bool) True if the phase is present.
     *
     * @code
     * bool calcite_present = engine.phasePresentRel(engine.indexPhase("Calcite"));
     * @endcode
     */
    auto phasePresentRel(Index iphase, double relFloor = 0.) const -> bool;

    /**
     * @brief Returns true if a phase identified by name is present under the rule of phasePresentRel().
     *
     * @param phase (std::string) Phase name.
     * @param relFloor (double) Optional share test, see phasePresentRel(). Default 0 (off).
     * @return (bool) True if the phase is present.
     */
    auto phasePresentRel(std::string phase, double relFloor = 0.) const -> bool;

    /**
     * @brief Returns the names of all phases that are present under the rule of phasePresentRel().
     *
     * @param relFloor (double) Optional share test, see phasePresentRel(). Default 0 (off).
     * @return (std::vector<std::string>) Names of present phases.
     *
     * @code
     * for (auto& name : engine.presentPhasesRel())
     *     std::cout << name << std::endl;
     * @endcode
     */
    auto presentPhasesRel(double relFloor = 0.) const -> std::vector<std::string>;

    // -----------------------------------------------------------------------
    // Reaction thermodynamics
    // -----------------------------------------------------------------------

    /**
     * @brief Returns the standard log₁₀ equilibrium constant for a reaction at current T and P.
     *
     * Computes log₁₀K = −ΔG°/(RT ln10) where ΔG° = Σ stoich_i · G°_i.
     * Stoichiometric coefficients are positive for products and negative for reactants,
     * ordered identically to the species vector (index 0 … numSpecies()-1).
     *
     * @param stoich (VectorConstRef) Stoichiometric coefficient vector (mol/mol).
     * @return (double) log₁₀K (dimensionless).
     *
     * @code
     * Eigen::VectorXd nu = Eigen::VectorXd::Zero(engine.numSpecies());
     * nu[engine.indexSpecies("Ca+2")] = 1;
     * nu[engine.indexSpecies("CO3-2")] = 1;
     * nu[engine.indexSpecies("Calcite")] = -1;
     * double logK = engine.logK(nu);
     * @endcode
     */
    auto logK(VectorConstRef stoich) const -> double;

    /**
     * @brief Returns the standard molar Gibbs energy change of a reaction at current T and P.
     *
     * Computes ΔG° = Σ stoich_i · G°_i (J/mol).
     *
     * @param stoich (VectorConstRef) Stoichiometric coefficient vector.
     * @return (double) ΔG° in J/mol.
     *
     * @code
     * double dG0 = engine.deltaG0Reaction(nu);
     * @endcode
     */
    auto deltaG0Reaction(VectorConstRef stoich) const -> double;

    /**
     * @brief Returns the standard molar enthalpy change of a reaction at current T and P.
     *
     * Computes ΔH° = Σ stoich_i · H°_i (J/mol).
     *
     * @param stoich (VectorConstRef) Stoichiometric coefficient vector.
     * @return (double) ΔH° in J/mol.
     *
     * @code
     * double dH0 = engine.deltaH0Reaction(nu);
     * @endcode
     */
    auto deltaH0Reaction(VectorConstRef stoich) const -> double;

  private:
    struct Impl;
    std::unique_ptr<Impl> pimpl;
  };

  /**
   * @brief Outputs the state of the ChemicalEngine.
   *
   * Overloaded stream operator for convenient printing of engine details.
   *
   * @param out Output stream.
   * @param engine ChemicalEngine instance.
   * @return (std::ostream&) Updated output stream.
   *
   * @code
   * // Example: Print the engine state.
   * std::cout << engine << std::endl;
   * @endcode
   */
  auto operator<<(std::ostream &out, const ChemicalEngine &engine) -> std::ostream &;

} // namespace xGEMS
