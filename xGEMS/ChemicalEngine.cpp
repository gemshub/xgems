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

#include "ChemicalEngine.hpp"
#include "Material.hpp"

// C++ includes
#include <atomic>
#include <fstream>
#include <cctype>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

// GEMS3K includes
// #define IPMGEMPLUGIN
// #define NODEARRAYLEVEL
#include <GEMS3K/node.h>
#include <GEMS3K/gems3k_impex.h>
#include <GEMS3K/jsonconfig.h>

#define NODE pimpl->node
#define CSD pimpl->node->pCSD()

namespace xGEMS
{
    namespace
    {
        /// Lower-cased copy, for case-insensitive mode names.
        auto lower( std::string s ) -> std::string
        {
            for( auto& c : s ) c = (char)std::tolower((unsigned char)c);
            return s;
        }

        /// True when a warm calculation must start from the amounts of a DBR that was read before.
        /// The request is used once: the flag is reset here.
        auto takeDbrStart( bool& flag, long int status ) -> bool
        {
            const bool warm = status == NEED_GEM_SIA || status == NEED_GEM_SOP || status == NEED_GEM_SHP;
            const bool start = flag && warm;
            flag = false;
            return start;
        }

        /// NodeStatusCH value for a solver mode. `warmstart` turns "aia" into "sia", "aop"
        /// into "sop" and "hop" into "shp".
        auto nodeStatusFor( const std::string& mode, bool warmstart ) -> long int
        {
            const auto m = lower( mode );
            if( m == "aia" ) return warmstart ? NEED_GEM_SIA : NEED_GEM_AIA;
            if( m == "sia" ) return NEED_GEM_SIA;
#ifdef USE_OPTIMA_SOLVER
            if( m == "aop" ) return warmstart ? NEED_GEM_SOP : NEED_GEM_AOP;
            if( m == "sop" ) return NEED_GEM_SOP;
            if( m == "hop" ) return warmstart ? NEED_GEM_SHP : NEED_GEM_HOP;
            if( m == "shp" ) return NEED_GEM_SHP;
#endif
            throw std::runtime_error(
                "xGEMS: unknown or unavailable solver mode '" + mode + "'. "
                "Expected one of: aia, sia, aop, sop, hop, shp"
#ifndef USE_OPTIMA_SOLVER
                " -- but this xGEMS was built against a GEMS3K WITHOUT Optima, "
                "so only 'aia' and 'sia' are available. Rebuild GEMS3K with "
                "-DUSE_OPTIMA_SOLVER=ON."
#endif
                );
        }
    } // namespace


    void update_loggers(bool use_cout, const std::string &logfile_name, size_t log_level)
    {
        gemsSettings().gems3k_update_loggers(use_cout, logfile_name, log_level);
    }

    namespace {
        // Shows the failure report of a calculation; the Python module replaces it with a warning
        std::function<void(const std::string&)>& failureNotifier()
        {
            static std::function<void(const std::string&)> notifier =
                [](const std::string& text) { std::cerr << text << std::endl; };
            return notifier;
        }

        void notifyFailure(const TNode& node)
        {
            const std::string& text = node.failureMessage();
            if (text.empty() || !failureNotifier())
                return;
            // GEMS3K shows at most report-max reports in a process, then this one notice
            if (text.find("failure reports were shown") != std::string::npos)
                failureNotifier()(text + " In xGEMS, set_failure_report(False) switches the reports off.");
            else
                failureNotifier()(text);
        }

        /// Gives a warning to its notifier once in the process: the flag is set before the call and cleared again
        /// if the notifier throws, so that the next call gives the warning again
        void notifyOnce(std::atomic<bool>& shown, const std::function<void(const std::string&)>& notifier, const std::string& text)
        {
            if (!notifier || shown.exchange(true))
                return;
            try
            {
                notifier(text);
            }
            catch (...)
            {
                shown = false;
                throw;
            }
        }
    } // namespace

    namespace {
        // Shows the warning for T and P outside the exported table, in addition to the log; the Python module sets it
        std::function<void(const std::string&)>& tableNotifier()
        {
            static std::function<void(const std::string&)> notifier;
            return notifier;
        }

        // False: no warning for T and P outside the exported table
        std::atomic<bool> tableWarningOn{true};

        // The warning was given to the notifier in this process
        std::atomic<bool> tableShown{false};
    } // namespace

    void set_table_warning(bool on)
    {
        tableWarningOn = on;
        if (on)
            tableShown = false;   // the next warning is shown again
    }

    void set_table_notifier(std::function<void(const std::string&)> notifier)
    {
        tableNotifier() = std::move(notifier);
    }

    namespace {
        // Shows the warning for elements below the Optima floor amount; the Python module sets it
        std::function<void(const std::string&)>& floorNotifier()
        {
            static std::function<void(const std::string&)> notifier;
            return notifier;
        }

        // False: no warning for elements below the Optima floor amount
        std::atomic<bool> floorWarningOn{true};

        // The warning was given to the notifier in this process
        std::atomic<bool> floorShown{false};
    } // namespace

    void set_floor_warning(bool on)
    {
        floorWarningOn = on;
        if (on)
            floorShown = false;   // the next warning is shown again
    }

    void set_floor_notifier(std::function<void(const std::string&)> notifier)
    {
        floorNotifier() = std::move(notifier);
    }

    void set_failure_report(bool on, long report_max, long dump_max, int report_bad)
    {
        gemsSettings();   // the settings file is read first, so that these values are kept
        GemsSettings::set_failure_report(on, report_max, dump_max, report_bad);
    }

    void set_failure_notifier(std::function<void(const std::string&)> notifier)
    {
        failureNotifier() = std::move(notifier);
    }

    /// A unique_ptr whose copy holds a copy of the object
    template<typename T>
    struct CopyablePtr : std::unique_ptr<T>
    {
        using std::unique_ptr<T>::unique_ptr;
        CopyablePtr() = default;
        CopyablePtr(CopyablePtr&&) = default;
        CopyablePtr& operator=(CopyablePtr&&) = default;
        CopyablePtr(const CopyablePtr& other)
            : std::unique_ptr<T>(other ? std::make_unique<T>(*other) : nullptr) {}
        CopyablePtr& operator=(const CopyablePtr& other)
        {
            this->reset(other ? new T(*other) : nullptr);
            return *this;
        }
    };

    /// A TNode that tells if its project has ThermoFun data, and if T and P are outside the exported table
    struct EngineNode : TNode
    {
        auto usesThermoFun() const -> bool
        {
#ifdef NO_THERMOFUN
            return false;
#else
            return thermo_engine != nullptr;
#endif
        }

        /// Writes one warning if ThermoFun must calculate the properties outside the exported table
        auto warnOutsideTable(double T, double P) -> void
        {
            if (!tableWarningOn || (loggedOutsideTable && (tableShown || !tableNotifier())) || !usesThermoFun() || check_TP(T, P))
                return;
            const auto* csd = pCSD();
            std::ostringstream text;
            text << "T = " << T << " K, P = " << P << " Pa is not in the exported table (T " << csd->TKval[0];
            if (csd->nTp > 1)
                text << " to " << csd->TKval[csd->nTp - 1];
            text << " K";
            // A table at the saturation pressure of water holds zeros in place of the pressures
            if (csd->Pval[0] > 1.0)
            {
                text << ", P " << csd->Pval[0];
                if (csd->nPp > 1)
                    text << " to " << csd->Pval[csd->nPp - 1];
                text << " Pa";
            }
            text << "). ThermoFun calculates the properties from the models. "
                    "Check that the models are valid at this T and P.";
            // The notifier can throw: then nothing is calculated, and the next call gives the warning again
            notifyOnce(tableShown, tableNotifier(), text.str() + " This warning is shown once. Later warnings of this kind go only "
                       "to the log. set_table_warning(False) switches it off.");
            // If the log level hides the warning, it stays available for a later call
            const auto logger = gems3k_logger("tnode");
            if (!loggedOutsideTable && logger->should_log(spdlog::level::warn))
            {
                logger->warn("{}", text.str());
                loggedOutsideTable = true;
            }
        }

        /// Shows one warning if elements have less material than the Optima floor amount allows (GEMS3K writes it to the log)
        auto warnSubFloor() -> void
        {
            if (!floorWarningOn || floorShown || !floorNotifier())
                return;
            const std::string& note = subFloorNote();
            // a failure report already holds the note
            if (note.empty() || failureMessage().find(note) != std::string::npos)
                return;
            // The notifier can throw: then the next call gives the warning again
            notifyOnce(floorShown, floorNotifier(), note + " This warning is shown once. Later warnings of this kind go only "
                       "to the log. set_floor_warning(False) switches it off.");
        }

        /// The warning was written to the log for this project
        bool loggedOutsideTable = false;
    };

    struct ChemicalEngine::Impl
    {
        /// The next warm calculation starts from the species amounts of the DBR read last
        bool start_from_dbr = false;

        /// The TNode instance from ChemicalEngine
        CopyablePtr<EngineNode> node;

        /// The options for ChemicalEngine
        ChemicalEngineOptions options;

        /// Molar masses of elements
        Vector elemMolMasses;

        /// Molar masses of species
        Vector molMasses;

        /// The formula matrix of the species
        Matrix formula_matrix;

        /// Last solver mode that was accepted (restored when assigned options are rejected)
        std::string valid_mode = "aia";

        /// The elapsed time of the equilibrate method (in units of s)
        double elapsed_time = 0;

        /// Mole fractions of species in their respective phases
        Vector molFractions;

        /// Mole fractions of species in their respective phases
        Vector molalities;

        /// Activity coefficients of the species (in natural log scale)
        Vector ln_activity_coefficients;

        /// Activities of the species (in natural log scale)
        Vector ln_activities;

        /// Concentrations of the species (in natural log scale)
        Vector ln_concentrations;

        /// Chemical potentials of the species (in J/mol)
        Vector chemPotentials;

        /// Standard thermodynamic properties of species at T,P of the node
        // Vector stMolarGibbsEnergies;            // in J/mol
        // Vector stMolarEnthalpies;               // in J/mol
        // Vector stMolarEntropies;                // in J/K/mol
        // Vector stMolarHeatCapacitiesConstP;     // in J/K/mol
        // Vector stMolarVolumes;                  // in m3/mol

        /// molar properties of the phases .
        // Vector phMolarVolumes;             // (in units of m3/mol)
        // Vector phMolarGibbsEnergies;       // (in units of J/mol)
        // Vector phMolarEnthalpies;          // (in units of J/mol)
        // Vector phMolarEntropies;             // J/K/mol
        Vector phMolarHeatCapacitiesConstP; // J/K/mol

        /// Densities of the phases (in units of kg/m3).
        Vector phDensities;

        /// Volumes of the phases (in units of m3).
        Vector phVolumes;

        /// Enthalpies of the phases (in units of J).
        Vector phEnthalpies;

        /// Entropies of the phases (in units of J/K).
        Vector phEntropies;

        /// Entropies of the phases (in units of J/K).
        Vector phHeatCapacitiesConstP;

        /// Mole amounts of the phases (in units of mol).
        Vector phAmounts;

        /// Masses of the phases (in units of kg).
        Vector phMasses;

        /// Saturation (stability) indexes of phases (in log10 scale).
        Vector phSatIndices;

        /// Json string with I/O node (DBR) object in JSON format
        std::string dbr_json;

        /// Write IPM, DCH and DBR files (in binary, txt or json mode)
        GEMS3KGenerator::IOModes io_mode = GEMS3KGenerator::f_key_value;

        /// Construct a default Impl instance
        Impl()
        {
        }
    };

    ChemicalEngine::ChemicalEngine()
        : pimpl(new Impl())
    {
    }

    ChemicalEngine::ChemicalEngine(std::string filename)
        : pimpl(new Impl())
    {
        initialize(filename);
    }

    ChemicalEngine::ChemicalEngine(const ChemicalEngine& other)
        : pimpl(new Impl(*other.pimpl))
    {
    }

    ChemicalEngine::~ChemicalEngine()
    {
    }

    auto ChemicalEngine::reallocateEngineArrays() -> void
    {
        // Assemble the formula matrix of the species
        const Index E = numElements();
        const Index N = numSpecies();
        const Index P = numPhases();
        pimpl->formula_matrix = Matrix::Zero(E, N);
        for (Index i = 0; i < N; ++i)
            for (Index j = 0; j < E; ++j)
                pimpl->formula_matrix(j, i) = pimpl->node->DCaJI(i, j);

        // Allocate memory for vector members
        pimpl->elemMolMasses.resize(E);
        pimpl->molMasses.resize(N);
        pimpl->ln_activity_coefficients.resize(N);
        pimpl->ln_activities.resize(N);
        pimpl->ln_concentrations.resize(N);
        pimpl->chemPotentials.resize(N);
        pimpl->molFractions.resize(N);
        pimpl->molalities.resize(N);
        // pimpl->phMolarVolumes.resize(P);
        // pimpl->phMolarEnthalpies.resize(P);
        // pimpl->phMolarEntropies.resize(P);
        pimpl->phMolarHeatCapacitiesConstP.resize(P);
        pimpl->phDensities.resize(P);
        pimpl->phVolumes.resize(P);
        pimpl->phEnthalpies.resize(P);
        pimpl->phEntropies.resize(P);
        pimpl->phHeatCapacitiesConstP.resize(P);
        pimpl->phAmounts.resize(P);
        pimpl->phMasses.resize(P);
        pimpl->phSatIndices.resize(P);
        // pimpl->stMolarGibbsEnergies.resize(N);            // in J/mol
        // pimpl->stMolarEnthalpies.resize(N);               // in J/mol
        // pimpl->stMolarEntropies.resize(N);                // in J/K/mol
        // pimpl->stMolarHeatCapacitiesConstP.resize(N);     // in J/K/mol
        // pimpl->stMolarVolumes.resize(N);                  // in m3/mol
    }

    auto ChemicalEngine::initialize(std::string filename) -> void
    {
        // Initialize the GEMS input files mode
        GEMS3KGenerator generator_data(filename.c_str());
        pimpl->io_mode = generator_data.files_mode();

        // Allocate memory for the GEMS `node` member
        pimpl->node.reset(new EngineNode());

        // Initialize the GEMS `node` member
        long int res = pimpl->node->GEM_init(filename.c_str());

        // Check if there was a system error during node initialization
        if (res == -1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not initialize the ChemicalEngine object.\n"
                                     "There was a problem during memory allocation.");

        // Check if there was a file read error during node initialization
        if (res == 1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not initialize the ChemicalEngine object.\n"
                                     "Make sure the provided file exists relative to the working directory.");

        reallocateEngineArrays();
    }

    auto ChemicalEngine::initializeFromJsonStrings(std::string dch_json, std::string ipm_json, std::string dbr_json) -> void
    {
        // pimpl->io_mode = "json";
        // Allocate memory for the GEMS `node` member
        pimpl->node.reset(new EngineNode());

        // Initialize the GEMS `node` member
        long int res = pimpl->node->GEM_init(dch_json, ipm_json, dbr_json);

        // Check if there was a system error during node initialization
        if (res == -1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not initialize the ChemicalEngine object from JSON strings. \n"
                                     " There was a problem during memory allocation.");

        // Check if there was a JSON parsing error during node initialization
        if (res == 1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not initialize the ChemicalEngine object from JSON strings.\n"
                                     "Make sure that these JSON strings are not empty and are in correct format.");

        reallocateEngineArrays();
    }

    auto ChemicalEngine::readDbrFromFile(std::string filename) -> void
    {
        // Reads another dbr file with input system composition
        long int res = pimpl->node->GEM_read_dbr(filename.c_str(), pimpl->io_mode);

        // Check if there was a system error during node initialization
        if (res == -1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not find the provided dbr file.\n"
                                     "There was a problem during memory allocation.");

        // Check if there was a file read error during node initialization
        if (res >= 1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not find the provided dbr file.\n"
                                     "Make sure the provided file path exists relative to the working directory.");
    }

    auto ChemicalEngine::readDbrFromJsonString(std::string dbr_json) -> void
    {
        // Reads another dbr file with input system composition
        long int res = pimpl->node->GEM_read_dbr(dbr_json, true);
        // res = 1;    // Temporary plug

        // Check if there was a system error during node initialization
        if (res == -1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not process the provided DBR JSON string.\n"
                                     "There was a problem during memory allocation.");

        // Check if there was a JSON string read error during node initialization
        if (res >= 1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not process the provided DBR JSON string.\n"
                                     "Make sure that this JSON string is not empty and is in correct format and parameter position.");
    }

    auto ChemicalEngine::writeDbrToFile(std::string filename) -> void
    {
        // GEMS3K does not report a file that it cannot open, so this is checked here
        if (!std::ofstream(filename, std::ios::app))
            throw std::runtime_error("Could not open the DBR file for writing: " + filename);
        // Write current node into a dbr file into path filename
        pimpl->node->GEM_write_dbr(filename.c_str(), pimpl->io_mode);
    }

    auto ChemicalEngine::writeDbrToJsonString() -> const std::string
    {
        // Writes another node dbr with input system composition into json string dbr_json
        std::string dbr_json = "";
        long int res = pimpl->node->GEM_write_dbr(dbr_json);

        // Check if there was a json write error
        if (res == -1)
            throw std::runtime_error("\n*** ERROR ***\n"
                                     "Could not process the provided DBR into JSON string.\n"
                                     "Check the code.");

        return dbr_json;
    }

    namespace {
    // Puts an input into the node and gives the node its own input back at the end, also after an error
    struct NodeInput
    {
        TNode& node;
        const double T, P;
        std::vector<double> b;

        NodeInput(TNode& n, double Tnew, double Pnew, VectorConstRef bnew)
        : node(n), T(n.cTK()), P(n.cP()), b(n.pCNode()->bIC, n.pCNode()->bIC + n.pCSD()->nIC)
        {
            node.Set_TK(Tnew);
            node.Set_P(Pnew);
            for (std::size_t i = 0; i < b.size(); ++i)
                node.Set_bIC(i, bnew[i]);
        }
        ~NodeInput()
        {
            node.Set_TK(T);
            node.Set_P(P);
            for (std::size_t i = 0; i < b.size(); ++i)
                node.Set_bIC(i, b[i]);
        }
        NodeInput(const NodeInput&) = delete;
        NodeInput& operator=(const NodeInput&) = delete;
    };
    }

    auto ChemicalEngine::writeInputDbrToFile(double T, double P, VectorConstRef b, std::string filename) -> void
    {
        NodeInput input(*pimpl->node, T, P, b);
        writeDbrToFile(filename);
    }

    auto ChemicalEngine::writeInputDbrToJsonString(double T, double P, VectorConstRef b) -> const std::string
    {
        NodeInput input(*pimpl->node, T, P, b);
        return writeDbrToJsonString();
    }

    auto ChemicalEngine::startFromDbrJsonString(std::string dbr_json) -> void
    {
        readDbrFromJsonString(dbr_json);
        pimpl->start_from_dbr = true;
    }

    auto ChemicalEngine::numElements() const -> Index
    {
        return pimpl->node->pCSD()->nIC;
    }

    auto ChemicalEngine::numSpecies() const -> Index
    {
        return pimpl->node->pCSD()->nDC;
    }

    auto ChemicalEngine::numPhases() const -> Index
    {
        return pimpl->node->pCSD()->nPH;
    }

    auto ChemicalEngine::numSpeciesInPhase_i(Index iphase) const -> Index
    {
        return pimpl->node->pCSD()->nDCinPH[iphase];
    }

    auto ChemicalEngine::numSpeciesInPhase(Index iphase) const -> Index
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return pimpl->node->pCSD()->nDCinPH[iphase];
        }
        return 0;
    }

    auto ChemicalEngine::numSpeciesInPhase(std::string phase) const -> Index
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return pimpl->node->pCSD()->nDCinPH[iphase];
        }
        return 0;
    }

    auto ChemicalEngine::elementName_i(Index ielement) const -> std::string
    {
        return pimpl->node->pCSD()->ICNL[ielement];
    }

    auto ChemicalEngine::elementName(Index ielement) const -> std::string
    {
        if(pimpl->node->check_IC_xCH(ielement)) {
            return pimpl->node->pCSD()->ICNL[ielement];
        }
        return {};
    }

    auto ChemicalEngine::speciesName_i(Index ispecies) const -> std::string
    {
        return pimpl->node->pCSD()->DCNL[ispecies];
    }

    auto ChemicalEngine::speciesName(Index ispecies) const -> std::string
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return pimpl->node->pCSD()->DCNL[ispecies];
        }
        return {};
    }

    auto ChemicalEngine::speciesCharge_i(Index ispecies) const -> double
    {
        MatrixConstRef W = formulaMatrix();
        auto chargeRow = numElements();
        return W(chargeRow - 1, ispecies);
    }

    auto ChemicalEngine::speciesCharge(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return speciesCharge_i(ispecies);
        }
        return 0;
    }

    auto ChemicalEngine::speciesCharge(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return speciesCharge_i(ispecies);
        }
        return 0;
    }

    auto ChemicalEngine::phaseName_i(Index iphase) const -> std::string
    {
        return pimpl->node->pCSD()->PHNL[iphase];
    }

    auto ChemicalEngine::phaseName(Index iphase) const -> std::string
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return pimpl->node->pCSD()->PHNL[iphase];
        }
        return {};
    }

    auto ChemicalEngine::setSpeciesUpperLimit_i(Index ispecies, double amount) -> void
    {
        double bound = (amount < 0.0 ? 1e6 : amount);
        pimpl->node->pCNode()->dul[ispecies] = bound;
    }

    auto ChemicalEngine::setSpeciesLowerLimit_i(Index ispecies, double amount) -> void
    {
        double bound = (amount < 0.0 ? 0.0 : amount);
        pimpl->node->pCNode()->dll[ispecies] = bound;
    }

    // These methods may be ambiguous, as in GEMS3K, species with the same name
    //   may occur in more than one condensed phase!
    // An overload including phase name or index is needed!
    //
    auto ChemicalEngine::setSpeciesUpperLimit(std::string name, double amount, std::optional<std::string> phase) -> void
    {
        auto ispecies = indexSpecies(name, phase);
        if(ispecies<numSpecies()) {
            setSpeciesUpperLimit_i(ispecies, amount);
        }
    }

    auto ChemicalEngine::setSpeciesLowerLimit(std::string name, double amount, std::optional<std::string> phase) -> void
    {
        auto ispecies = indexSpecies(name, phase);
        if(ispecies<numSpecies()) {
            setSpeciesLowerLimit_i(ispecies, amount);
        }
    }

    // Overload!
    auto ChemicalEngine::setSpeciesUpperLimit(Index ispecies, double amount) -> void
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            setSpeciesUpperLimit_i(ispecies, amount);
        }
    }

    // Overload!
    auto ChemicalEngine::setSpeciesLowerLimit(Index ispecies, double amount) -> void
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            setSpeciesLowerLimit_i(ispecies, amount);
        }
    }

    auto ChemicalEngine::setSpeciesUpperLimits(VectorConstRef n) -> void
    {
        // Updates all the specied upper limits
        for (Index jj = 0; jj < numSpecies(); jj++)
            pimpl->node->Set_dul(jj, n[jj]);
    }
    auto ChemicalEngine::setSpeciesLowerLimits(VectorConstRef n) -> void
    {
        // Updates all the specied lower limits
        for (Index jj = 0; jj < numSpecies(); jj++)
            pimpl->node->Set_dll(jj, n[jj]);
    }

    auto ChemicalEngine::setStandardMolarGibbsEnergy_i(Index ispecies, double value) -> void
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        pimpl->node->Set_DC_G0(idc, P, TK, value);
    }

    auto ChemicalEngine::setStandardMolarGibbsEnergy(Index ispecies, double value) -> void
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            setStandardMolarGibbsEnergy_i(ispecies, value);
        }
    }

    auto ChemicalEngine::setStandardMolarGibbsEnergy(std::string name, double value, std::optional<std::string> phase) -> void
    {
        auto ispecies = indexSpecies(name, phase);
        if(ispecies<numSpecies()) {
            setStandardMolarGibbsEnergy_i(ispecies, value);
        }
    }

    auto ChemicalEngine::indexElement(std::string element) const -> Index
    {
        auto ielement = pimpl->node->IC_name_to_xCH(element);
        return (ielement>=0 ? ielement : numElements()); // in case that element name was not found
    }

    auto ChemicalEngine::indexSpecies(std::string species, std::optional<std::string> phase) const -> Index
    {
        int ispecies = -1;
        if(phase.has_value()) {
            auto species_map = pimpl->node->DC_name_to_xCH_map(species);
            if(species_map.find(phase.value()) != species_map.end()) {
                return  species_map[phase.value()];
            }
        }
        else {
            ispecies =  pimpl->node->DC_name_to_xCH(species);
        }
        return (ispecies>=0 ? ispecies : numSpecies()); // in case that element name was not found
    }

    std::map<std::string, long> ChemicalEngine::indexSpeciesMap(std::string species) const
    {
        return pimpl->node->DC_name_to_xCH_map(species);
    }

    auto ChemicalEngine::indexSpeciesAll(std::string species) const -> VectorXi
    {
        std::vector<Index> occur;
        occur.resize(0);
        const Index size = numSpecies();
        for (Index i = 0; i < size; ++i)
            if (speciesName_i(i) == species)
                occur.push_back(i);
        Index n_species_found = occur.size();
        VectorXi result;
        result.resize(0);
        if (n_species_found > 0)
        {
            result.resize(n_species_found);
            for (Index is = 0; is < n_species_found; is++)
                result(is) = occur.at(is);
        }
        return result;
    }

    // Index of phase searched by name
    auto ChemicalEngine::indexPhase(std::string phase) const -> Index
    {
        auto iphase = pimpl->node->Ph_name_to_xCH(phase);
        return (iphase>=0 ? iphase : numPhases()); // in case that element name was not found
    }

    auto ChemicalEngine::indexPhaseAll(std::string phase) const -> VectorXi
    {
        std::vector<Index> occur;
        occur.resize(0);
        const Index size = numPhases();
        for (Index i = 0; i < size; ++i)
            if (phaseName_i(i) == phase)
                occur.push_back(i);
        Index n_phases_found = occur.size();
        VectorXi result;
        result.resize(0);
        if (n_phases_found > 0)
        {
            result.resize(n_phases_found);
            for (Index is = 0; is < n_phases_found; is++)
                result(is) = occur.at(is);
        }
        return result;
    }

    auto ChemicalEngine::indexPhaseWithSpecies(Index ispecies) const -> Index
    {
        const Index size = numPhases();
        Index counter = 0;
        for (Index i = 0; i < size; ++i)
        {
            counter += numSpeciesInPhase_i(i);
            if (counter > ispecies)
                return i;
        }
        return size; // in case that species name was not found
    }

    auto ChemicalEngine::indexFirstSpeciesInPhase_i(Index iphase) const -> Index
    {
        Index counter = 0;
        for (Index i = 0; i < iphase; ++i)
            counter += numSpeciesInPhase_i(i);
        return counter;
    }

    auto ChemicalEngine::indexFirstSpeciesInPhase(Index iphase) const -> Index
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return indexFirstSpeciesInPhase_i(iphase);
        }
        return numSpecies();
    }

    auto ChemicalEngine::indexFirstSpeciesInPhase(std::string phase) const -> Index
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return indexFirstSpeciesInPhase_i(iphase);
        }
        return numSpecies();
    }

    auto ChemicalEngine::elementMolarMasses() const -> VectorConstRef
    {
        for (Index i = 0; i < numElements(); ++i)
            pimpl->elemMolMasses[i] = pimpl->node->pCSD()->ICmm[i];
        return pimpl->elemMolMasses;
    }

    auto ChemicalEngine::speciesMolarMasses() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->molMasses[i] = pimpl->node->pCSD()->DCmm[i];
        return pimpl->molMasses;
    }

    auto ChemicalEngine::formulaMatrix() const -> MatrixConstRef
    {
        return pimpl->formula_matrix;
    }

    auto ChemicalEngine::options() const -> const ChemicalEngineOptions&
    {
        return pimpl->options;
    }

    auto ChemicalEngine::setOptions(const ChemicalEngineOptions &options) -> void
    {
        // reject an unknown or unavailable solver mode up front
        try
        {
            nodeStatusFor( options.solver_mode, options.warmstart );
        }
        catch( ... )
        {
            // `options` may be the engine's own options (Python hands out a live reference), so
            // put the last accepted mode back and the engine stays usable
            pimpl->options.solver_mode = pimpl->valid_mode;
            throw;
        }
        pimpl->options = options;
        pimpl->options.solver_mode = lower( options.solver_mode );
        pimpl->valid_mode = pimpl->options.solver_mode;
    }

    auto ChemicalEngine::setWarmStart() -> void
    {
        pimpl->options.warmstart = true;
    }

    auto ChemicalEngine::setColdStart() -> void
    {
        pimpl->options.warmstart = false;
        // a cold start also makes an explicit warm mode cold
        const auto m = lower( pimpl->options.solver_mode );
        if( m == "sia" ) pimpl->options.solver_mode = "aia";
        if( m == "sop" ) pimpl->options.solver_mode = "aop";
        if( m == "shp" ) pimpl->options.solver_mode = "hop";
    }

    auto ChemicalEngine::setPT(double P, double T) const -> bool
    {
        // The exported table limits T and P. ThermoFun calculates the properties at any T and P, so it only gives a warning.
        if (!pimpl->node->usesThermoFun() && pimpl->node->check_TP(T, P) == false)
            return false;
        pimpl->node->warnOutsideTable(T, P);
        // Set temperature and pressure
        pimpl->node->Set_TK(T);
        pimpl->node->Set_P(P);
        return true;
    }

    auto ChemicalEngine::setInput(double T, double P, VectorConstRef b) -> void
    {
        pimpl->node->Set_TK(T);
        pimpl->node->Set_P(P);
        setB(b);
    }

    auto ChemicalEngine::setB(VectorConstRef b) -> void
    {
        // Set the mole amounts of elements
        for (Index i = 0; i < numElements(); ++i)
            pimpl->node->Set_bIC(i, b[i]);
    }

    auto ChemicalEngine::reequilibrate(bool warmstart) -> int
    {
        pimpl->options.warmstart = warmstart;
        pimpl->node->warnOutsideTable(pimpl->node->cTK(), pimpl->node->cP());
        // Begin timing
        auto begin = std::chrono::high_resolution_clock::now();
        // Solve the equilibrium problem with gems
        pimpl->node->pCNode()->NodeStatusCH =
            nodeStatusFor( pimpl->options.solver_mode, pimpl->options.warmstart );
        auto valueOutputGem = pimpl->node->GEM_run( takeDbrStart( pimpl->start_from_dbr, pimpl->node->pCNode()->NodeStatusCH ) );
        // Finish timing
        auto end = std::chrono::high_resolution_clock::now();
        // Set the elapsed time member
        pimpl->elapsed_time = std::chrono::duration<double>(end - begin).count();
        // The last steps, because the notifiers can throw
        pimpl->node->warnSubFloor();
        notifyFailure(*pimpl->node);
        return valueOutputGem;
    }

    auto ChemicalEngine::reequilibrate() -> int
    {
        return reequilibrate(pimpl->options.warmstart);
    }

    auto ChemicalEngine::equilibrate(double T, double P, VectorConstRef b) -> int
    {
        pimpl->node->warnOutsideTable(T, P);
        // Begin timing
        auto begin = std::chrono::high_resolution_clock::now();

        // Set temperature and pressure
        pimpl->node->Set_TK(T);
        pimpl->node->Set_P(P);

        // Set the mole amounts of the elements
        for (Index i = 0; i < numElements(); ++i)
            pimpl->node->Set_bIC(i, b[i]);

        // Solve the equilibrium problem with gems
        pimpl->node->pCNode()->NodeStatusCH =
            nodeStatusFor( pimpl->options.solver_mode, pimpl->options.warmstart );
        auto valueOutputGem = pimpl->node->GEM_run( takeDbrStart( pimpl->start_from_dbr, pimpl->node->pCNode()->NodeStatusCH ) );

        // Finish timing
        auto end = std::chrono::high_resolution_clock::now();

        // Set the elapsed time member
        pimpl->elapsed_time = std::chrono::duration<double>(end - begin).count();
        // The last steps, because the notifiers can throw
        pimpl->node->warnSubFloor();
        notifyFailure(*pimpl->node);
        return valueOutputGem;
    }

    auto ChemicalEngine::setSolverMode(const std::string& mode) -> void
    {
        nodeStatusFor( mode, pimpl->options.warmstart );
        pimpl->options.solver_mode = lower( mode );
        pimpl->valid_mode = pimpl->options.solver_mode;
    }

    auto ChemicalEngine::solverMode() const -> std::string
    {
        const auto m = lower( pimpl->options.solver_mode );
        // the mode actually run: the warm start flag turns a cold mode into its warm one
        const bool warm = pimpl->options.warmstart;
        if( m == "aia" || m == "sia" )
            return ( m == "sia" || warm ) ? "sia" : "aia";
        if( m == "hop" || m == "shp" )
            return ( m == "shp" || warm ) ? "shp" : "hop";
        return ( m == "sop" || warm ) ? "sop" : "aop";
    }

    auto ChemicalEngine::builtWithThermoFun() -> bool
    {
#ifdef NO_THERMOFUN
        return false;
#else
        return true;
#endif
    }

    auto ChemicalEngine::builtWithOptima() -> bool
    {
#ifdef USE_OPTIMA_SOLVER
        return true;
#else
        return false;
#endif
    }

#ifdef USE_OPTIMA_SOLVER
    auto ChemicalEngine::setpHTarget(double pH_target, double tolerance) -> void
    {
        pimpl->node->Set_pH_target(pH_target, tolerance);
    }

    auto ChemicalEngine::setEhTarget(double Eh_target, double tolerance) -> void
    {
        pimpl->node->Set_Eh_target(Eh_target, tolerance);
    }

    auto ChemicalEngine::clearControlConditions() -> void
    {
        pimpl->node->Clear_ControlConditions();
    }

    auto ChemicalEngine::controlConditionTitrant(const std::string& name) const -> double
    {
        return pimpl->node->Get_ControlCondition_titrant(name);
    }
#else
    auto ChemicalEngine::setpHTarget(double, double) -> void
    {
        throw std::runtime_error("xGEMS: setpHTarget() needs a GEMS3K built with "
                                 "-DUSE_OPTIMA_SOLVER=ON");
    }
    auto ChemicalEngine::setEhTarget(double, double) -> void
    {
        throw std::runtime_error("xGEMS: setEhTarget() needs a GEMS3K built with "
                                 "-DUSE_OPTIMA_SOLVER=ON");
    }
    auto ChemicalEngine::clearControlConditions() -> void {}
    auto ChemicalEngine::controlConditionTitrant(const std::string&) const -> double
    {
        return 0.;
    }
#endif

    auto ChemicalEngine::traceRegimes(const std::vector<double>& factors, double traceRel, double tol,
                                      const std::vector<std::string>& ofInterest) -> std::vector<TraceRegime>
    {
        // cold re-solves: "sia" runs AIA, "sop" runs AOP and "shp" runs HOP
        long int mode = nodeStatusFor( pimpl->options.solver_mode, false );
        if( mode == NEED_GEM_SIA )
            mode = NEED_GEM_AIA;
#ifdef USE_OPTIMA_SOLVER
        if( mode == NEED_GEM_SOP )
            mode = NEED_GEM_AOP;
        if( mode == NEED_GEM_SHP )
            mode = NEED_GEM_HOP;
#endif
        std::vector<TraceRegime> out;
        for( const auto& r : pimpl->node->GEM_trace_regimes( factors, traceRel, tol, mode, ofInterest ) )
        {
            TraceRegime t;
            t.element = r.xIC;
            t.name = r.name;
            t.amount = r.amount;
            t.verdict = r.verdict;
            t.maxFractionChange = r.maxFractionChange;
            t.phases = r.phases;
            t.boundaryPhases = r.boundaryPhases;
            out.push_back( std::move( t ) );
        }
        return out;
    }

    auto ChemicalEngine::equilibrate(double T, double P, const Material& material) -> int
    {
        return equilibrate(T, P, material.b());
    }

    auto ChemicalEngine::setSpeciesAmounts(VectorConstRef n) -> void
    {

        MatrixConstRef W = formulaMatrix();
        // Updates all the species amount
        long int jj;
        for (jj = 0; jj < numSpecies(); jj++)
            pimpl->node->pCNode()->xDC[jj] = n[jj];
        // Correction of the bIC vector
        long int ii;

        for (ii = 0; ii < numElements(); ii++)
            pimpl->node->pCNode()->bIC[ii] = 0.0;
        for (jj = 0; jj < numSpecies(); jj++)
            for (ii = 0; ii < numElements(); ii++)
                pimpl->node->pCNode()->bIC[ii] += speciesAmounts()[jj] * W(ii, jj);
    }

    // Set the species of name (string) with the new amount
    // Caution: this may be ambiguous as in GEMS3K, species with the same name
    //   may occur in more than one condensed phase!
    // An overload including phase name is needed!
    auto ChemicalEngine::setSpeciesAmount(std::string name, double amount, std::optional<std::string> phase) -> void
    {
        auto ispecies = indexSpecies(name, phase);
        if(ispecies<numSpecies()) {
            setSpeciesAmount_i(ispecies, amount);
        }
    }

    auto ChemicalEngine::setSpeciesAmount(Index ispecies, double amount) -> void
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            setSpeciesAmount_i(ispecies, amount);
        }
    }

    auto ChemicalEngine::setSpeciesAmount_i(Index ispecies, double amount) -> void
    {
        MatrixConstRef W = formulaMatrix();
        // Updates the species amount
        pimpl->node->pCNode()->xDC[ispecies] = amount;
        // Correction of the bIC vector
        long int ii;
        long int jj;
        for (ii = 0; ii < numElements(); ii++)
            pimpl->node->pCNode()->bIC[ii] = 0.0;
        for (jj = 0; jj < numSpecies(); jj++)
            for (ii = 0; ii < numElements(); ii++)
                pimpl->node->pCNode()->bIC[ii] += speciesAmounts()[jj] * W(ii, jj);
    }


    auto ChemicalEngine::converged() const -> bool
    {
        const auto status = pimpl->node->pCNode()->NodeStatusCH;
        // a good result in any solver mode
        return status == OK_GEM_AIA || status == OK_GEM_SIA
            || status == OK_GEM_AOP || status == OK_GEM_SOP || status == OK_GEM_ROP
            || status == OK_GEM_HOP || status == OK_GEM_SHP;
    }

    auto ChemicalEngine::numIterations() const -> Index
    {
        return pimpl->node->pCNode()->IterDone;
    }

    auto ChemicalEngine::rescueStep() const -> Index
    {
        return pimpl->node->GEM_rescue_step();
    }

    auto ChemicalEngine::elapsedTime() const -> double
    {
        return pimpl->elapsed_time;
    }

    auto ChemicalEngine::lastError() const -> std::string
    {
        return pimpl->node->ipmLogError();
    }

    auto ChemicalEngine::failureReport() const -> std::string
    {
        return pimpl->node->lastFailureReport();
    }

    auto ChemicalEngine::temperature() const -> double
    {
        return pimpl->node->Get_TK();
    }

    auto ChemicalEngine::pressure() const -> double
    {
        return pimpl->node->Get_P();
    }

    auto ChemicalEngine::elementAmounts() const -> VectorConstRef
    {
        return Vector::Map(pimpl->node->pCNode()->bIC, numElements());
    }

    auto ChemicalEngine::elementAmountsInPhase_i(Index iphase) const -> Vector
    {
        MatrixConstRef W = formulaMatrix();
        VectorConstRef n = speciesAmounts();
        const Index first = indexFirstSpeciesInPhase_i(iphase);
        const Index size = numSpeciesInPhase_i(iphase);
        MatrixConstRef Wp = W.middleCols(first, size);
        VectorConstRef np = n.segment(first, size);
        Vector res = Wp * np;
        return res;
    }

    auto ChemicalEngine::elementAmountsInPhase(Index iphase) const -> Vector
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return elementAmountsInPhase_i(iphase);
        }
        return {};
    }

    auto ChemicalEngine::elementAmountsInPhase(std::string phase) const -> Vector
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return elementAmountsInPhase_i(iphase);
        }
        return {};
    }

    auto ChemicalEngine::elementAmountsInSpecies(VectorXiConstRef ispecies) const -> Vector
    {
        MatrixConstRef W = formulaMatrix();
        VectorConstRef n = speciesAmounts();
        MatrixConstRef Wp = W(all, ispecies);
        VectorConstRef np = n(ispecies);
        Vector res = Wp * np;
        return res;
    }

    auto ChemicalEngine::massBalanceErrors() const -> Vector
    {
        return formulaMatrix() * speciesAmounts() - elementAmounts();
    }

    auto ChemicalEngine::massBalanceRelativeErrors() const -> Vector
    {
        VectorConstRef b = elementAmounts();
        Vector errors = massBalanceErrors();
        for (Index i = 0; i < numElements(); ++i)
            errors[i] = (std::abs(b[i]) > 0.0) ? errors[i] / b[i] : 0.0;
        return errors;
    }

    auto ChemicalEngine::speciesAmount_i(Index ispecies) const -> double
    {
        return pimpl->node->pCNode()->xDC[ispecies];
    }

    auto ChemicalEngine::speciesAmount(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return pimpl->node->pCNode()->xDC[ispecies];
        }
        return 0.;
    }

    auto ChemicalEngine::speciesAmount(std::string name, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(name, phase);
        if(ispecies<numSpecies()) {
            return pimpl->node->pCNode()->xDC[ispecies];
        }
        return 0.;
    }

    auto ChemicalEngine::speciesAmounts() const -> VectorConstRef
    {
        return Vector::Map(pimpl->node->pCNode()->xDC, numSpecies());
    }

    auto ChemicalEngine::speciesUpperLimits() const -> VectorConstRef
    {
        return Vector::Map(pimpl->node->pCNode()->dul, numSpecies());
    }
    auto ChemicalEngine::speciesLowerLimits() const -> VectorConstRef
    {
        return Vector::Map(pimpl->node->pCNode()->dll, numSpecies());
    }

    // Aquatic systems only (assuming aqueous phase is the first one and H2O-solvent
    // is the last species in it)
    auto ChemicalEngine::speciesMolalities() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->molalities[i] = pimpl->node->Get_cDC(i);
        if (numSpecies() > numSpeciesInPhase_i(0))
        {
            Vector amountSp = Vector::Map(pimpl->node->pCNode()->xDC, numSpecies());
            Index H2Oindex = numSpeciesInPhase_i(0) - 1;
            double H2Omass = pimpl->node->Get_nDC(H2Oindex) * pimpl->node->DCmm(H2Oindex); // in kg
            if (H2Omass != 0.0)
                for (Index i = H2Oindex + 1; i < numSpecies(); ++i)
                    pimpl->molalities[i] = speciesAmounts()(i) / H2Omass;
        }
        return pimpl->molalities;
    }

    auto ChemicalEngine::moleFractions() const -> VectorConstRef
    {
        Vector amountSp = Vector::Map(pimpl->node->pCNode()->xDC, numSpecies());
        Index counter = 0;
        for (Index k = 0; k < numPhases(); ++k)
        {
            Index numSpInPh = numSpeciesInPhase_i(k);
            double amountPh = phaseAmounts()(k);
            if (numSpInPh == 1)
            {
                if (amountPh > 0.0)
                    pimpl->molFractions(counter) = 1.0;
                else
                    pimpl->molFractions(counter) = 0.0;
                counter++;
                continue;
            }
            for (Index i = 0; i < numSpInPh; ++i)
            {
                if (amountPh != 0.0)
                    pimpl->molFractions(counter) = amountSp(counter) / amountPh;
                else
                    pimpl->molFractions(counter) = 0.0;
                counter++;
            }
        }
        return pimpl->molFractions;
    }

    auto ChemicalEngine::lnActivityCoefficients() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->ln_activity_coefficients[i] = std::log(pimpl->node->Get_gDC(i));
        return pimpl->ln_activity_coefficients;
    }

    auto ChemicalEngine::lnActivities() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->ln_activities[i] = std::log(pimpl->node->Get_aDC(i, true));
        return pimpl->ln_activities;
    }

    auto ChemicalEngine::lnConcentrations() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->ln_concentrations[i] = std::log(pimpl->node->Get_cDC(i));
        return pimpl->ln_concentrations;
    }

    auto ChemicalEngine::chemicalPotentials() const -> VectorConstRef
    {
        for (Index i = 0; i < numSpecies(); ++i)
            pimpl->chemPotentials[i] = pimpl->node->Get_muDC(i, false);
        return pimpl->chemPotentials;

        //return Vector{};
    }

    // Implemented on Oct 1, 2020
    // auto ChemicalEngine::standardMolarGibbsEnergies() const -> VectorConstRef
    // {
    //     double TK = pimpl->node->cTK();
    //     double P = pimpl->node->cP();
    //     for(Index i = 0; i < numSpecies(); ++i)
    //     {
    //         auto idc = pimpl->node->DC_xDB_to_xCH( i );
    //         pimpl->stMolarGibbsEnergies[i] = pimpl->node->DC_G0(idc, P, TK,  false);
    //     }
    //     return pimpl->stMolarGibbsEnergies;
    // }

    // Uses curent node TK and P
    auto ChemicalEngine::standardMolarGibbsEnergy_i(Index ispecies) const -> double
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        auto stMolarG = pimpl->node->DC_G0(idc, P, TK, false);
        return stMolarG;
    }

    auto ChemicalEngine::standardMolarGibbsEnergy(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return standardMolarGibbsEnergy_i(ispecies);
        }
        return 0.;
    }

    auto ChemicalEngine::standardMolarGibbsEnergy(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return standardMolarGibbsEnergy_i(ispecies);
        }
        return 0.;
    }

    // Implemented on Oct 1, 2020
    auto ChemicalEngine::standardMolarEnthalpy_i(Index ispecies) const -> double
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        auto stMolarH = pimpl->node->DC_H0(idc, P, TK);
        return stMolarH;
    }

    auto ChemicalEngine::standardMolarEnthalpy(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return standardMolarEnthalpy_i(ispecies);
        }
        return 0.;
    }

    auto ChemicalEngine::standardMolarEnthalpy(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return standardMolarEnthalpy_i(ispecies);
        }
        return 0.;
    }

    // Implemented on Oct 1, 2020
    auto ChemicalEngine::standardMolarVolume_i(Index ispecies) const -> double
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        auto stMolarV = pimpl->node->DC_V0(idc, P, TK);
        return stMolarV;
    }

    auto ChemicalEngine::standardMolarVolume(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return standardMolarVolume_i(ispecies);
        }
        return 0.;
    }

    auto ChemicalEngine::standardMolarVolume(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return standardMolarVolume_i(ispecies);
        }
        return 0.;
    }

    // Implemented on Oct 1, 2020
    auto ChemicalEngine::standardMolarEntropy_i(Index ispecies) const -> double
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        auto stMolarS = pimpl->node->DC_S0(idc, P, TK);
        return stMolarS;
    }

    auto ChemicalEngine::standardMolarEntropy(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return standardMolarEntropy_i(ispecies);
        }
        return 0.;
    }

    auto ChemicalEngine::standardMolarEntropy(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return standardMolarEntropy_i(ispecies);
        }
        return 0.;
    }

    // TBD
    // auto ChemicalEngine::standardMolarInternalEnergy(Index ispecies) const -> double
    // {
    //     double TK = pimpl->node->cTK();
    //     double P = pimpl->node->cP();
    //     auto idc = pimpl->node->DC_xDB_to_xCH( ispecies );
    //     auto stMolarU = pimpl->node->DC_U0(idc, P, TK);
    //     return stMolarU;
    // }

    // TBD
    // auto ChemicalEngine::standardMolarHelmholtzEnergy(Index ispecies) const -> double
    // {
    //     double TK = pimpl->node->cTK();
    //     double P = pimpl->node->cP();
    //     auto idc = pimpl->node->DC_xDB_to_xCH( ispecies );
    //     auto stMolarA = pimpl->node->DC_A0(idc, P, TK);
    //     return stMolarA;
    // }

    // Implemented on Oct 1, 2020
    auto ChemicalEngine::standardMolarHeatCapacityConstP_i(Index ispecies) const -> double
    {
        double TK = pimpl->node->cTK();
        double P = pimpl->node->cP();
        auto idc = pimpl->node->DC_xDB_to_xCH(ispecies);
        auto stMolarCp = pimpl->node->DC_Cp0(idc, P, TK);
        return stMolarCp;
    }

    auto ChemicalEngine::standardMolarHeatCapacityConstP(Index ispecies) const -> double
    {
        if(pimpl->node->check_DC_xCH(ispecies)) {
            return standardMolarHeatCapacityConstP_i(ispecies);
        }
        return 0.;
    }

    auto ChemicalEngine::standardMolarHeatCapacityConstP(std::string species, std::optional<std::string> phase) const -> double
    {
        auto ispecies = indexSpecies(species, phase);
        if(ispecies<numSpecies()) {
            return standardMolarHeatCapacityConstP_i(ispecies);
        }
        return 0.;
    }

    // TBD
    // auto ChemicalEngine::standardMolarHeatCapacityConstV(Index ispecies) const -> double
    // {
    //     double TK = pimpl->node->cTK();
    //     double P = pimpl->node->cP();
    //     auto idc = pimpl->node->DC_xDB_to_xCH( ispecies );
    //     auto stMolarCv = pimpl->node->DC_Cp0(idc, P, TK) - R_CONSTANT;
    //     return stMolarCv;
    // }

    auto ChemicalEngine::phaseMolarGibbsEnergy_i(Index iphase) const -> double
    {
        double phMolarGibbsEnergy = 0.0;
        if(pimpl->node->Ph_Mole(iphase) > 1e-15) {
            phMolarGibbsEnergy = pimpl->node->Ph_GibbsEnergy(iphase) / pimpl->node->Ph_Mole(iphase);
        }
        return phMolarGibbsEnergy;
    }

    auto ChemicalEngine::phaseMolarGibbsEnergy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMolarGibbsEnergy_i(iphase);
        }
        return 0;
    }

    auto ChemicalEngine::phaseMolarGibbsEnergy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMolarGibbsEnergy_i(iphase);
        }
        return 0;
    }

    auto ChemicalEngine::phaseMolarEnthalpy_i(Index iphase) const -> double
    {
        double phMolarEnthalpy = 0.0;
        if(pimpl->node->Ph_Mole(iphase) > 1e-15) {
            phMolarEnthalpy = pimpl->node->Ph_Enthalpy(iphase) / pimpl->node->Ph_Mole(iphase);
        }
        return phMolarEnthalpy;
    }

    auto ChemicalEngine::phaseMolarEnthalpy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMolarEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarEnthalpy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMolarEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarVolume_i(Index iphase) const -> double
    {
        double phMolarVolume = 0.0;
        if(pimpl->node->Ph_Mole(iphase) > 1e-15) {
            phMolarVolume = pimpl->node->Ph_Volume(iphase) / pimpl->node->Ph_Mole(iphase);
        }
        return phMolarVolume;
    }

    auto ChemicalEngine::phaseMolarVolume(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMolarVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarVolume(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMolarVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarEntropy_i(Index iphase) const -> double
    {
        double phMolarEntropy = 0.0;
        if(pimpl->node->Ph_Mole(iphase) > 1e-15) {
            phMolarEntropy = pimpl->node->Ph_Entropy(iphase) / pimpl->node->Ph_Mole(iphase);
        }
        return phMolarEntropy;
    }

    auto ChemicalEngine::phaseMolarEntropy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMolarEntropy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarEntropy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMolarEntropy_i(iphase);
        }
        return 0.0;
    }

    // TBD
    // auto ChemicalEngine::phaseMolarInternalEnergy(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    // TBD
    // auto ChemicalEngine::phaseMolarHelmholtzEnergy(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    auto ChemicalEngine::phaseMolarHeatCapacityConstP_i(Index iphase) const -> double
    {
        double phMolarCp = 0.0;
        if(pimpl->node->Ph_Mole(iphase) > 1e-15) {
            phMolarCp = pimpl->node->Ph_HeatCapacityCp(iphase) / pimpl->node->Ph_Mole(iphase);
        }
        return phMolarCp;
    }

    auto ChemicalEngine::phaseMolarHeatCapacityConstP(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMolarHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMolarHeatCapacityConstP(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMolarHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    // TBD
    // auto ChemicalEngine::phaseMolarHeatCapacityConstV(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    auto ChemicalEngine::phaseSpecificGibbsEnergy_i(Index iphase) const -> double
    {
        double phSpecGibbsEnergy = 0.0;
        if(pimpl->node->Ph_Mass(iphase) > 1e-15) {
            phSpecGibbsEnergy = pimpl->node->Ph_GibbsEnergy(iphase) / pimpl->node->Ph_Mass(iphase);
        }
        return phSpecGibbsEnergy;
    }

    auto ChemicalEngine::phaseSpecificGibbsEnergy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSpecificGibbsEnergy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificGibbsEnergy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSpecificGibbsEnergy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificEnthalpy_i(Index iphase) const -> double
    {
        double phSpecEnthalpy = 0.0;
        if(pimpl->node->Ph_Mass(iphase) > 1e-15) {
            phSpecEnthalpy = pimpl->node->Ph_Enthalpy(iphase) / pimpl->node->Ph_Mass(iphase);
        }
        return phSpecEnthalpy;
    }

    auto ChemicalEngine::phaseSpecificEnthalpy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSpecificEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificEnthalpy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSpecificEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificVolume_i(Index iphase) const -> double
    {
        double phSpecVolume = 0.0;
        if(pimpl->node->Ph_Mass(iphase) > 1e-15) {
            phSpecVolume = pimpl->node->Ph_Volume(iphase) / pimpl->node->Ph_Mass(iphase);
        }
        return phSpecVolume;
    }

    auto ChemicalEngine::phaseSpecificVolume(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSpecificVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificVolume(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSpecificVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificEntropy_i(Index iphase) const -> double
    {
        double phSpecEntropy = 0.0;
        if(pimpl->node->Ph_Mass(iphase) > 1e-15) {
            phSpecEntropy = pimpl->node->Ph_Entropy(iphase) / pimpl->node->Ph_Mass(iphase);
        }
        return phSpecEntropy;
    }

    auto ChemicalEngine::phaseSpecificEntropy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSpecificEntropy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificEntropy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSpecificEntropy_i(iphase);
        }
        return 0.0;
    }

    // TBD
    // auto ChemicalEngine::phaseSpecificInternalEnergy(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    // TBD
    // auto ChemicalEngine::phaseSpecificHelmholtzEnergy(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    auto ChemicalEngine::phaseSpecificHeatCapacityConstP_i(Index iphase) const -> double
    {
        double phSpecCp = 0.0;
        if(pimpl->node->Ph_Mass(iphase) > 1e-15) {
            phSpecCp = pimpl->node->Ph_HeatCapacityCp(iphase) / pimpl->node->Ph_Mass(iphase);
        }
        return phSpecCp;
    }

    auto ChemicalEngine::phaseSpecificHeatCapacityConstP(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSpecificHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSpecificHeatCapacityConstP(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSpecificHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    // auto ChemicalEngine::phaseSpecificHeatCapacityConstV(Index iphase) const -> double
    // {
    //     return 0.0;
    // }

    auto ChemicalEngine::phaseDensities() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
        {
            if (pimpl->node->Ph_Volume(i) != 0.0)
                pimpl->phDensities[i] = pimpl->node->Ph_Mass(i) / pimpl->node->Ph_Volume(i);
            else
                pimpl->phDensities[i] = 0.0;
        }
        return pimpl->phDensities;
    }

    auto ChemicalEngine::phaseMasses() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phMasses[i] = pimpl->node->Ph_Mass(i);
        return pimpl->phMasses;
    }

    auto ChemicalEngine::phaseAmounts() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phAmounts[i] = pimpl->node->Ph_Moles(i);
        return pimpl->phAmounts;
    }

    auto ChemicalEngine::phaseVolumes() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phVolumes[i] = pimpl->node->Ph_Volume(i);
        return pimpl->phVolumes;
    }

    auto ChemicalEngine::phaseEnthalpies() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phEnthalpies[i] = pimpl->node->Ph_Enthalpy(i);
        return pimpl->phEnthalpies;
    }

    auto ChemicalEngine::phaseEntropies() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phEntropies[i] = pimpl->node->Ph_Entropy(i);
        return pimpl->phEntropies;
    }

    auto ChemicalEngine::phaseHeatCapacitiesConstP() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phHeatCapacitiesConstP[i] = pimpl->node->Ph_HeatCapacityCp(i);
        return pimpl->phHeatCapacitiesConstP;
    }

    auto ChemicalEngine::phaseDensity_i(Index iphase) const -> double
    {
        if(pimpl->node->Ph_Volume(iphase) > 1e-15) {
            return pimpl->node->Ph_Mass(iphase) / pimpl->node->Ph_Volume(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseDensity(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseDensity_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseDensity(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseDensity_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMass_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_Mass(iphase);
    }

    auto ChemicalEngine::phaseMass(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseMass_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseMass(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseMass_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseAmount_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_Moles(iphase);
    }

    auto ChemicalEngine::phaseAmount(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseAmount_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseAmount(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseAmount_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseVolume_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_Volume(iphase);
    }

    auto ChemicalEngine::phaseVolume(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseVolume(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseVolume_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseEnthalpy_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_Enthalpy(iphase);
    }

    auto ChemicalEngine::phaseEnthalpy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseEnthalpy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseEnthalpy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseEntropy_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_Entropy(iphase);
    }

    auto ChemicalEngine::phaseEntropy(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseEntropy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseEntropy(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseEntropy_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseHeatCapacityConstP_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_HeatCapacityCp(iphase);
    }

    auto ChemicalEngine::phaseHeatCapacityConstP(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseHeatCapacityConstP(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseHeatCapacityConstP_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSatIndices() const -> VectorConstRef
    {
        for (Index i = 0; i < numPhases(); ++i)
            pimpl->phSatIndices[i] = pimpl->node->Ph_SatInd(i);
        return pimpl->phSatIndices;
    }

    auto ChemicalEngine::phaseSatIndex_i(Index iphase) const -> double
    {
        return pimpl->node->Ph_SatInd(iphase);
    }

    auto ChemicalEngine::phaseSatIndex(Index iphase) const -> double
    {
        if(pimpl->node->check_Phase_xCH(iphase)) {
            return phaseSatIndex_i(iphase);
        }
        return 0.0;
    }

    auto ChemicalEngine::phaseSatIndex(std::string phase) const -> double
    {
        auto iphase = indexPhase(phase);
        if(iphase<numPhases()) {
            return phaseSatIndex_i(iphase);
        }
        return 0.0;
    }


    auto ChemicalEngine::systemVolume() const -> double
    {
        return pimpl->node->pCNode()->Vs;
        // return pimpl->node->cVs();
    }

    auto ChemicalEngine::systemMass() const -> double
    {
        // return pimpl->node->cMs();
        return pimpl->node->pCNode()->Ms;
    }

    auto ChemicalEngine::ionicStrength() const -> double
    {
        return pimpl->node->pCNode()->IC;
    }

    auto ChemicalEngine::pH() const -> double
    {
        return pimpl->node->pCNode()->pH;
    }

    auto ChemicalEngine::pe() const -> double
    {
        return pimpl->node->pCNode()->pe;
    }

    auto ChemicalEngine::Eh() const -> double
    {
        return pimpl->node->pCNode()->Eh;
    }

    auto ChemicalEngine::waterActivity() const -> double
    {
        std::string aqPhase = aqueousPhaseName();
        if (aqPhase.empty()) return 1.0;
        Index iwater = indexSpecies("H2O@", aqPhase);
        if (iwater >= numSpecies()) return 1.0;
        return std::exp(lnActivities()[iwater]);
    }

    auto ChemicalEngine::osmoticCoefficient() const -> double
    {
        std::string aqPhase = aqueousPhaseName();
        if (aqPhase.empty()) return 1.0;
        Index iwater = indexSpecies("H2O@", aqPhase);
        if (iwater >= numSpecies()) return 1.0;
        double ln_aw = lnActivities()[iwater];
        if (ln_aw >= 0.0) return 1.0;
        double n_water = speciesAmount_i(iwater);
        if (n_water <= 0.0) return 1.0;
        Index iph = indexPhase(aqPhase);
        auto first = indexFirstSpeciesInPhase_i(iph);
        auto count = numSpeciesInPhase_i(iph);
        VectorConstRef n = speciesAmounts();
        double n_solutes = 0.0;
        for (Index i = first; i < first + count; ++i)
            if (i != iwater) n_solutes += n[i];
        if (n_solutes <= 0.0) return 1.0;
        return -ln_aw * n_water / n_solutes;
    }

    auto ChemicalEngine::systemGibbsEnergy() const -> double
    {
        return pimpl->node->pCNode()->Gs; // *RT to get it in J
    }

    auto ChemicalEngine::systemEnthalpy() const -> double // in J
    {
        // enth = pimpl->node->phEnthalpies.sum(); // needs to be computed first anyway
        auto enth = 0.0;
        for (Index i = 0; i < numPhases(); ++i)
            enth += pimpl->node->Ph_Enthalpy(i);
        return enth; // in J
        // enth /= pimpl->node->pCNode()->Ms; in  kg
        // return pimpl->node->pCNode()->Hs;  // Not computed in GEMS3K so far!
    }

    auto ChemicalEngine::systemEntropy() const -> double
    {
        auto entr = 0.0;
        for (Index i = 0; i < numPhases(); ++i)
            entr += pimpl->node->Ph_Entropy(i);
        return entr;
    }

    auto ChemicalEngine::systemHeatCapacityConstP() const -> double
    {
        auto cp = 0.0;
        for (Index i = 0; i < numPhases(); ++i)
            cp += pimpl->node->Ph_HeatCapacityCp(i);
        return cp;
    }

    void printWrappedTable(std::ostream &out,
                           const std::string &row_label,
                           const std::vector<std::string> &column_names,
                           const std::vector<std::string> &row_names,
                           const std::vector<Vector> &rows,
                           std::size_t max_width = 175,
                           std::size_t col_width = 25)
    {
        const Index n_cols = column_names.size();
        const Index cols_per_row = std::max<Index>((max_width - col_width) / col_width, 1);

        for (Index start = 0; start < n_cols; start += cols_per_row)
        {
            out << std::string(max_width, '=') << std::endl;
            out << std::left << std::setw(col_width) << row_label;
            for (Index i = start; i < std::min(start + cols_per_row, n_cols); ++i)
                out << std::left << std::setw(col_width) << column_names[i];
            out << std::endl;
            out << std::string(max_width, '-') << std::endl;

            for (Index r = 0; r < rows.size(); ++r)
            {
                out << std::left << std::setw(col_width) << row_names[r];
                for (Index i = start; i < std::min(start + cols_per_row, n_cols); ++i)
                    out << std::left << std::setw(col_width) << rows[r][i];
                out << std::endl;
            }
        }
    }

    auto operator<<(std::ostream &out, const ChemicalEngine &state) -> std::ostream &
    {
        const double T = state.temperature();
        const double P = state.pressure();
        VectorConstRef n = state.speciesAmounts();
        const Vector activity_coeffs = state.lnActivityCoefficients().array().exp();
        const Vector activities = state.lnActivities().array() * 0.4343;
        const Vector chemical_potentials = state.chemicalPotentials().array() / 1000.;
        const Vector concentrations = state.lnConcentrations().array().exp();
        const Vector molfractions = state.moleFractions().array();

        const Index num_phases = state.numPhases();
        const Index bar_size = 175;
        const std::string bar1(bar_size, '=');
        const std::string bar2(bar_size, '-');

        const ChemicalEngineOptions &options = state.options();

        out << bar1 << std::endl;
        out << std::left << std::setw(25) << "Temperature[K]";
        out << std::left << std::setw(25) << "Temperature[C]";
        out << std::left << std::setw(25) << "Pressure[MPa]";
        out << std::endl
            << bar2 << std::endl;
        out << std::left << std::setw(25) << T;
        out << std::left << std::setw(25) << T - 273.15;
        out << std::left << std::setw(25) << P * 1e-6;
        out << std::endl;

        // Set output in scientific notation
        auto flags = out.flags();
        out << std::setprecision(6) << std::scientific;

        // Input bulk composition table
        {
            std::vector<std::string> element_names;
            std::vector<Vector> element_rows;
            VectorConstRef b = state.elementAmounts();
            for (Index i = 0; i < state.numElements(); ++i)
            {
                element_names.push_back(state.elementName_i(i));
                element_rows.push_back(Vector::Constant(1, b[i]));
            }
            printWrappedTable(out, "Element", {"InputAmount[mol]"}, element_names, element_rows);
        }

        // Element table (wrapped)
        // Filter phases with non-zero amount
        std::vector<Index> valid_phase_indices;
        std::vector<std::string> phase_names;
        for (Index i = 0; i < num_phases; ++i)
        {
            if (state.phaseAmounts()[i] != 0.0 && !options.print_zero_amounts)
            {
                valid_phase_indices.push_back(i);
                phase_names.push_back(state.phaseName_i(i) + "[mol]");
            } else if (options.print_zero_amounts)
            {
                valid_phase_indices.push_back(i);
                phase_names.push_back(state.phaseName_i(i) + "[mol]");
            }
        }

        // Build element table for filtered phases only
        std::vector<std::string> element_names;
        std::vector<Vector> element_rows;
        for (Index i = 0; i < state.numElements(); ++i)
        {
            Vector row(valid_phase_indices.size());
            for (size_t j = 0; j < valid_phase_indices.size(); ++j)
            {
                Index phase_idx = valid_phase_indices[j];
                row[j] = state.elementAmountsInPhase(phase_idx)[i];
            }
            element_names.push_back(state.elementName_i(i));
            element_rows.push_back(row);
        }

        printWrappedTable(out, "Composition", phase_names, element_names, element_rows);

        // Phase state properties
        // Filter phases with non-zero amount
        valid_phase_indices.clear();
        phase_names.clear();
        for (Index i = 0; i < state.numPhases(); ++i)
        {
            if ((state.phaseAmounts()[i] != 0.0 || state.phaseSatIndices()[i] > 1e-5) && !options.print_zero_amounts)
            {
                valid_phase_indices.push_back(i);
                phase_names.push_back(state.phaseName_i(i));
            } else if (options.print_zero_amounts)
            // Include phases with zero amount if the option is set
            {
                valid_phase_indices.push_back(i);
                phase_names.push_back(state.phaseName_i(i));
            }
        }

        // Filter phase state properties values accordingly
        std::vector<Vector> values1;
        auto filter_vector = [&](const Vector &v) -> Vector
        {
            Vector filtered(valid_phase_indices.size());
            for (size_t i = 0; i < valid_phase_indices.size(); ++i)
                filtered[i] = v[valid_phase_indices[i]];
            return filtered;
        };

        values1.push_back(filter_vector(state.phaseAmounts()));
        values1.push_back(filter_vector(state.phaseMasses()));
        values1.push_back(filter_vector(state.phaseVolumes()));
        values1.push_back(filter_vector(state.phaseDensities()));
        values1.push_back(filter_vector(state.phaseSatIndices()));

        std::vector<std::string> row_labels = {
            "PhaseAmount[mol]",
            "PhaseMass[kg]",
            "PhaseVolume[m^3]",
            "PhaseDensity[kg/m^3]",
            "PhaseSatIndex[lg]"};

        printWrappedTable(out, "Property", phase_names, row_labels, values1);
        out << std::endl;

        // Species-related data
        std::vector<std::string> property_names = {
            "Amount[mol]",
            "Concentration[-]",
            "ActivityCoeff[-]",
            "MoleFraction[-]",
            "ChemPotential[kJ/mol]",
            "Activity[lg]"};

        std::vector<std::string> species_names;
        std::vector<Vector> species_rows;

        for (Index i = 0; i < state.numSpecies(); ++i)
        {
            // Filter criterion: skip species with zero amount
            if (n[i] == 0.0 && !options.print_zero_amounts)
                continue;
            Vector row(property_names.size());
            row[0] = n[i];
            row[1] = concentrations[i];
            row[2] = activity_coeffs[i];
            row[3] = molfractions[i];
            row[4] = chemical_potentials[i];
            row[5] = activities[i];

            species_names.push_back(state.speciesName_i(i));
            species_rows.push_back(row);
        }

        printWrappedTable(out, "Species", property_names, species_names, species_rows);

        // System properties
        std::vector<std::string> row_labels2 = {
            "Mass[kg]",
            "Volume[m^3]",
            "G[norm]",
            "H[kJ]",
            "IonicStrength[molal]",
            "pH",
            "pE",
            "Eh[V]"};

        std::vector<Vector> values;
        values.emplace_back(Vector::Constant(1, state.systemMass()));
        values.emplace_back(Vector::Constant(1, state.systemVolume()));
        values.emplace_back(Vector::Constant(1, state.systemGibbsEnergy()));
        values.emplace_back(Vector::Constant(1, state.systemEnthalpy() / 1000.0));
        values.emplace_back(Vector::Constant(1, state.ionicStrength()));
        values.emplace_back(Vector::Constant(1, state.pH()));
        values.emplace_back(Vector::Constant(1, state.pe()));
        values.emplace_back(Vector::Constant(1, state.Eh()));

        printWrappedTable(out, "Property", std::vector<std::string>{""}, row_labels2, values);
        out << std::endl;

        out.flags(flags); // restore flags
        return out;
    }

    auto ChemicalEngine::aqueousPhaseName() const -> std::string
    {
        for(Index ii = 0; ii < pimpl->node->pCSD()->nPS; ++ii) {
            if( pimpl->node->pCSD()->ccPH[ii] == 'a' ) {
                return phaseName_i(ii);
            }
        }
        return {};
    }

    auto ChemicalEngine::gasPhaseName() const -> std::string
    {
        for(Index ii = 0; ii < pimpl->node->pCSD()->nPS; ++ii) {
            if( pimpl->node->pCSD()->ccPH[ii] == 'g' ||
                pimpl->node->pCSD()->ccPH[ii] == 'p' ||
                pimpl->node->pCSD()->ccPH[ii] == 'f') {
                return  phaseName_i(ii);
            }
        }
        return {};
    }

    auto ChemicalEngine::phaseIsPresent(Index iphase, double threshold) const -> bool
    {
        if (!pimpl->node->check_Phase_xCH(iphase)) return false;
        return phaseAmount_i(iphase) > threshold;
    }

    auto ChemicalEngine::phaseIsPresent(std::string phase, double threshold) const -> bool
    {
        auto iphase = indexPhase(phase);
        if (iphase >= numPhases()) return false;
        return phaseAmount_i(iphase) > threshold;
    }

    auto ChemicalEngine::presentPhases(double threshold) const -> std::vector<std::string>
    {
        std::vector<std::string> result;
        for (Index i = 0; i < numPhases(); ++i)
            if (phaseAmount_i(i) > threshold)
                result.push_back(phaseName_i(i));
        return result;
    }

    auto ChemicalEngine::phasePresentRel(Index iphase, double relFloor) const -> bool
    {
        if (!pimpl->node->check_Phase_xCH(iphase)) return false;
        return pimpl->node->Ph_Present(iphase, relFloor);
    }

    auto ChemicalEngine::phasePresentRel(std::string phase, double relFloor) const -> bool
    {
        auto iphase = indexPhase(phase);
        if (iphase >= numPhases()) return false;
        return pimpl->node->Ph_Present(iphase, relFloor);
    }

    auto ChemicalEngine::presentPhasesRel(double relFloor) const -> std::vector<std::string>
    {
        std::vector<std::string> result;
        for (Index i = 0; i < numPhases(); ++i)
            if (pimpl->node->Ph_Present(i, relFloor))
                result.push_back(phaseName_i(i));
        return result;
    }

    auto ChemicalEngine::logK(VectorConstRef stoich) const -> double
    {
        double dG0 = deltaG0Reaction(stoich);
        constexpr double R = 8.314472;
        constexpr double ln10 = 2.302585093;
        return -dG0 / (R * temperature() * ln10);
    }

    auto ChemicalEngine::deltaG0Reaction(VectorConstRef stoich) const -> double
    {
        double dG0 = 0.0;
        for (Index i = 0; i < numSpecies(); ++i)
            dG0 += stoich[i] * standardMolarGibbsEnergy_i(i);
        return dG0;
    }

    auto ChemicalEngine::deltaH0Reaction(VectorConstRef stoich) const -> double
    {
        double dH0 = 0.0;
        for (Index i = 0; i < numSpecies(); ++i)
            dH0 += stoich[i] * standardMolarEnthalpy_i(i);
        return dH0;
    }

} // namespace xGEMS
