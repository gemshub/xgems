// xGEMS is a C++ and Python library for thermodynamic modeling by Gibbs energy minimization
//
//
// Copyright (C) 2018-2022 G.D.Miron, D.Kulik, S.Dmytriieva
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



#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include "ChemicalEngineMaps.hpp"
#include "Material.hpp"


namespace xGEMS {

static std::map<int, std::string> _status_encoder = {
    { 0, "No GEM re-calculation needed" },
    { 1, "Need GEM calculation with LPP (automatic) initial approximation (AIA)"},
    { 2, "OK after GEM calculation with LPP AIA"},
    { 3, "Bad (not fully trustful) result after GEM calculation with LPP AIA"},
    { 4, "Failure (no result) in GEM calculation with LPP AIA"},
    { 5, "Need GEM calculation with no-LPP (smart) IA, SIA using the previous speciation (full DATABR lists only)"},
    { 6, "OK after GEM calculation with SIA"},
    { 7, "Bad (not fully trustful) result after GEM calculation with SIA"},
    { 8, "Failure (no result) in GEM calculation with SIA"},
    { 9, "Terminal error has occurred in GEMS3K (e.g. memory corruption). Restart is required."},
    // Optima solver modes
    {10, "Need GEM calculation via Optima with cold (AIA-equivalent) initial approximation (AOP)"},
    {11, "OK after GEM calculation via Optima with cold initial approximation (AOP)"},
    {12, "Bad (not fully trustful) result after GEM calculation via Optima with cold initial approximation (AOP)"},
    {13, "Failure (no result) in GEM calculation via Optima with cold initial approximation (AOP)"},
    {14, "Need GEM calculation via Optima with warm (SIA-equivalent) initial approximation (SOP)"},
    {15, "OK after GEM calculation via Optima with warm initial approximation (SOP)"},
    {16, "Bad (not fully trustful) result after GEM calculation via Optima with warm initial approximation (SOP)"},
    {17, "Failure (no result) in GEM calculation via Optima with warm initial approximation (SOP)"},
    {18, "Need GEM calculation via Optima with its reference settings (ROP, for testing only)"},
    {19, "OK after GEM calculation via Optima with its reference settings (ROP)"},
    {20, "Bad (not fully trustful) result after GEM calculation via Optima with its reference settings (ROP)"},
    {21, "Failure (no result) in GEM calculation via Optima with its reference settings (ROP)"},
    // Hybrid modes: GEMS3K IPM solver first, then Optima refines and checks the answer
    {22, "Need GEM calculation by the GEMS3K IPM solver from scratch, then Optima refines and checks it (HOP)"},
    {23, "OK after the hybrid IPM-then-Optima calculation (HOP)"},
    {24, "Bad (not fully trustful) result after the hybrid IPM-then-Optima calculation (HOP)"},
    {25, "Failure (no result) in the hybrid IPM-then-Optima calculation (HOP)"},
    {26, "Need the hybrid IPM-then-Optima calculation with the IPM part started from the previous result (SHP)"},
    {27, "OK after the hybrid calculation with a warm IPM part (SHP)"},
    {28, "Bad (not fully trustful) result after the hybrid calculation with a warm IPM part (SHP)"},
    {29, "Failure (no result) in the hybrid calculation with a warm IPM part (SHP)"},
};


ChemicalEngineMaps::ChemicalEngineMaps(const std::string &inputfile, bool reset_calc, bool coldstart):
    input_file(inputfile), gem(inputfile)
{
    init_caches(reset_calc, coldstart);
}

ChemicalEngineMaps::ChemicalEngineMaps(const std::string& dch_json, const std::string& ipm_json,
                                        const std::string& dbr_json, bool reset_calc, bool cold_start):
    input_file(""), gem()
{
    gem.initializeFromJsonStrings(dch_json, ipm_json, dbr_json);
    init_caches(reset_calc, cold_start);
}

auto ChemicalEngineMaps::init_caches(bool reset_calc, bool cold_start) -> void
{
    T = gem.temperature();
    P = gem.pressure();
    b_amounts = gem.elementAmounts();

    if (cold_start)
        this->cold_start();

    equilibrate();

    m_aq_phase_symbol = gem.aqueousPhaseName();
    m_gas_phase_symbol = gem.gasPhaseName();

    auto elemolarmass = gem.elementMolarMasses();
    for (Index i = 0; i < nelements(); ++i) {
        m_element_names.push_back(gem.elementName_i(i));
        m_element_molar_masses[gem.elementName_i(i)] = elemolarmass[i];
    }

    auto molar_mass = gem.speciesMolarMasses();
    for (Index i = 0; i < nspecies(); ++i) {
        auto specname = gem.speciesName_i(i);
        m_species_names.push_back(specname);
        m_species_charges[specname] = gem.speciesCharge_i(i);
        m_species_molar_mass[specname] = molar_mass[i];
        m_species_molar_volumes[specname] = gem.standardMolarVolume_i(i);
    }

    for (Index i = 0; i < nphases(); ++i)
        m_phase_names.push_back(gem.phaseName_i(i));

    for (Index i = 0; i < nphases(); ++i) {
        auto number = gem.numSpeciesInPhase_i(i);
        if (number > 0) {
            auto first = gem.indexFirstSpeciesInPhase_i(i);
            m_species_in_phase[m_phase_names[i]] = std::vector<std::string>(
                m_species_names.begin() + first, m_species_names.begin() + first + number);
        }
    }

    if (reset_calc)
        clear();
}

auto ChemicalEngineMaps::equilibrate() -> std::string
{
    auto outcode= gem.equilibrate(T,P,b_amounts);
    return _status_encoder[outcode];
}

auto ChemicalEngineMaps::equilibrate(double T_new, double P_new, ValuesMap b_dict, double min_amount) -> std::string
{
    T = T_new;
    P = P_new;
    set_bulk_composition(b_dict, min_amount);
    return equilibrate();
}

auto ChemicalEngineMaps::equilibrate(double T_new, double P_new, const Material& material, double min_amount) -> std::string
{
    return equilibrate(T_new, P_new, material.bMap(), min_amount);
}

auto ChemicalEngineMaps::setSolverMode(const std::string& mode) -> void
{
    gem.setSolverMode(mode);
}

auto ChemicalEngineMaps::builtWithOptima() -> bool
{
    return ChemicalEngine::builtWithOptima();
}

auto ChemicalEngineMaps::solverMode() const -> std::string
{
    return gem.solverMode();
}

auto ChemicalEngineMaps::setpHTarget(double pH_target, double tolerance) -> void
{
    gem.setpHTarget(pH_target, tolerance);
}

auto ChemicalEngineMaps::setEhTarget(double Eh_target, double tolerance) -> void
{
    gem.setEhTarget(Eh_target, tolerance);
}

auto ChemicalEngineMaps::clearControlConditions() -> void
{
    gem.clearControlConditions();
}

auto ChemicalEngineMaps::controlConditionTitrant(const std::string& name) const -> double
{
    return gem.controlConditionTitrant(name);
}

auto ChemicalEngineMaps::traceRegimes(const std::vector<double>& factors, double traceRel, double tol,
                                      const std::vector<std::string>& ofInterest)
    -> std::map<std::string, TraceRegime>
{
    std::map<std::string, TraceRegime> out;
    for (auto& r : gem.traceRegimes(factors, traceRel, tol, ofInterest))
        out[r.name] = r;
    return out;
}

auto ChemicalEngineMaps::reequilibrate() -> std::string
{
    gem.setPT(P, T);
    gem.setB(b_amounts);
    return _status_encoder[gem.reequilibrate()];
}

auto ChemicalEngineMaps::reequilibrate(bool warmstart) -> std::string
{
    gem.setPT(P, T);
    gem.setB(b_amounts);
    return _status_encoder[gem.reequilibrate(warmstart)];
}

auto ChemicalEngineMaps::setPT(double P_new, double T_new) -> bool
{
    const bool ok = gem.setPT(P_new, T_new);
    if (ok) {
        P = P_new;
        T = T_new;
    }
    return ok;
}

auto ChemicalEngineMaps::setB(ValuesMap b_input, double min_amount) -> void
{
    set_bulk_composition(b_input, min_amount);
}

auto ChemicalEngineMaps::temperature() -> double { return gem.temperature(); }

auto ChemicalEngineMaps::pressure() -> double { return gem.pressure(); }

auto ChemicalEngineMaps::readDbrFromFile(std::string filename) -> void
{
    gem.readDbrFromFile(filename);
    T = gem.temperature();
    P = gem.pressure();
    b_amounts = gem.elementAmounts();
}

auto ChemicalEngineMaps::readDbrFromJsonString(std::string dbr_json) -> void
{
    gem.readDbrFromJsonString(dbr_json);
    T = gem.temperature();
    P = gem.pressure();
    b_amounts = gem.elementAmounts();
}

// The file gets the current input (T, P, composition), also when it was changed after the last calculation.
auto ChemicalEngineMaps::writeDbrToFile(std::string filename) -> void
{
    if( !gem.setPT(P, T) )
        throw std::runtime_error("writeDbr: temperature " + std::to_string(T) + " K or pressure " + std::to_string(P) + " Pa is out of range");
    gem.setB(b_amounts);
    gem.writeDbrToFile(filename);
}

auto ChemicalEngineMaps::writeDbrToJsonString() -> const std::string
{
    if( !gem.setPT(P, T) )
        throw std::runtime_error("writeDbr: temperature " + std::to_string(T) + " K or pressure " + std::to_string(P) + " Pa is out of range");
    gem.setB(b_amounts);
    return gem.writeDbrToJsonString();
}

auto ChemicalEngineMaps::clear_vector(Vector& bb, double min_amount) -> void
{
    if( min_amount > 0 ) {
        for(Index i = 0; i < nelements(); ++i) {
            if( m_element_names[i] == "Zz") {
                bb[i] = 0.0;
            }
            else {
                bb[i] = min_amount;
            }
        }
    }
}

auto ChemicalEngineMaps::clear(double min_amount) -> void
{
    clear_vector(b_amounts, min_amount);
}


auto ChemicalEngineMaps::set_species_G0(std::string symbol, double value, std::optional<std::string> phase) -> void
{
    gem.setStandardMolarGibbsEnergy(symbol, value, phase);
}

// return input bulk elemental composition (vector b) in moles
auto ChemicalEngineMaps::bulk_composition() -> ValuesMap
{
    return to_map( m_element_names, b_amounts );
}

// aq solution composition in mol/L aq solution
auto ChemicalEngineMaps::aq_elements_molarity() -> ValuesMap
{
    ValuesMap out;
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        auto moles_elements = gem.elementAmountsInPhase_i(aq_index);
        for(Index i = 0; i < nelements(); ++i) {
            out[gem.elementName_i(i)] = moles_elements[i] / (gem.phaseVolume_i(aq_index)*1000);// volume from m3 to L
        }
    }
    return out;
}


// aq solution elemental composition in mol/kgH2O
auto ChemicalEngineMaps::aq_elements_molality() -> ValuesMap
{
    ValuesMap out;
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        auto H2Oindex = gem.indexFirstSpeciesInPhase_i(aq_index)
                        + gem.numSpeciesInPhase_i(aq_index) - 1;
        auto H2Oamount = gem.speciesAmount(H2Oindex);
        auto H2Ommass = gem.speciesMolarMasses()[H2Oindex];
        auto H2Omass = H2Oamount*H2Ommass; // in kg
        auto moles_elements = gem.elementAmountsInPhase_i(aq_index);
        for(Index i = 0; i < nelements(); ++i) {
            out[gem.elementName_i(i)] = moles_elements[i] / H2Omass;
        }
    }
    return out;
}

// aq solution composition in mol/L of aqueous species
auto ChemicalEngineMaps::aq_species_molarity() -> ValuesMap
{
    ValuesMap out;
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        auto moles_species = gem.speciesAmounts();
        for(Index i = 0; i < nspecies(); ++i) {
            out[gem.speciesName_i(i)] =  moles_species[i] / (gem.phaseVolume_i(aq_index)*1000); // volume from m3 to L
        }
    }
    return out;
}

// aq solution composition in mol/kg H2O of aqueous species (speciation)
auto ChemicalEngineMaps::aq_species_molality() -> ValuesMap
{
    ValuesMap out;
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        auto molalities =  gem.speciesMolalities();
        auto first = gem.indexFirstSpeciesInPhase_i(aq_index);
        auto last = first+gem.numSpeciesInPhase_i(aq_index)-1;
        for(Index i = first; i < last; ++i) {
            out[gem.speciesName_i(i)] =  molalities[i];
        }
    }
    return out;
}


// aq solution elements amount in moles
auto ChemicalEngineMaps::aq_elements_moles() -> ValuesMap
{
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        return to_map( m_element_names,  gem.elementAmountsInPhase_i(aq_index) );
    }
    return {};
}

// set input bulk elemental composition (vector b) in moles
auto ChemicalEngineMaps::set_bulk_composition(ValuesMap b_input, double min_amount) -> void
{
    for(Index i = 0; i < nelements(); ++i) {
        if( b_input.find(m_element_names[i]) != b_input.end() ) {
            b_amounts[i] = b_input[m_element_names[i]];
        }
        else if(b_amounts[i] < min_amount) {
            b_amounts[i] = min_amount;
        }
        else if(m_element_names[i] == "Zz") {
            b_amounts[i] = 0.0;
        }

    }
}

//  Removes bulk elemental aqueous solution composition from vector b
//  be careful as this will also remove water i.e H+ and OH-
//  Not quite clear what this access method really does (DK)
auto ChemicalEngineMaps::reset_aq_composition(double min_amount) -> void
{
    auto peamt = gem.phaseAmounts();
    auto aq_index = gem.indexPhase(m_aq_phase_symbol);
    if(aq_index < nphases() ) {
        if( peamt[aq_index] > min_amount ) {
            auto b_aqup = gem.elementAmountsInPhase_i(aq_index);
            b_amounts -= b_aqup;
        }
    }
    for(Index i = 0; i < nelements(); ++i) {
        if(b_amounts[i] < min_amount) {
            b_amounts[i] = min_amount;
        }
    }
}


// return a dictionary containing mole amounts of elements in all solids together
auto ChemicalEngineMaps::solids_elements_moles(double min_amount_phase, double min_amount_element) -> ValuesMap
{
    Vector  b_solid = gem.elementAmounts();
    auto peamt = gem.phaseAmounts();
    auto aqupx = gem.indexPhase(m_aq_phase_symbol);
    if(aqupx < nphases() ) {

        if( peamt[aqupx] > min_amount_phase) {
            auto b_aqup = gem.elementAmountsInPhase_i(aqupx);
            b_solid -= b_aqup;
        }
    }
    auto gaspx = gem.indexPhase(m_gas_phase_symbol);
    if( gaspx < nphases() ) {
        if(peamt[gaspx] > min_amount_phase) {
            auto b_gasp = gem.elementAmountsInPhase_i(gaspx);
            b_solid -= b_gasp;
        }
    }
    ValuesMap out;
    for(Index i = 0; i < nelements(); ++i) {
        out[m_element_names[i]] = (b_solid[i] < min_amount_element ? 0.0 : b_solid[i]);
    }
    return out;
}


// return a dictionary (table) containing amounts of elements in phases in moles
auto ChemicalEngineMaps::phases_elements_moles() -> PhaseValuesMap
{
    PhaseValuesMap out;
    for(Index k = 0; k < nphases(); ++k) {
        auto peamt = gem.elementAmountsInPhase_i(k);
        ValuesMap dictelems;
        for(Index i = 0; i < nelements(); ++i) {
            dictelems[m_element_names[i]] = peamt[i];
        }
        out[m_phase_names[k]] = dictelems;
    }
    return out;
}


// return phases amounts in moles
auto ChemicalEngineMaps::phases_moles() -> ValuesMap
{
    return to_map( m_phase_names,  gem.phaseAmounts() );
}

// returns all species amounts in moles
auto ChemicalEngineMaps::species_moles() -> ValuesMap
{
    return to_map( m_species_names,  gem.speciesAmounts() );
}

// returns species ln(activities)
auto ChemicalEngineMaps::species_ln_activities() -> ValuesMap
{
    return to_map( m_species_names,  gem.lnActivities() );
}

// returns species ln(activity_coefficient)
auto ChemicalEngineMaps::species_ln_activity_coefficients() -> ValuesMap
{
    return to_map( m_species_names,  gem.lnActivityCoefficients() );
}

auto ChemicalEngineMaps::species_mole_fractions() -> ValuesMap
{
    return to_map(m_species_names, gem.moleFractions());
}

auto ChemicalEngineMaps::species_ln_concentrations() -> ValuesMap
{
    return to_map(m_species_names, gem.lnConcentrations());
}

auto ChemicalEngineMaps::species_chemical_potentials() -> ValuesMap
{
    return to_map(m_species_names, gem.chemicalPotentials());
}

auto ChemicalEngineMaps::species_gibbs_energies() -> ValuesMap
{
    ValuesMap out;
    for(Index i = 0; i < nspecies(); ++i) {
        out[m_species_names[i]] = gem.standardMolarGibbsEnergy_i(i);
    }
    return out;
}

auto ChemicalEngineMaps::species_enthalpies() -> ValuesMap
{
    ValuesMap out;
    for(Index i = 0; i < nspecies(); ++i) {
        out[m_species_names[i]] = gem.standardMolarEnthalpy_i(i);
    }
    return out;
}

auto ChemicalEngineMaps::species_entropies() -> ValuesMap
{
    ValuesMap out;
    for(Index i = 0; i < nspecies(); ++i) {
        out[m_species_names[i]] = gem.standardMolarEntropy_i(i);
    }
    return out;
}

auto ChemicalEngineMaps::species_heat_capacities_const_p() -> ValuesMap
{
    ValuesMap out;
    for(Index i = 0; i < nspecies(); ++i) {
        out[m_species_names[i]] = gem.standardMolarHeatCapacityConstP_i(i);
    }
    return out;
}

// returns the upper limits for the species
auto ChemicalEngineMaps::species_upper_bounds() -> ValuesMap
{
    return to_map( m_species_names,  gem.speciesUpperLimits() );
}

// returns the lower limits for the species
auto ChemicalEngineMaps::species_lower_bounds() -> ValuesMap
{
    return to_map( m_species_names,  gem.speciesLowerLimits() );
}


// returns all species amounts in moles
auto ChemicalEngineMaps::phase_species_moles() -> PhaseValuesMap
{
    return to_phase_species_map( gem.speciesAmounts() );
}

// returns species ln(activities)
auto ChemicalEngineMaps::phase_species_ln_activities() -> PhaseValuesMap
{
    return to_phase_species_map( gem.lnActivities() );
}

// returns species ln(activity_coefficient)
auto ChemicalEngineMaps::phase_species_ln_activity_coefficients() -> PhaseValuesMap
{
    return to_phase_species_map( gem.lnActivityCoefficients() );
}

// returns the upper limits for the species
auto ChemicalEngineMaps::phase_species_upper_bounds() -> PhaseValuesMap
{
    return to_phase_species_map( gem.speciesUpperLimits() );
}

// returns the lower limits for the species
auto ChemicalEngineMaps::phase_species_lower_bounds() -> PhaseValuesMap
{
    return to_phase_species_map( gem.speciesLowerLimits() );
}

auto ChemicalEngineMaps::to_map(const std::vector<std::string> &names, Vector values) -> ValuesMap
{
    ValuesMap out;
    for(size_t j = 0; j < names.size(); ++j) {
        out[names[j]]=values[j];
    }
    return out;
}

auto ChemicalEngineMaps::to_phase_species_map(Vector values)  -> PhaseValuesMap
{
    PhaseValuesMap phase_out;
    Index jk = 0, j = 0;
    for(Index k = 0; k < nphases(); ++k) {
        ValuesMap out;
        for( jk = 0; jk < gem.numSpeciesInPhase_i(k); ++j, ++jk) {
            out[m_species_names[j]]=values[j];
        }
        phase_out[m_phase_names[k]] = out;
    }
    return phase_out;
}

// returns species in phase in moles
auto ChemicalEngineMaps::phase_species_moles(std::string phase_symbol) -> ValuesMap
{
    ValuesMap out;
    auto index = gem.indexPhase(phase_symbol);
    if( index < nphases() ) {
        auto amounts =  gem.speciesAmounts();
        auto first = gem.indexFirstSpeciesInPhase_i(index);
        auto last = first+gem.numSpeciesInPhase_i(index);
        for(Index i = first; i < last; ++i) {
                out[m_species_names[i]] =  amounts[i];
        }
    }
    return out;
}


// mass(phase)/mass(system) ratios for [solid] phases
auto ChemicalEngineMaps::solids_mass_frac() -> ValuesMap
{
    Vector mfrac = gem.phaseMasses();
    auto sum = mfrac.sum();
    mfrac = mfrac/sum;
    return to_map( m_phase_names, mfrac );
}

// volume(phase)/volume(total) ratio for solid phases
auto ChemicalEngineMaps::solids_volume_frac() -> ValuesMap
{
    auto out = phases_volume_frac();
    out.erase(m_aq_phase_symbol);
    out.erase(m_gas_phase_symbol);
    return out;
}

// Volume fraction of aqueous phase from total system volume
auto ChemicalEngineMaps::aq_volume_frac() -> double
{
    auto out = phases_volume_frac();
    return out[m_aq_phase_symbol];
}

// returns a dict. with phases and their absolute volume in m3
auto ChemicalEngineMaps::phases_volume() -> ValuesMap
{
    return to_map( m_phase_names, gem.phaseVolumes() );
}

// returns a dict. with phases and their mass in kg
auto ChemicalEngineMaps::phases_mass() -> ValuesMap
{
    return to_map( m_phase_names, gem.phaseMasses() );
}

// returns a dict. with phases and their volume fractions from total system volume
auto ChemicalEngineMaps::phases_volume_frac() -> ValuesMap
{
    Eigen::VectorXd volumes = gem.phaseVolumes(); 
    auto vfrac = volumes/system_volume();
    return to_map( m_phase_names, vfrac );
}

//  add species amount in the system useful for adding aqueous solution composition
//  units= moles, kg, m3
auto ChemicalEngineMaps::add_multiple_species_amt(const ValuesMap& input_dict, const std::string& units) -> void
{
    for(const auto& el: input_dict) {
        add_species_amt(el.first, el.second, units);
    }
}

// add species amount in the system useful for adding aqueous solution composition
// units= moles, kg, m3
auto ChemicalEngineMaps::add_species_amt(const std::string& species, double val, const std::string& units, std::optional<std::string> phase) -> void
{
    auto species_idx =gem.indexSpecies(species, phase);
    if(species_idx<nspecies()) {
        if( units == "kg") {
            val/=m_species_molar_mass[species];
        }
        if( units == "m3") {
            val/=m_species_molar_volumes[species];
        }
        MatrixConstRef W = gem.formulaMatrix();
        MatrixConstRef Wp = W(all, species_idx);
        b_amounts += Wp*val;
    }
}

// add element amount in the system units = moles, kg
auto ChemicalEngineMaps::add_element_amt(const std::string& element_name, double val, const std::string& units) -> void
{
    auto el_index = gem.indexElement(element_name);
    if(el_index<nelements()) {
        if( units  == "kg" ) {
            val /= m_element_molar_masses[element_name];
        }
        b_amounts[el_index] += val;
    }
}

//  add elements amount in the system useful for adding aqueous solution composition
//  units= moles,kg
auto ChemicalEngineMaps::add_multiple_elements_amt(const ValuesMap& input_dict, const std::string& units) -> void
{
    for(const auto& el: input_dict) {
        add_element_amt(el.first, el.second, units);
    }
}

// add element amount using user defined formula, units = moles,kg
auto ChemicalEngineMaps::add_amt_from_formula(const ValuesMap& formula, double val, const std::string& units) -> void
{
    if( units  == "kg" ) {
        double molarmass =0.0;
        for( const auto& element: formula ) {
            molarmass += element.second * m_element_molar_masses[element.first];
        }
        val/=molarmass;
    }
    for( const auto& element: formula ) {
        add_element_amt(element.first, val * element.second);
    }
}


// returns a bulk vector b from user-defined formula (as dict. {"H":2,"O":1} )
// and amount of the formula [object] in units of 'moles' or 'kg'
auto ChemicalEngineMaps::get_b_from_formula(const ValuesMap& formula, double val, const std::string& units, double min_amount) -> Vector
{
    Vector bx(b_amounts.size()); //   bx = [v for v in self.b]
    clear_vector(bx, min_amount);

    if( units  == "kg" ) {
        double molarmass =0.0;
        for( const auto& element: formula ) {
            molarmass += element.second * m_element_molar_masses[element.first];
        }
        val/=molarmass;
    }
    for( const auto& element: formula ) {
        auto el_index = gem.indexElement(element.first);
        bx[el_index] += val * element.second;
    }
    return bx;
}

//     constrain species amount to a specified lower bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_multiple_species_lower_bound(const ValuesMap& input_dict, const std::string& units) -> void
{
    for(const auto& el: input_dict) {
        set_species_lower_bound(el.first, el.second, units);
    }
}

//     constrain species amount to a specified lower bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_multiple_species_upper_bound(const ValuesMap& input_dict, const std::string& units) -> void
{
    for(const auto& el: input_dict) {
        set_species_upper_bound(el.first, el.second, units);
    }
}

//  constrain species amount to a specified lower bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_species_lower_bound(const std::string& species, double val, const std::string& units, std::optional<std::string> phase) -> void
{
    auto species_idx =gem.indexSpecies(species, phase);
    if(species_idx<nspecies()) {
        if( units == "kg") {
            val/=m_species_molar_mass[species];
        }
        if( units == "m3") {
            val/=m_species_molar_volumes[species];
        }
        gem.setSpeciesLowerLimit_i(species_idx,val);
    }
}

//  constrain species amount to a specified upper bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_species_upper_bound(const std::string& species, double val, const std::string& units, std::optional<std::string> phase) -> void
{
    auto species_idx =gem.indexSpecies(species, phase);
    if(species_idx<nspecies()) {
        if( units == "kg") {
            val/=m_species_molar_mass[species];
        }
        if( units == "m3") {
            val/=m_species_molar_volumes[species];
        }
        gem.setSpeciesUpperLimit_i(species_idx,val);
    }
}

//  constrain species amount to a specified lower bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_species_lower_bound(Index ispecies, double val, const std::string& units) -> void
{
    if(ispecies<nspecies() && ispecies>=0) {
        if( units == "kg") {
            val/=m_species_molar_mass[m_species_names[ispecies]];
        }
        if( units == "m3") {
            val/=m_species_molar_volumes[m_species_names[ispecies]];
        }
        gem.setSpeciesLowerLimit_i(ispecies,val);
    }
}

//  constrain species amount to a specified upper bound, units= moles,kg,m3
auto ChemicalEngineMaps::set_species_upper_bound(Index ispecies, double val, const std::string& units) -> void
{
    if(ispecies<nspecies() && ispecies>=0) {
        if( units == "kg") {
            val/=m_species_molar_mass[m_species_names[ispecies]];
        }
        if( units == "m3") {
            val/=m_species_molar_volumes[m_species_names[ispecies]];
        }
        gem.setSpeciesUpperLimit_i(ispecies,val);
    }
}


// suppresses a phase in GEM calculation
auto ChemicalEngineMaps::suppress_phase(const std::string& phase_name, double min_amount, double max_amount) -> void
{
    suppress_multiple_species(m_species_in_phase[phase_name], min_amount, max_amount);
}

// suppresses multiple phase in calculation as given in phase names list
auto ChemicalEngineMaps::suppress_multiple_phases(const std::vector<std::string>& phase_name_list, double min_amount, double max_amount) -> void
{
    for( const auto& phase: phase_name_list) {
        suppress_phase(phase, min_amount, max_amount);
    }
}

// suppresses species in calculation
auto ChemicalEngineMaps::suppress_species(const std::string& species_name, double min_amount, double max_amount, std::optional<std::string> phase) -> void
{
    auto species_idx =gem.indexSpecies(species_name, phase);
    set_species_lower_bound(species_idx, min_amount);
    set_species_upper_bound(species_idx, max_amount);
}

// suppresses multiple species in GEM calculation as given in species name list
auto ChemicalEngineMaps::suppress_multiple_species(const std::vector<std::string>& species_list, double min_amount, double max_amount) -> void
{
    for( const auto& species: species_list) {
        suppress_species(species, min_amount, max_amount);
    }
}

// activate suppressed phase
auto ChemicalEngineMaps::activate_phase(const std::string& phase_name) -> void
{
    activate_multiple_species(m_species_in_phase[phase_name]);
}

// activate multiple suppressed phases given in list
auto ChemicalEngineMaps::activate_multiple_phases(const std::vector<std::string>& phase_name_list) -> void
{
    for( const auto& phase: phase_name_list) {
        activate_phase(phase);
    }
}

// activate multiple suppressed species given in the list
auto ChemicalEngineMaps::activate_multiple_species(const std::vector<std::string>& species_list) -> void
{
    for( const auto& species: species_list) {
        activate_species(species);
    }
}

// activate a suppressed species in phase
auto ChemicalEngineMaps::activate_species(const std::string& species_name, std::optional<std::string> phase) -> void
{
    auto species_idx =gem.indexSpecies(species_name, phase);
    set_species_lower_bound(species_idx, 0);
    set_species_upper_bound(species_idx, 1e6);
}


auto ChemicalEngineMaps::Eh() -> double { return gem.Eh(); }

auto ChemicalEngineMaps::converged() -> bool { return gem.converged(); }

auto ChemicalEngineMaps::rescue_step() -> int { return static_cast<int>(gem.rescueStep()); }

auto ChemicalEngineMaps::num_iterations() -> int { return static_cast<int>(gem.numIterations()); }

auto ChemicalEngineMaps::elapsed_time() -> double { return gem.elapsedTime(); }

auto ChemicalEngineMaps::system_gibbs_energy() -> double { return gem.systemGibbsEnergy(); }

auto ChemicalEngineMaps::system_enthalpy() -> double { return gem.systemEnthalpy(); }

auto ChemicalEngineMaps::system_entropy() -> double { return gem.systemEntropy(); }

auto ChemicalEngineMaps::system_heat_capacity_const_p() -> double { return gem.systemHeatCapacityConstP(); }

auto ChemicalEngineMaps::mass_balance_errors() -> ValuesMap
{
    return to_map(m_element_names, gem.massBalanceErrors());
}

auto ChemicalEngineMaps::mass_balance_relative_errors() -> ValuesMap
{
    return to_map(m_element_names, gem.massBalanceRelativeErrors());
}

// ---------------------------------------------------------------------------
// Aqueous solution derived properties
// ---------------------------------------------------------------------------

auto ChemicalEngineMaps::water_activity() -> double
{
    return gem.waterActivity();
}

auto ChemicalEngineMaps::osmotic_coefficient() -> double
{
    return gem.osmoticCoefficient();
}

auto ChemicalEngineMaps::hardness() -> ValuesMap
{
    ValuesMap result = {{"total", 0.0}, {"Ca", 0.0}, {"Mg", 0.0}};
    if (m_aq_phase_symbol.empty()) return result;
    double vol_L = gem.phaseVolume(m_aq_phase_symbol) * 1000.0;
    if (vol_L <= 0.0) return result;
    Vector el_aq = gem.elementAmountsInPhase(m_aq_phase_symbol);
    constexpr double M_CaCO3 = 100087.0;  // mg/mol
    auto iCa = gem.indexElement("Ca");
    auto iMg = gem.indexElement("Mg");
    if (iCa < (Index)gem.numElements()) result["Ca"] = (el_aq[iCa] / vol_L) * M_CaCO3;
    if (iMg < (Index)gem.numElements()) result["Mg"] = (el_aq[iMg] / vol_L) * M_CaCO3;
    result["total"] = result["Ca"] + result["Mg"];
    return result;
}

// ---------------------------------------------------------------------------
// Gas phase properties
// ---------------------------------------------------------------------------

static constexpr double P_std = 1e5; // 1 bar in Pa (standard pressure for gas activities)

auto ChemicalEngineMaps::gas_species_partial_pressures() -> ValuesMap
{
    if (m_gas_phase_symbol.empty()) return {};
    auto first = gem.indexFirstSpeciesInPhase(m_gas_phase_symbol);
    auto count = gem.numSpeciesInPhase(m_gas_phase_symbol);
    VectorConstRef x = gem.moleFractions();
    double P_total = gem.pressure();
    ValuesMap result;
    for (Index i = first; i < first + count; ++i)
        result[m_species_names[i]] = x[i] * P_total;
    return result;
}

auto ChemicalEngineMaps::gas_species_fugacities() -> ValuesMap
{
    if (m_gas_phase_symbol.empty()) return {};
    auto first = gem.indexFirstSpeciesInPhase(m_gas_phase_symbol);
    auto count = gem.numSpeciesInPhase(m_gas_phase_symbol);
    VectorConstRef lnA = gem.lnActivities();
    ValuesMap result;
    for (Index i = first; i < first + count; ++i)
        result[m_species_names[i]] = std::exp(lnA[i]) * P_std;
    return result;
}

auto ChemicalEngineMaps::gas_species_fugacity_coefficients() -> ValuesMap
{
    if (m_gas_phase_symbol.empty()) return {};
    auto first = gem.indexFirstSpeciesInPhase(m_gas_phase_symbol);
    auto count = gem.numSpeciesInPhase(m_gas_phase_symbol);
    VectorConstRef lnGam = gem.lnActivityCoefficients();
    ValuesMap result;
    for (Index i = first; i < first + count; ++i)
        result[m_species_names[i]] = std::exp(lnGam[i]);
    return result;
}

auto ChemicalEngineMaps::gas_partial_pressure(const std::string& species) -> double
{
    auto pp = gas_species_partial_pressures();
    auto it = pp.find(species);
    return (it != pp.end()) ? it->second : 0.0;
}

auto ChemicalEngineMaps::gas_fugacity(const std::string& species) -> double
{
    auto f = gas_species_fugacities();
    auto it = f.find(species);
    return (it != f.end()) ? it->second : 0.0;
}

auto ChemicalEngineMaps::gas_fugacity_coefficient(const std::string& species) -> double
{
    auto phi = gas_species_fugacity_coefficients();
    auto it = phi.find(species);
    return (it != phi.end()) ? it->second : 0.0;
}

// ---------------------------------------------------------------------------
// Reaction thermodynamics
// ---------------------------------------------------------------------------

auto ChemicalEngineMaps::log_K(const ValuesMap& reaction) -> double
{
    double dG0 = delta_G0_reaction(reaction);
    constexpr double R = 8.314472;
    constexpr double ln10 = 2.302585093;
    return -dG0 / (R * gem.temperature() * ln10);
}

auto ChemicalEngineMaps::delta_G0_reaction(const ValuesMap& reaction) -> double
{
    double dG0 = 0.0;
    for (const auto& [name, coeff] : reaction)
        dG0 += coeff * gem.standardMolarGibbsEnergy(name);
    return dG0;
}

auto ChemicalEngineMaps::delta_H0_reaction(const ValuesMap& reaction) -> double
{
    double dH0 = 0.0;
    for (const auto& [name, coeff] : reaction)
        dH0 += coeff * gem.standardMolarEnthalpy(name);
    return dH0;
}

// ---------------------------------------------------------------------------
// Phase existence and type queries
// ---------------------------------------------------------------------------

auto ChemicalEngineMaps::phase_is_present(const std::string& phase_name, double threshold) -> bool
{
    return gem.phaseIsPresent(phase_name, threshold);
}

auto ChemicalEngineMaps::present_phases(double threshold) -> std::vector<std::string>
{
    return gem.presentPhases(threshold);
}

auto ChemicalEngineMaps::present_phases_rel(double rel_floor) -> std::vector<std::string>
{
    return gem.presentPhasesRel(rel_floor);
}

auto ChemicalEngineMaps::present_minerals(double threshold) -> std::vector<std::string>
{
    std::vector<std::string> result;
    for (const auto& name : gem.presentPhases(threshold))
        if (!is_aqueous_phase(name) && !is_gas_phase(name))
            result.push_back(name);
    return result;
}

// returns pH of the solution
auto ChemicalEngineMaps::pH() -> double
{
    return gem.pH();
}

// returns pE of the solution
auto ChemicalEngineMaps::pE() -> double
{
    return gem.pe();
}

// returns ionic strength of the solution
auto ChemicalEngineMaps::ionic_strength() -> double
{
    return gem.ionicStrength();
}

// returns volume of the system in m3
auto ChemicalEngineMaps::system_volume() -> double
{
    return gem.systemVolume();
}

// returns mass of the system in kg
auto ChemicalEngineMaps::system_mass() -> double
{
    return gem.systemMass();
}

// returns molar volume of phases in m3/mol
auto ChemicalEngineMaps::phases_molar_volume() -> ValuesMap
{
    ValuesMap phase_mvol;
    for(Index i = 0; i < nphases(); ++i) {
        phase_mvol[m_phase_names[i]] = gem.phaseMolarVolume_i(i);
    }
    return phase_mvol;
}

// returns saturation indices of phases
auto ChemicalEngineMaps::phase_sat_indices() -> ValuesMap
{
    return to_map(m_phase_names, gem.phaseSatIndices());
}

auto ChemicalEngineMaps::phases_density() -> ValuesMap
{
    return to_map(m_phase_names, gem.phaseDensities());
}

auto ChemicalEngineMaps::phases_enthalpy() -> ValuesMap
{
    return to_map(m_phase_names, gem.phaseEnthalpies());
}

auto ChemicalEngineMaps::phases_entropy() -> ValuesMap
{
    return to_map(m_phase_names, gem.phaseEntropies());
}

auto ChemicalEngineMaps::phases_molar_gibbs_energy() -> ValuesMap
{
    ValuesMap out;
    for(Index i = 0; i < nphases(); ++i) {
        out[m_phase_names[i]] = gem.phaseMolarGibbsEnergy_i(i);
    }
    return out;
}

auto ChemicalEngineMaps::phases_heat_capacity_const_p() -> ValuesMap
{
    return to_map(m_phase_names, gem.phaseHeatCapacitiesConstP());
}

auto operator<<(std::ostream &out, const ChemicalEngineMaps &state) -> std::ostream &
{
    // Sync staged T, P, and b_amounts into gem so the output reflects the
    // current wrapper state, not only the last equilibrated state.
    state.gem.setPT(state.P, state.T);
    state.gem.setB(state.b_amounts);
    return out << state.gem;
}

}
