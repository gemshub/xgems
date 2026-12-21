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

#include "pyxGEMS.hpp"
#include "pyxdGEMS.hpp"
#include "pyxMaterial.hpp"

PYBIND11_MODULE(PyxGEMS, m)
{
    xGEMS::update_loggers(false, "xGEMS.log", 3);
    // A failure report, T and P outside the exported table, and elements below the Optima floor amount are shown as Python
    // warnings, each kind with its own class (a RuntimeWarning); a warning filter set to "error" raises it
    const auto warningClass = [&m](const char* name, const char* doc) {
        PyObject* cls = PyErr_NewExceptionWithDoc((std::string("xgems.") + name).c_str(), doc, PyExc_RuntimeWarning, nullptr);
        if (!cls)
            throw py::error_already_set();
        m.attr(name) = py::reinterpret_steal<py::object>(cls);
        return cls;   // the module keeps a reference
    };
    const auto showAs = [](PyObject* category) {
        return [category](const std::string& text) {
            if (PyErr_WarnEx(category, text.c_str(), 1) < 0)
                throw py::error_already_set();
        };
    };
    xGEMS::set_failure_notifier(showAs(warningClass("FailureWarning",
        "A calculation failed or gave a result that is not fully trusted. GEMS3K shows its report; set_failure_report sets the limit.")));
    xGEMS::set_table_notifier(showAs(warningClass("TableWarning",
        "T or P is outside the exported table; ThermoFun calculates the properties. Shown once; set_table_warning switches it.")));
    xGEMS::set_floor_notifier(showAs(warningClass("FloorWarning",
        "Elements have less material than the Optima floor amount allows. Shown once; set_floor_warning switches it.")));
    exportChemicalEngine(m);
    exportChemicalEngineMaps(m);
    exportMaterial(m);
}
