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
    // A failure report is shown as a Python warning; a warning filter set to "error" raises it
    xGEMS::set_failure_notifier([](const std::string& text) {
        if (PyErr_WarnEx(PyExc_RuntimeWarning, text.c_str(), 1) < 0)
            throw py::error_already_set();
    });
    exportChemicalEngine(m);
    exportChemicalEngineMaps(m);
    exportMaterial(m);
}
