// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>

#include <TopoDS_Shape.hxx>

namespace planex2d {

    std::string SetStepWriteUnit(const std::string &unit);
    double StepWriteScale(double unit);
    double IgesMillimetresPerUnit(const std::string &path);
    void WriteIgesFile(const TopoDS_Shape &shape, const std::string &path, const std::string &unit, double scale);

}
