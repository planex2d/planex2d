// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/occfiles.hpp"

#include <stdexcept>

#include <BRepBuilderAPI_Transform.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <IGESControl_Controller.hxx>
#include <IGESControl_Reader.hxx>
#include <IGESControl_Writer.hxx>
#include <IGESData_GlobalSection.hxx>
#include <IGESData_IGESModel.hxx>
#include <Interface_Static.hxx>
#include <STEPControl_Controller.hxx>
#include <Standard_Version.hxx>
#include <gp_Trsf.hxx>

namespace planex2d {

    // a setting of OCC for the whole process: its STEP writer writes in this unit from then on
    std::string SetStepWriteUnit(const std::string &unit) {
        STEPControl_Controller::Init();
        const char *before = Interface_Static::CVal("write.step.unit");
        const std::string was = before ? before : "MM";
        if (!Interface_Static::SetCVal("write.step.unit", unit.c_str()))
            throw std::invalid_argument("WriteStep: OCC does not write STEP files in " + unit);
        return was;
    }

    // what the shape's numbers are multiplied by for the STEP writer, unit in meters: OCC 8's writer takes them as
    // millimetres and converts them into the file's unit, OCC 7's writes them as they are and only names the unit
    double StepWriteScale(double unit) {
#if OCC_VERSION_MAJOR >= 8
        return 1000.0 * unit;
#else
        (void)unit;
        return 1.0;
#endif
    }

    // OCC gives the unit in its own unit, millimetres, though its header says meters
    double IgesMillimetresPerUnit(const std::string &path) {
        IGESControl_Controller::Init();
        IGESControl_Reader reader;
        if (reader.ReadFile(path.c_str()) != IFSelect_RetDone)
            throw std::invalid_argument("FromIges: OCC cannot read " + path + " as an IGES file");
        return reader.IGESModel()->GlobalSection().UnitValue();
    }

    // OCC takes the shape's numbers as millimetres and writes them in the file's unit
    void WriteIgesFile(const TopoDS_Shape &shape, const std::string &path, const std::string &unit, double scale) {
        gp_Trsf t;
        t.SetScale(gp_Pnt(0.0, 0.0, 0.0), scale);
        IGESControl_Controller::Init();
        IGESControl_Writer writer(unit.c_str(), 1);
        writer.AddShape(scale == 1.0 ? shape : BRepBuilderAPI_Transform(shape, t, true).Shape());
        writer.ComputeModel();
        if (!writer.Write(path.c_str()))
            throw std::runtime_error("WriteIges: OCC could not write " + path);
    }

}
