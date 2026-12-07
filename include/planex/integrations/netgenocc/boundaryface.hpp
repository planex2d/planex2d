// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <BRepOffsetAPI_MakeFilling.hxx>
#include <GeomAbs_Shape.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

namespace planex2d {

    struct BoundaryPiece {
        std::vector<TopoDS_Edge> edges;
        std::optional<TopoDS_Face> support;
        GeomAbs_Shape order = GeomAbs_C0;
        std::string what;
    };

    struct FaceCall {
        std::string call;
        std::vector<BoundaryPiece> pieces;
        std::optional<TopoDS_Face> surface;
        std::vector<gp_Pnt> points;
        std::vector<TopoDS_Edge> curves;
        std::optional<double> tol;
    };

    struct FillCheck {
        std::vector<TopoDS_Edge> edges;
        std::optional<TopoDS_Face> tangentTo;
        std::string what;
    };

    double BoundaryTol(const TopoDS_Shape &boundary, const std::optional<double> &tol, double share);
    std::vector<TopoDS_Face> InsideOutlines(const TopoDS_Face &face, const TopoDS_Shape &outline, const std::string &call,
                                            const std::string &argument);
    std::vector<TopoDS_Face> NestedFaces(const gp_Pln &plane, const std::vector<TopoDS_Wire> &loops);
    TopoDS_Edge OnFace(const TopoDS_Edge &edge, const TopoDS_Face &face, double tol, const std::string &what, const std::string &call);
    void SetFillTolerances(BRepOffsetAPI_MakeFilling &fill, double tol, int degree);
    gp_Vec DirectionAt(const TopoDS_Edge &edge, bool atEnd);
    bool MeetAtCorner(const TopoDS_Edge &before, const TopoDS_Edge &after);
    void WarnMisses(const TopoDS_Shape &result, const std::vector<FillCheck> &checks, double tol, const std::string &call);
    TopoDS_Face FilledFace(const std::vector<BoundaryPiece> &pieces, const FaceCall &c, double tol);
    TopoDS_Shape BoundaryFace(const FaceCall &c);

}
