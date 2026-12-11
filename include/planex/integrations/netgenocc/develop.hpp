// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>

#include <GeomAbs_SurfaceType.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax1.hxx>
#include <gp_Pnt2d.hxx>

#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // Exact: the development itself (a cylinder or a cone); HV: h along the origin's circle, then v along the profile;
    // VH: v along the profile, then h along the circle there; H: h developed, v along the axis; V: v developed, h
    // projected onto the circle
    enum class DevelopMode { Exact, HV, VH, H, V };

    class Development {
        public:
            Development(const TopoDS_Face &face, const AxisSystem &plane, const std::optional<Vector3> &origin, std::optional<DevelopMode> mode);

            TopoDS_Shape Developed(const TopoDS_Shape &planar) const;

        private:
            Handle(Geom_Surface) surface;
            GeomAbs_SurfaceType type;
            gp_Ax1 axis;
            AxisSystem plane;
            DevelopMode mode;
            double u0 = 0.0, v0 = 0.0;
            double ch = 0.0, cv = 0.0, mh = 0.0, mv = 0.0;
            double speed = 0.0, vmin = 0.0, vmax = 0.0, apex = 0.0, sine = 1.0, rise = 1.0;
            const char *end = "";

            double Radius(double v) const;
            double Height(double v) const;
            double Along(double v, double s) const;
            double OnHeight(double z) const;
            double Checked(double v) const;
            gp_Pnt2d UV(double h, double v) const;
            bool IsAffine() const { return type == GeomAbs_Cylinder && mode != DevelopMode::V; }
            double FitTolerance(const TopoDS_Shape &planar) const;
            Handle(Geom2d_Curve) AffineImage(const Handle(Geom2d_Curve) &flat, double f, double l) const;
            Handle(Geom2d_Curve) Fitted(const Handle(Geom2d_Curve) &flat, double f, double l, double tol) const;
            std::optional<TopoDS_Edge> OnAxisOrCircle(const Handle(Geom2d_Curve) &onSurface) const;
            TopoDS_Edge DevelopedEdge(const TopoDS_Edge &e, double tol) const;
            TopoDS_Shape DevelopedVertex(const TopoDS_Shape &v) const;
            std::string Past(const char *what) const { return std::string("Develop: the object runs past ") + what + "; move it or give origin="; }
    };

}
