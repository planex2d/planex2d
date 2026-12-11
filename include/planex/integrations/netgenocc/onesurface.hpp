// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include <BRepAdaptor_Surface.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <gp_Ax1.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

namespace planex2d {

    // u' = su u + du, v' = sv v + dv
    struct UVMap {
        double su = 1.0, du = 0.0, sv = 1.0, dv = 0.0;

        gp_Pnt2d Of(const gp_Pnt2d &p) const { return {su * p.X() + du, sv * p.Y() + dv}; }
        bool IsIdentity() const { return su == 1.0 && du == 0.0 && sv == 1.0 && dv == 0.0; }
        bool IsTurnedOver() const { return su * sv < 0.0; }
        Handle(Geom2d_Curve) Mapped(const Handle(Geom2d_Curve) &c, double first, double last) const;
    };

    void ParametersOn(const BRepAdaptor_Surface &s, const gp_Pnt &p, double &u, double &v);
    gp_Pnt2d FootOn(const BRepAdaptor_Surface &s, const gp_Pnt &x);

    bool IsRevolutionSurface(const BRepAdaptor_Surface &s);
    gp_Ax1 RevolutionAxis(const BRepAdaptor_Surface &s);

    UVMap ParameterMap(const BRepAdaptor_Surface &from, const BRepAdaptor_Surface &to);

    std::optional<UVMap> SurfaceMap(const BRepAdaptor_Surface &from, const BRepAdaptor_Surface &to, double size, double tol);
    bool IsSameSurface(const BRepAdaptor_Surface &a, const BRepAdaptor_Surface &b, double size, double tol);
    Handle(Geom_Surface) UntrimmedSurface(const Handle(Geom_Surface) &s);

}
