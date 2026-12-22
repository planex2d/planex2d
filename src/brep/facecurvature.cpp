// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/facecurvature.hpp"

#include <cmath>

#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/implicit.hpp"

namespace planex2d {

    namespace {

        // the second form against the normal as a symmetric bilinear form on tangents: from the equation's second derivatives
        // where the surface has one, else from its partials
        struct SecondForm {
            bool isImplicit;
            ssi::Implicit f;
            SurfacePartials s;
            Vector3 normal;

            SecondForm(const SurfaceMap &map, const Vector3 &p, const Vector3 &normal) : isImplicit(!ssi::IsParametric(map)), normal(normal) {
                if (isImplicit)
                    f = ssi::ImplicitOf(map, p);
                else
                    s = Partials(map, ToUV(map, p));
            }
            double Of(const Vector3 &a, const Vector3 &b) const {
                if (isImplicit)
                    return Dot(f.gradient, f.gradient) > 0.0 ? -Dot(a, f.hessian.Times(b)) / Dot(f.gradient, normal) : 0.0;
                const double e = Dot(s.u, s.u), g = Dot(s.u, s.v), h = Dot(s.v, s.v), det = e * h - g * g;
                const auto own = [&](const Vector3 &d) { return Vertex{(Dot(d, s.u) * h - Dot(d, s.v) * g) / det, (e * Dot(d, s.v) - g * Dot(d, s.u)) / det}; };
                const Vertex x = own(a), y = own(b);
                return Dot(normal, s.uu * (x.x * y.x) + s.uv * (x.x * y.y + x.y * y.x) + s.vv * (x.y * y.y));
            }
        };

    }

    double NormalCurvatureAlong(const SurfaceMap &map, const Vector3 &p, const Vector3 &normal, const Vector3 &d) { return SecondForm(map, p, normal).Of(d, d); }

    // the eigenvalues of the form [a b; b c] in a frame of the tangent plane, the first direction at the angle atan2(2 b, a - c) / 2
    FaceCurvature FaceCurvature::At(const SurfaceMap &map, const Vector3 &p, const Vector3 &normal) {
        const SecondForm form(map, p, normal);
        const Vector3 aside = std::abs(normal.x) < 0.5 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0};
        const Vector3 e1 = Normalized(Cross(normal, aside)), e2 = Cross(normal, e1);
        const double a = form.Of(e1, e1), b = form.Of(e1, e2), c = form.Of(e2, e2), half = 0.5 * (a - c), apart = std::sqrt(half * half + b * b);
        const double angle = 0.5 * std::atan2(2.0 * b, a - c);
        const Vector3 d1 = e1 * std::cos(angle) + e2 * std::sin(angle);
        return {0.5 * (a + c) + apart, 0.5 * (a + c) - apart, d1, Cross(normal, d1), normal};
    }

}
