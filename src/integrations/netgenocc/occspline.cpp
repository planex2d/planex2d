// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/occspline.hpp"

#include <TColgp_Array1OfPnt.hxx>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace planex2d {

    Handle(Geom2d_BSplineCurve) MakeBSpline(const BSplineData &b, bool periodic) {
        std::vector<double> u;
        std::vector<int> mult;
        for (double k : b.knots) {
            if (!u.empty() && k == u.back()) {
                ++mult.back();
            } else {
                u.push_back(k);
                mult.push_back(1);
            }
        }
        for (const Vertex &p : b.poles)
            IsFinite("BSpline", {p.x, p.y});
        for (double x : b.knots)
            IsFinite("BSpline knot", {x});
        for (double x : b.weights)
            IsFinite("BSpline weight", {x});
        int n = (int)b.poles.size();
        int nu = (int)u.size();
        // OCC builds nothing sound from these and may crash on them
        if (n < 2 || nu < 2 || b.degree < 1 || (!b.weights.empty() && b.weights.size() != b.poles.size()))
            throw std::invalid_argument("invalid b-spline: " + std::to_string(n) + " poles, " + std::to_string(nu) + " distinct knots, "
                                        "degree " + std::to_string(b.degree) + (b.weights.empty() ? "" : ", " + std::to_string(b.weights.size()) + " weights") +
                                        "; it needs 2 poles and 2 distinct knots at least, degree 1 at least, a weight per pole");
        TColgp_Array1OfPnt2d poles(1, n);
        for (int i = 0; i < n; ++i)
            poles.SetValue(i + 1, gp_Pnt2d(b.poles[i].x, b.poles[i].y));
        TColStd_Array1OfReal knots(1, nu);
        TColStd_Array1OfInteger mults(1, nu);
        for (int i = 0; i < nu; ++i) {
            knots.SetValue(i + 1, u[i]);
            mults.SetValue(i + 1, mult[i]);
        }
        try {
            if (b.weights.empty())
                return new Geom2d_BSplineCurve(poles, knots, mults, b.degree, periodic);
            TColStd_Array1OfReal weights(1, n);
            for (int i = 0; i < n; ++i)
                weights.SetValue(i + 1, b.weights[i]);
            return new Geom2d_BSplineCurve(poles, weights, knots, mults, b.degree, periodic);
        } catch (const Standard_Failure &f) {
            throw std::invalid_argument(std::string("invalid b-spline: ") + f.GetMessageString());
        }
    }

    // an OCC curve as planex's, a periodic one in its clamped form on the same parameters
    Curve<double, Vertex> CurveOf(const Handle(Geom2d_BSplineCurve) &occ) {
        Handle(Geom2d_BSplineCurve) c = occ;
        if (c->IsPeriodic()) {
            c = Handle(Geom2d_BSplineCurve)::DownCast(occ->Copy());
            c->SetNotPeriodic();
        }
        Curve<double, Vertex> f;
        f.degree = (size_t)c->Degree();
        for (int i = 1; i <= c->NbKnots(); ++i)
            f.knots.insert(f.knots.end(), (size_t)c->Multiplicity(i), c->Knot(i));
        for (int i = 1; i <= c->NbPoles(); ++i) {
            f.poles.push_back({c->Pole(i).X(), c->Pole(i).Y()});
            if (c->IsRational())
                f.weights.push_back(c->Weight(i));
        }
        return f;
    }

    // a closed curve becomes OCC's periodic one: OCC keeps a period's poles and knots, the first knot's multiplicity again
    // at the end; pole 1 is the curve's pole (that multiplicity - 1), as BSplineCurve wraps it
    Handle(Geom_BSplineCurve) OccCurveOf(const Curve<double, Vector3> &c) {
        const size_t p = c.degree;
        const size_t n = c.closed ? c.poles.size() - p : c.poles.size();
        const size_t from = c.closed ? p : 0;
        const size_t first = c.closed ? (size_t)std::count(c.knots.begin() + (long)p, c.knots.begin() + (long)(p + n), c.knots[p]) : 0;
        const size_t to = c.closed ? p + n + first : c.knots.size();
        std::vector<double> u;
        std::vector<int> mult;
        for (size_t k = from; k < to; ++k)
            if (!u.empty() && c.knots[k] == u.back())
                ++mult.back();
            else {
                u.push_back(c.knots[k]);
                mult.push_back(1);
            }
        const size_t shift = c.closed ? first - 1 : 0;
        TColgp_Array1OfPnt poles(1, (int)n);
        TColStd_Array1OfReal weights(1, (int)n);
        for (size_t i = 0; i < n; ++i) {
            const Vector3 &q = c.poles[i + shift];
            poles.SetValue((int)i + 1, gp_Pnt(q.x, q.y, q.z));
            weights.SetValue((int)i + 1, c.weights.empty() ? 1.0 : c.weights[i + shift]);
        }
        TColStd_Array1OfReal knots(1, (int)u.size());
        TColStd_Array1OfInteger mults(1, (int)u.size());
        for (size_t i = 0; i < u.size(); ++i) {
            knots.SetValue((int)i + 1, u[i]);
            mults.SetValue((int)i + 1, mult[i]);
        }
        if (c.weights.empty())
            return new Geom_BSplineCurve(poles, knots, mults, (int)p, c.closed);
        return new Geom_BSplineCurve(poles, weights, knots, mults, (int)p, c.closed);
    }

    // a periodic curve wrapped as PoleCurve keeps one: its knots run on past the period, its poles from OCC's pole
    // (degree + 1 - the first knot's multiplicity) on
    Curve<double, Vector3> CurveOf(const Handle(Geom_BSplineCurve) &occ) {
        Curve<double, Vector3> c;
        c.degree = (size_t)occ->Degree();
        c.closed = occ->IsPeriodic();
        std::vector<double> knots;
        for (int i = 1; i <= occ->NbKnots(); ++i)
            knots.insert(knots.end(), (size_t)occ->Multiplicity(i), occ->Knot(i));
        const long n = occ->NbPoles(), p = (long)c.degree;
        const auto pole = [&](long i) { return Vector3{occ->Pole((int)i + 1).X(), occ->Pole((int)i + 1).Y(), occ->Pole((int)i + 1).Z()}; };
        if (!c.closed) {
            c.knots = knots;
            for (long i = 0; i < n; ++i) {
                c.poles.push_back(pole(i));
                if (occ->IsRational())
                    c.weights.push_back(occ->Weight((int)i + 1));
            }
            return c;
        }
        const double period = knots.back() - knots.front();
        const long shift = p + 1 - occ->Multiplicity(1);
        const auto wrap = [&](long j) { return ((j % n) + n) % n; };
        for (long j = -p; j <= n + p; ++j)
            c.knots.push_back(knots[(size_t)wrap(j)] + (double)((j - wrap(j)) / n) * period);
        for (long j = -p; j < n; ++j) {
            c.poles.push_back(pole(wrap(j + shift)));
            if (occ->IsRational())
                c.weights.push_back(occ->Weight((int)wrap(j + shift) + 1));
        }
        return c;
    }

}
