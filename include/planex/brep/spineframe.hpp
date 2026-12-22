// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/bezier.hpp"
#include "planex/brep/bsplinemap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // how a sweep turns its profile (`SpineFrame`'s second constructor): binormal the constant direction the frame keeps
    // to (direction=, a plane surface's normal, a planar spine's own normal for the keep-angle frame), none along a 3D
    // spine (the rotation-minimising frame); angles the angle law's (fraction of the spine's length, degrees) pairs, none
    // or one pair constant; reach the largest distance of the profile's poles from the spine's start point; guide a curve
    // (on [0, 1]) the profile's anchor, the point of the profile at the guide's start, keeps to: the profile moves in its
    // own plane so that the anchor lies on the guide at every station; normal the profile's plane's normal; from, to the
    // fractions of a whole spine's length this spine runs from and to (a leg of a spine with corners), the angle law's
    // fractions over the whole
    struct SweepFrame {
        std::optional<Vector3> binormal;
        std::vector<std::pair<double, double>> angles;
        double from = 0.0, to = 1.0;
        double reach = 0.0;
        const Curve<double, Vector3> *guide = nullptr;
        Vector3 anchor, normal;
    };

    // the angle law's angle in degrees at the fraction f of the spine's length
    double AngleAt(const std::vector<std::pair<double, double>> &pairs, double f);

    // a loft along a spine: the stations where the spine crosses the sections' planes, V the
    // spine's own parameter from the first station to the last scaled to [0, 1]; the frame a rational quaternion q(V), at
    // each station the section's plane (its normal along the spine), between stations a cubic Hermite with the
    // rotation-minimising rate at both ends, along a circular arc spine its rotation exactly (q linear on each piece);
    // the surface S = O + R(q) L / |q|^2, O the spine, L the sections in the frames at their stations skinned across
    class SpineFrame {
        public:
            // spine on [0, 1]; arcAxis: a circular arc spine's centre and the normal of its plane
            SpineFrame(const Curve<double, Vector3> &spine, const std::optional<Axis> &arcAxis, const std::vector<AxisSystem> &planes, const std::string &call);
            // a sweep: one section, the profile as it lies, carried along the whole spine; the stations halved until the
            // surface is within 5e-8 of the true sweep; At() is the start and the end
            SpineFrame(const Curve<double, Vector3> &spine, const SweepFrame &law, const std::string &call);
            const std::vector<double> &At() const { return at; }
            bool IsSweep() const { return isSweep; }
            // a guided sweep (a guide given): the profile moves along the guide as well
            bool IsGuided() const { return !shifts.empty(); }
            // section k's curve in the frame at its station
            Curve<double, Vector3> Local(const Curve<double, Vector3> &section, size_t k) const;
            // a guided sweep's local net: the profile as it lies plus the move along the guide (a cubic in V on the stations'
            // pieces, the Hermite curve through the moves and their rates), the weights constant along V
            BSplineMap Moved(const Curve<double, Vector3> &section, bool isClosed) const;
            // local: the skin of the local curves at At(); first, last: the end sections' curves, the map's end rows by knowing
            BSplineMap Map(const BSplineMap &local, const Curve<double, Vector3> &first, const Curve<double, Vector3> &last) const;

            // a sweep's profile carried to the end: a direction turned, a point turned about the spine's start and moved to
            // the spine's end
            Vector3 TurnedToEnd(const Vector3 &direction) const;
            Vector3 CarriedToEnd(const Vector3 &point) const;

        private:
            Curve<double, Vector3> Cut(const Curve<double, Vector3> &spine, double from, double to);
            void CheckTurns() const;
            std::string SectionsAbout(size_t piece) const;

            std::string call;
            std::vector<double> at, breaks;
            bool isRational = false, isSweep = false;
            std::vector<Bezier<double>> q0;
            std::vector<Bezier<Vector3>> qv;
            std::vector<Bezier<Homogeneous>> origin;
            std::vector<Bezier<Vector3>> shifts;
            Vector3 shiftEnd;
    };

}
