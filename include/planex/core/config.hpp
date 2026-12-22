// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <map>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace planex2d {

    struct Vertex;
    struct PrimitiveEdge;
    template <class S, class P>
    struct Curve;

    // chains of short edges become splines
    struct SplineFit {
        bool enabled = false;
        // only edges shorter than this form a chain; none: 1/20 of the length of the loop or open wire the edge lies in
        std::optional<double> max_edge_length;
        // the largest turn between neighboring edges of a chain, in degrees
        double max_edge_angle = 30.0;
        // the largest distance of the spline from its chain; none: 1e-4 of the diagonal of what is fitted
        std::optional<double> tol;
        // edges shorter than this do not end a chain by their direction; none: 1e-4 of the diagonal of what is fitted
        std::optional<double> ignore_edges_smaller;
    };

    // chains of at least three short edges become arcs; the options as SplineFit's
    struct ArcFit {
        bool enabled = false;
        // none: no limit
        std::optional<double> max_edge_length;
        double max_edge_angle = 60.0;
        std::optional<double> tol;
        std::optional<double> ignore_edges_smaller;
    };

    // how a spline interpolates its points: knots averaged from the parameters (The NURBS Book), clamped with a knot at
    // every point as OCC's Geom2dAPI_Interpolate (netgen's splines), or the quintic
    enum class SplineStyle { Averaged, Clamped, Quintic };

    struct Cleanup {
        // lines and arcs no longer than this are removed; 1e-7 is OCC's Precision::Confusion()
        double remove_edges_smaller = 1e-7;
        // gaps between ends up to this are closed
        double close_gaps_smaller = 1e-7;
        // the edges that touch no other edge at either end are removed
        bool remove_free_edges = true;
        // two lines whose common vertex is this close to the line through their far ends become one
        double merge_collinear_closer = 1e-7;
        // faces of less area than this are removed (0: none), or with merge_small_faces_instead united with the
        // face they share the longest boundary with
        double remove_faces_smaller = 0.0;
        bool merge_small_faces_instead = false;
        // holes of less area than this are filled, a hole with a face in it never (0: none)
        double remove_holes_smaller = 0.0;
        // parts of a face no wider than this go to the face beside them, gaps that narrow inside a face are filled (0: none)
        double merge_slivers_thinner = 0.0;

        bool IsDefeaturing() const { return merge_slivers_thinner > 0.0 || remove_holes_smaller > 0.0 || remove_faces_smaller > 0.0; }
    };

    // the relations auto constraints find where they hold to rounding, each on or off; named_helpers: the drawing helpers
    // a call names (parallel=, tangent=, a to target, ...) become their constraints
    struct AutoConstraint {
        bool coincident = true, tangent = true, concentric = true, point_on_curve = true;
        bool horizontal = false, vertical = false, perpendicular = false, parallel = false;
        bool equal_radius = false, equal_length = false, collinear = false, midpoint = false, symmetric = false, pitch_circle = false;
        bool named_helpers = true;
    };
    inline constexpr std::pair<const char *, bool AutoConstraint::*> autoConstraintKeys[] = {
        {"coincident", &AutoConstraint::coincident},       {"tangent", &AutoConstraint::tangent},
        {"concentric", &AutoConstraint::concentric},       {"point_on_curve", &AutoConstraint::point_on_curve},
        {"horizontal", &AutoConstraint::horizontal},       {"vertical", &AutoConstraint::vertical},
        {"perpendicular", &AutoConstraint::perpendicular}, {"parallel", &AutoConstraint::parallel},
        {"equal_radius", &AutoConstraint::equal_radius},   {"equal_length", &AutoConstraint::equal_length},
        {"collinear", &AutoConstraint::collinear},         {"midpoint", &AutoConstraint::midpoint},
        {"symmetric", &AutoConstraint::symmetric},         {"pitch_circle", &AutoConstraint::pitch_circle},
        {"named_helpers", &AutoConstraint::named_helpers}};

    // the tessellation of planex's 3D views, netgen's two values and defaults: the chord error, relative as netgen
    // takes it, and the most an edge segment turns, in degrees
    struct Tessellation {
        double deflection = 0.01;
        double angle = 28.65;
    };

}

namespace planex2d::config {

    // the spline fit through pts within tol of the chain, with the end tangents if given: the OCC integration's, which
    // sets it when it loads; none without it
    using SplineFitter = std::optional<Curve<double, Vertex>> (*)(std::span<const PrimitiveEdge>, const std::vector<Vertex> &, double,
                                                                 const std::optional<Vertex> &, const std::optional<Vertex> &);

    struct State {
        // Tol(S) = k * eps * S, S the largest coordinate magnitude involved
        double eps = 1e-15;
        double k = 10.0;
        // max deviation of a spline's arc approximation, relative to the diagonal of its points' bounding box
        double spline_tol = 1e-6;
        // the style of a spline drawn without style=
        SplineStyle spline_style = SplineStyle::Quintic;
        // the most edges a notebook picture of an object draws; above it the object shows its text repr
        int max_preview_edges = 5000;
        // the most edges a notebook picture of a px3.Shape draws (an isometric drawing); above it the part shows its text repr
        int max_preview_edges_3d = 200;
        // constraint solver: solved when every residual is below solve_tol * the size of the geometry
        double solve_tol = 1e-12;
        // singular values of the constraints' Jacobian below rank_tol * the largest count as zero
        double rank_tol = 1e-9;
        // constraint solver: the most damped Gauss-Newton steps for one group of constraints
        size_t solve_max_iterations = 200;
        // a constraint sketch warns when a small change of its dimensions can move its geometry more than this many
        // times as much (nearly singular)
        double sensitivity_warning = 1e3;
        // a line shorter than this times the sketch's size has no direction for the branch check of a constraint sketch
        double branch_check_min_length = 1e-6;
        // two axis systems are the same (operands of a boolean, parts of one shape, a sketch's export at the xy plane)
        // when their origins are this close and their normals and x directions this many radians apart: OCC's
        // Precision::Confusion() and Precision::Angular()
        double axes_distance = 1e-7;
        double axes_angle = 1e-12;
        // receives the warnings instead of std::cerr when set; may throw
        void (*warning_handler)(const std::string &) = nullptr;
        // a new constraint sketch's auto_constraint= when it is not given, and the relations auto_constraint=True finds
        bool auto_constraint = true;
        AutoConstraint auto_constraint_options;
        // defaults of the OCC exports, overridden by their arguments
        ArcFit arc_fit;
        SplineFit spline_fit;
        Cleanup cleanup;
        // defaults of the board readers: sizes no board is made with, 10 um, and arcs fitted within them
        ArcFit pcb_arc_fit{.enabled = true, .tol = 1e-5, .ignore_edges_smaller = 1e-5};
        SplineFit pcb_spline_fit;
        Cleanup pcb_cleanup{.remove_edges_smaller = 1e-5, .close_gaps_smaller = 1e-5, .merge_collinear_closer = 1e-5,
                            .remove_faces_smaller = 5e-8, .merge_small_faces_instead = true, .remove_holes_smaller = 2e-9,
                            .merge_slivers_thinner = 1e-5};
        // on: px3's Booleans, Glue, Split, Trim and Pocket split the parts' faces on one plane, cylinder, cone, sphere, torus
        // or free-form surface against each other in planex first, so that OCC has (almost) nothing to intersect there; off:
        // OCC alone
        bool occ_fuse_pre_split = true;
        // on: px3's Booleans, Glue, Split, Trim and Pocket leave out of OCC's intersections the pairs of faces that can meet only
        // along an edge of one of them; off: OCC intersects every pair
        bool occ_fuse_skip_edge_contacts = true;
        // on: the faces of a px3 Boolean's result (Unify, Subtract, Intersect, Split's and Trim's pieces) that lie on one surface
        // and touch are merged into one; off: OCC's faces as they are
        bool occ_fuse_merge_faces = true;
        // on: px3.FromStep, px3.FromBrep, FromIges and FromOCC merge the faces of what they read through OCC that lie on one
        // surface and touch, unless merge_faces= says otherwise; off: the faces as read
        bool merge_faces_on_import = false;
        // on: the own 3D Booleans check their result in full and refuse on its first problem
        bool check_on_3d_booleans = true;
        // on: a free-form face lying as a whole on the plane, cylinder, cone, sphere or torus of a face it meets counts as on that
        // surface (MergeFaces, the merge after px3's Booleans, the pre-split); off: only faces of one description
        bool occ_recognize_analytic_faces = true;
        // on: px3's Booleans and Glue raise where two parts' faces lie almost on one another over most of their area (OCC's
        // intersection fails there without an error); off: OCC alone decides
        bool occ_refuse_nearly_coincident_faces = true;
        // on (a prototype): two solids the check above refuses go through px3's own intersection where it takes every pair of
        // their faces; off: they are refused
        bool occ_planex_intersects_analytic_faces = false;
        // the cleanup px3's Booleans, Glue and Split give the edges no other face holds where they split the faces on one
        // plane in planex first: OCC's 1e-7 for edges, gaps and collinear points
        Cleanup occ_fuse_pre_split_cleanup{.remove_free_edges = false};
        SplineFitter spline_fitter = nullptr;
        // the tessellation of the 3D views (plot3d)
        Tessellation tessellation;
        // on: px3's operations leave the parts they are given as they were: OCC works in its normal mode on planex's copy
        // of them (OCC's own safe mode, SetNonDestructive, loses faces where the parts share edges); off: OCC works on the
        // given parts and may change them (tolerances, curves on faces), for batch work that never reuses them
        bool non_destructive = true;
        // the counters of the auto ids, one per kind ("Sketch", "Shape", "Mirror")
        std::map<std::string, size_t> id_counters;
        // above 0 while a call runs inside the id= wrapper: what it makes takes no number, what it returns is numbered when
        // it ends
        size_t id_pause = 0;
    };

    // every extension module has its own copy of a header's inline variables: the OCC module points state at the core
    // module's when it loads, so both read and set the same settings
    inline State moduleState;
    inline State *state = &moduleState;

}

namespace planex2d {

    // relative to the magnitude S, and at least k * eps: below 1 a length of about 1e-14 is rounding
    inline double Tol(double S) { return config::state->k * config::state->eps * std::max(S, 1.0); }

    // a warning on a worker thread waits here for the thread that started the work, which passes it on after the work: the
    // handler may need Python's lock, which that thread holds while it waits
    inline thread_local std::vector<std::string> *heldWarnings = nullptr;

    // Warning() << "text": to warning_handler, else to std::cerr, when the statement ends
    struct Warning {
        std::ostringstream text;

        template <class T>
        Warning &operator<<(const T &x) {
            text << x;
            return *this;
        }
        // a destructor is noexcept unless declared otherwise; the handler may throw
        ~Warning() noexcept(false) {
            if (heldWarnings)
                heldWarnings->push_back(text.str());
            else if (config::state->warning_handler)
                config::state->warning_handler(text.str());
            else
                std::cerr << "planex warning: " << text.str() << std::endl;
        }
    };

}
