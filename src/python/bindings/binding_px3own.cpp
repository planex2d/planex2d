// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding.hpp"
#include "bindingargs.hpp"
#include "bindingdocs.hpp"
#include "bindingprimitives3.hpp"
#include "bindingprops.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/cutcurves3d.hpp"
#include "planex/brep/develop3d.hpp"
#include "planex/brep/curves3d.hpp"
#include "planex/brep/combined3d.hpp"
#include "planex/brep/curvefeatures3d.hpp"
#include "planex/brep/fillet3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/hole3d.hpp"
#include "planex/brep/drawncurves.hpp"
#include "planex/brep/edgecontinuity.hpp"
#include "planex/brep/facecurvature.hpp"
#include "planex/brep/joined3d.hpp"
#include "planex/brep/offset3d.hpp"
#include "planex/brep/part3d.hpp"
#include "planex/brep/prism3d.hpp"
#include "planex/brep/removefaces3d.hpp"
#include "planex/brep/reference3d.hpp"
#include "planex/brep/rounding3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/shapemesh.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/core/centres.hpp"
#include "planex/core/timer.hpp"

namespace {

    template <Kind3d K>
    struct PartView {
        static constexpr const char *word = K == Kind3d::Solid ? "solid" : K == Kind3d::Face ? "face" : K == Kind3d::Edge ? "edge" : "vertex";
        Part3d *body = nullptr;
        uint32_t i = 0;

        const Part3d &Body() const {
            if (i >= body->Count(K))
                throw py::index_error(std::string("this ") + word + " is no longer in its part");
            return *body;
        }
        Properties Props() const { return Body().Props(K, i); }
        void SetProps(Properties p) {
            Body();
            body->SetProps(K, i, std::move(p));
        }
    };

    [[noreturn]] void NotOwnYet(const std::string &what) {
        PyErr_SetString(PyExc_NotImplementedError, (what + " is not on px3's own kernel yet").c_str());
        throw py::error_already_set();
    }

    using EdgeRef = PartView<Kind3d::Edge>;

    // a part's curve as a section, spine or guide: an edge of a part, or a list of them along the chain
    bool IsChain(const py::handle &x) {
        if (py::isinstance<EdgeRef>(x))
            return true;
        if ((!py::isinstance<py::list>(x) && !py::isinstance<py::tuple>(x)) || py::len(x) == 0)
            return false;
        for (const py::handle e : x)
            if (!py::isinstance<EdgeRef>(e))
                return false;
        return true;
    }

    template <Kind3d K>
    py::list AllViews(const py::object &body);

    // a part here, px3.Part's body, netgen's shape or a planex Face or Shape as a part; none for anything else
    std::optional<Part3d> PartGiven(const py::handle &x) {
        const py::object given = py::hasattr(x, "_shape3") ? py::object(x.attr("_shape3")) : py::reinterpret_borrow<py::object>(x);
        if (py::isinstance<Part3d>(given))
            return given.cast<const Part3d &>();
        Shape3d shape;
        if (occHooks->shape3d(given, shape))
            return Part3d(std::move(shape), "");
        if (!IsA<Face>(given) && !IsA<Shape>(given))
            return std::nullopt;
        ShapeList shapes;
        AddShapes(given, shapes);
        for (const Shape &s : shapes)
            for (const Face &f : s.Faces()) {
                Shape3d flat = PlanarFill(f.Loops(), "px3");
                flat.SetFaceProps(0, f.Props());
                shape.Add(std::move(flat));
            }
        return Part3d(std::move(shape), "");
    }

    // an argument for the own kernel: px3.Part's body; netgen's face and curves as the views of them, its other shapes as a
    // part; lists, tuples and selections item by item; anything else as it is
    py::object Given(const py::object &x) {
        if (py::hasattr(x, "_shape3"))
            return x.attr("_shape3");
        if (py::isinstance<Part3d>(x) || py::isinstance<PartView<Kind3d::Solid>>(x) || py::isinstance<PartView<Kind3d::Face>>(x) || py::isinstance<EdgeRef>(x) ||
            py::isinstance<PartView<Kind3d::Vertex>>(x))
            return x;
        Shape3d shape;
        if (occHooks->shape3d(x, shape)) {
            const bool isFace = shape.Solids().empty() && shape.Faces().size() == 1, isCurve = shape.Faces().empty() && !shape.Edges().empty();
            const bool isPoint = shape.Edges().empty() && shape.Vertices().size() == 1;
            if (isPoint)
                return Tuple3(shape.Vertices()[0].point);
            const py::object part = py::cast(Part3d(std::move(shape), ""));
            const py::list views = isFace ? AllViews<Kind3d::Face>(part) : isCurve ? AllViews<Kind3d::Edge>(part) : py::list();
            return py::len(views) == 1 ? py::object(views[0]) : isCurve ? py::object(views) : part;
        }
        const bool isTuple = py::isinstance<py::tuple>(x);
        if (!isTuple && !py::isinstance<py::list>(x) && !py::hasattr(x, "_items"))
            return x;
        py::list out;
        for (const py::handle item : x)
            out.append(Given(py::reinterpret_borrow<py::object>(item)));
        return isTuple ? py::object(py::tuple(out)) : py::object(out);
    }

    // a section as (edges, the points its spline runs through between its ends)
    bool IsCutChain(const py::handle &x) {
        return py::isinstance<py::tuple>(x) && py::len(x) == 2 && IsChain(x[py::int_(0)]) && py::isinstance<py::list>(x[py::int_(1)]);
    }

    std::vector<Vector3> PointsArg(const py::handle &x) {
        std::vector<Vector3> out;
        for (const std::array<double, 3> &p : x.cast<std::vector<std::array<double, 3>>>())
            out.push_back({p[0], p[1], p[2]});
        return out;
    }

    std::vector<EdgeRef> ChainOf(const py::handle &x) {
        if (py::isinstance<EdgeRef>(x))
            return {x.cast<EdgeRef>()};
        return x.cast<std::vector<EdgeRef>>();
    }

    // the curves in the order they meet, by their shared end points, in the first one's direction, each turned where it runs
    // the other way; none where they make no single chain
    std::optional<std::vector<Curve<double, Vector3>>> EndToEnd(std::vector<Curve<double, Vector3>> cs) {
        std::vector<Curve<double, Vector3>> ahead{std::move(cs.front())}, before;
        std::vector<bool> isUsed(cs.size(), false);
        isUsed[0] = true;
        const auto next = [&](const Vector3 &end, bool isAhead) -> std::optional<Curve<double, Vector3>> {
            for (const bool isTurned : {false, true})
                for (size_t k = 0; k < cs.size(); ++k)
                    if (!isUsed[k] && (isAhead != isTurned ? cs[k].poles.front() : cs[k].poles.back()) == end) {
                        isUsed[k] = true;
                        return isTurned ? cs[k].Reversed() : std::move(cs[k]);
                    }
            return std::nullopt;
        };
        while (std::optional<Curve<double, Vector3>> c = next(ahead.back().poles.back(), true))
            ahead.push_back(*std::move(c));
        while (std::optional<Curve<double, Vector3>> c = next((before.empty() ? ahead.front() : before.back()).poles.front(), false))
            before.push_back(*std::move(c));
        if (ahead.size() + before.size() != cs.size())
            return std::nullopt;
        std::reverse(before.begin(), before.end());
        before.insert(before.end(), std::make_move_iterator(ahead.begin()), std::make_move_iterator(ahead.end()));
        return before;
    }

    // each edge's curve as NURBS in its own direction, the edges in any order; a single spline in one piece between the points cutAt (its through
    // points), so a guide may cross a section there; the pieces end at those points exactly; the edges meet end to end
    std::vector<Curve<double, Vector3>> ChainCurves(const py::handle &x, const std::vector<Vector3> &cutAt, const std::string &call) {
        const std::vector<EdgeRef> chain = ChainOf(x);
        std::vector<Curve<double, Vector3>> cs;
        std::vector<size_t> of;
        for (size_t k = 0; k < chain.size(); ++k) {
            const Shape3d &s = chain[k].Body().Shape();
            const Edge3d &e = s.Edges()[chain[k].i];
            if (const FreeSpline3d *spline = std::get_if<FreeSpline3d>(&e.curve)) {
                std::vector<std::pair<double, Vector3>> cuts{{spline->curve.First(), s.Vertices()[e.start].point}};
                for (const Vector3 &q : cutAt)
                    cuts.push_back({spline->NearestParameter(q), q});
                std::sort(cuts.begin(), cuts.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
                cuts.push_back({spline->curve.Last(), s.Vertices()[e.end].point});
                for (size_t c = 0; c + 1 < cuts.size(); ++c) {
                    Curve<double, Vector3> piece = cuts.size() == 2 ? spline->curve : spline->curve.Segment(cuts[c].first, cuts[c + 1].first);
                    piece.poles.front() = cuts[c].second;
                    piece.poles.back() = cuts[c + 1].second;
                    cs.push_back(std::move(piece));
                }
            } else if (const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, {s.Vertices()[e.start].point, s.Vertices()[e.end].point}))
                cs.push_back(*c);
            else
                NotOwnYet("px3." + call + " along a part curve on a fillet's surface");
            of.resize(cs.size(), k);
        }
        if (std::optional<std::vector<Curve<double, Vector3>>> ordered = EndToEnd(cs))
            return *std::move(ordered);
        size_t k = 1;
        while (cs[k].poles.front() == cs[k - 1].poles.back())
            ++k;
        throw py::value_error(call + ": " + chain[of[k]].Body().IdAt(Kind3d::Edge, chain[of[k]].i) + " does not start where " +
                              chain[of[k - 1]].Body().IdAt(Kind3d::Edge, chain[of[k - 1]].i) + " ends; the curves make no single chain end to end");
    }

    // a guide's through point q a knot of full multiplicity whose pole is q, as `Ruling::Crossings` reads a guide's own
    // through point: a knot already there (to the rounding of the projection) is used, else one is inserted; the curve is
    // unchanged by the insertion
    void ThroughKnot(Curve<double, Vector3> &c, const Vector3 &q) {
        double u = c.Project(q, c.First(), c.Last());
        for (const double t : c.knots)
            if (std::abs(t - u) <= Tol(std::abs(u)))
                u = t;
        while ((size_t)std::count(c.knots.begin(), c.knots.end(), u) < c.degree)
            InsertKnot(c.knots, c.poles, c.degree, u);
        c.poles[(size_t)(std::find(c.knots.begin(), c.knots.end(), u) - c.knots.begin()) - 1] = q;
    }

    // a guide as one curve on [0, 1], with the through points on the sections' planes made knots
    // a guide's end that is a planar section's vertex (on the section's plane, the same point in its plane coordinates)
    // takes the vertex as the loft makes it from them, so the two are one point by knowing (a turned plane's round trip
    // changes last bits)
    Curve<double, Vector3> OnSectionVertices(Curve<double, Vector3> c, const std::vector<LoftSection> &sections) {
        for (Vector3 *end : {&c.poles.front(), &c.poles.back()})
            for (const LoftSection &s : sections)
                if (const Wire *w = std::get_if<Wire>(&s); w && w->Axes().IsOn(*end)) {
                    const AxisSystem plane = w->Axes();
                    const Vertex at = plane.ToHV(*end);
                    for (const Edge &e : w->Edges())
                        for (const Vertex &v : {StartOf(e), EndOf(e)})
                            if (v.x == at.x && v.y == at.y)
                                *end = plane.ToXYZ(v);
                }
        return c;
    }

    Curve<double, Vector3> GuideCurve(const py::handle &g, const std::vector<LoftSection> &sections) {
        const bool isCut = IsCutChain(g);
        Curve<double, Vector3> c = JoinedCurveOf(ChainCurves(isCut ? g[py::int_(0)] : g, {}, "MultiSections"));
        if (!isCut)
            return c;
        for (const Vector3 &q : PointsArg(g[py::int_(1)]))
            for (const LoftSection &s : sections)
                if (std::holds_alternative<Wire>(s) && std::get<Wire>(s).Axes().IsOn(q))
                    ThroughKnot(c, q);
        return c;
    }

    // a part's curves lying in a plane as a planex Wire on it: a section of the loft; one in no plane is refused
    Wire PlanarWireOf(const py::handle &x, const std::vector<Vector3> &cutAt, const std::string &call) {
        const std::vector<Curve<double, Vector3>> cs = ChainCurves(x, cutAt, call);
        const std::optional<AxisSystem> plane = PlaneOfCurves(cs);
        if (!plane) {
            const EdgeRef first = ChainOf(x)[0];
            throw py::value_error(call + ": the part curve " + first.Body().IdAt(Kind3d::Edge, first.i) +
                                  " lies in no plane (its poles are not coplanar); a section is a planar curve: give one that lies in a plane");
        }
        return WireOn(*plane, cs);
    }

    // planex Faces (their outer loop on their plane; isSolid set), Wires on their plane, part curves in a plane, points (x, y, z)
    // isSolid: asked for (closed curves then bound faces, turned as a face's loop) or, on return, given by a face among the sections
    std::vector<Face> ProfileFaces(const py::object &x, const std::string &call);

    std::vector<LoftSection> LoftSectionsArg(const py::list &sections, bool &isSolid) {
        std::vector<LoftSection> given;
        const auto curve = [&, isAsked = isSolid](Wire w) {
            if (!isAsked)
                return w;
            if (!w.IsClosed())
                throw py::value_error("MultiSections: section " + std::to_string(given.size() + 1) + " is open and bounds no face; give closed ones, or solid=False");
            const auto axes = w.Axes();
            Wire loop = Face(std::move(w)).Loops()[0];
            loop.SetAxes(axes);
            return loop;
        };
        const auto isFlat = [](const py::handle &x) {
            return IsA<Face>(x) || IsA<Shape>(x) || py::isinstance<PartView<Kind3d::Face>>(x) ||
                   (py::isinstance<Part3d>(x) && x.cast<const Part3d &>().Count(Kind3d::Face) > 0);
        };
        for (const py::handle &section : py::list(Given(sections))) {
            const bool isCurve = py::isinstance<Part3d>(section) && section.cast<const Part3d &>().Count(Kind3d::Face) == 0;
            const py::object x = isCurve ? py::object(AllViews<Kind3d::Edge>(py::reinterpret_borrow<py::object>(section))) : py::reinterpret_borrow<py::object>(section);
            if (isFlat(x)) {
                const std::vector<Face> faces = ProfileFaces(x, "MultiSections");
                if (faces.size() != 1)
                    throw py::value_error("MultiSections: section " + std::to_string(given.size() + 1) + " has " + std::to_string(faces.size()) + " faces; give one");
                const Face &f = faces[0];
                if (f.Loops().size() != 1)
                    throw py::value_error("MultiSections: a section with holes is not built yet on px3's own kernel");
                Wire w = f.Loops()[0];
                w.SetAxes(f.Axes());
                given.push_back(std::move(w));
                isSolid = true;
            } else if (IsA<Wire>(x))
                given.push_back(curve(x.cast<Wire>()));
            else if (IsChain(x))
                given.push_back(curve(PlanarWireOf(x, {}, "MultiSections")));
            else if (IsCutChain(x))
                given.push_back(curve(PlanarWireOf(x[py::int_(0)], PointsArg(x[py::int_(1)]), "MultiSections")));
            else
                given.push_back(*XYZArg(x, "MultiSections(sections)"));
        }
        return given;
    }

    // a face of a px3 part, or (shape, face index) of a px3 shape: its support for a blend
    LoftEnd BlendFaceArg(const py::handle &h, size_t order, const std::string &call) {
        // several faces (a list or a selection, from any shapes): each segment of the curve takes the one it lies on
        const bool isOne = py::isinstance<PartView<Kind3d::Face>>(h) || (py::isinstance<py::tuple>(h) && py::len(h) == 2 && py::isinstance<Shape3d>(h[py::int_(0)]));
        if (!isOne && py::isinstance<py::iterable>(h) && !py::isinstance<py::str>(h)) {
            std::vector<LoftEnd> faces;
            for (const py::handle &x : h)
                faces.push_back(BlendFaceArg(x, order, call));
            if (faces.empty())
                throw py::value_error(call + ": the list of faces is empty");
            if (faces.size() == 1)
                return faces[0];
            LoftEnd out = faces[0];
            out.face = "the faces given";
            for (const LoftEnd &f : faces)
                out.tolerance = std::max(out.tolerance, f.tolerance);
            out.choices = std::move(faces);
            return out;
        }
        if (py::isinstance<PartView<Kind3d::Face>>(h)) {
            const PartView<Kind3d::Face> &v = h.cast<const PartView<Kind3d::Face> &>();
            const Face3d &f = v.Body().Shape().Faces().at(v.i);
            LoftEnd out{order, f.Map(), 1.0, "Face." + std::to_string(v.i + 1), f.Tolerance()};
            out.bounded = f;
            return out;
        }
        if (!py::isinstance<py::tuple>(h) || py::len(h) != 2 || !py::isinstance<Shape3d>(h[py::int_(0)]))
            throw py::type_error(call + ": the face is a face of a px3.Shape, e.g. part.faces.Max(px.z)");
        const Face3d &f = h[py::int_(0)].cast<const Shape3d &>().Faces().at(h[py::int_(1)].cast<size_t>());
        LoftEnd out{order, f.Map(), 1.0, "face " + std::to_string(h[py::int_(1)].cast<size_t>()), f.Tolerance()};
        out.bounded = f;
        return out;
    }

    // a blend's or a fill's piece as `Given`; (edges, continuity): the face each edge bounds in its own part, one each
    py::tuple PieceGiven(const py::handle &x, const std::string &call) {
        const py::tuple piece = Given(py::reinterpret_borrow<py::object>(x));
        if (piece.size() != 2 || !py::isinstance<sketch::Kind>(piece[1]))
            return piece;
        if (!IsChain(piece[0]))
            throw py::value_error(call + ": a continuity without a face needs edges of a px3.Shape that bound one face each; give the face: (curve, face, continuity)");
        py::list faces;
        for (const EdgeRef &e : ChainOf(piece[0])) {
            const std::vector<uint32_t> held = e.Body().Around(Kind3d::Edge, e.i);
            if (held.size() != 1)
                throw py::value_error(call + ": Edge." + std::to_string(e.i + 1) + " bounds " + std::to_string(held.size()) + " faces; give the face: (edge, face, continuity)");
            faces.append(py::cast(PartView<Kind3d::Face>{e.body, held.front()}));
        }
        return py::make_tuple(piece[0], faces, piece[1]);
    }

    // trim=True: the shape of the piece's face and the face's index in it
    std::pair<Shape3d, uint32_t> TrimSupportArg(const py::tuple &piece, const std::string &call) {
        if (piece.size() < 2)
            throw py::value_error(call + "(trim=True): the curve has no face to trim; give (curve, face) for it or trim=False");
        if (py::isinstance<PartView<Kind3d::Face>>(piece[1])) {
            const PartView<Kind3d::Face> &v = piece[1].cast<const PartView<Kind3d::Face> &>();
            return {v.Body().Shape(), (uint32_t)v.i};
        }
        return {piece[1][py::int_(0)].cast<Shape3d>(), piece[1][py::int_(1)].cast<uint32_t>()};
    }

    // a curve (a planex Wire, or a part's spline edges: a curve in space), (curve, face) tangent to the face, or
    // (curve, face, continuity) px.Coincident, px.Tangent or px.Curvature
    BlendCurve BlendCurveArg(const py::tuple &piece, const std::string &call) {
        const bool isSpace = !piece.empty() && (py::isinstance<PartView<Kind3d::Edge>>(piece[0]) || (!IsA<Wire>(piece[0]) && py::isinstance<py::iterable>(piece[0])));
        if (piece.empty() || piece.size() > 3 || !(isSpace || IsA<Wire>(piece[0])))
            throw py::type_error(call + ": a planex Wire or a part's spline edges, (curve, face) or (curve, face, continuity) as a piece on px3's own kernel, not " +
                                 py::repr(piece).cast<std::string>());
        BlendCurve side;
        if (isSpace)
            side.curve = Chain3{ChainCurves(piece[0], {}, call)};
        else
            side.curve = piece[0].cast<Wire>();
        if (piece.size() == 1)
            return side;
        size_t order = 1;
        if (piece.size() == 3) {
            const std::optional<Continuity> c = PropagationOf(piece[2], call + "(continuity)");
            if (!c)
                throw py::type_error(call + ": the continuity is px.Coincident, px.Tangent or px.Curvature");
            order = *c == Continuity::Point ? 0 : *c == Continuity::Tangent ? 1 : 2;
        }
        side.end = BlendFaceArg(piece[1], order, call);
        return side;
    }

    // a boundary piece as a 3D curve: (degree, knots, poles, weights)
    Curve<double, Vector3> PieceArg(const py::handle &h) {
        const py::tuple t = h.cast<py::tuple>();
        Curve<double, Vector3> c;
        c.degree = t[0].cast<size_t>();
        c.knots = t[1].cast<std::vector<double>>();
        for (const std::array<double, 3> &p : t[2].cast<std::vector<std::array<double, 3>>>())
            c.poles.push_back({p[0], p[1], p[2]});
        c.weights = t[3].cast<std::vector<double>>();
        return c;
    }

    // surface=: a shape of one face, or (shape, face index)
    Shape3d FaceShape(const py::object &surface) {
        if (py::isinstance<PartView<Kind3d::Face>>(surface)) {
            const PartView<Kind3d::Face> &face = surface.cast<const PartView<Kind3d::Face> &>();
            return ShellsOf(face.Body().Shape(), {face.i});
        }
        if (const std::optional<Part3d> part = PartGiven(surface)) {
            if (part->Count(Kind3d::Face) != 1)
                throw py::value_error("Face(surface=): the shape has " + std::to_string(part->Count(Kind3d::Face)) + " faces; give one face");
            return part->Shape();
        }
        if (!py::isinstance<py::tuple>(surface))
            return surface.cast<Shape3d>();
        const py::tuple t = surface.cast<py::tuple>();
        const Shape3d shape = t[0].cast<Shape3d>();
        std::vector<bool> isOff(shape.Faces().size(), true);
        isOff.at(t[1].cast<size_t>()) = false;
        return Shape3dBuilder(shape, "Face", isOff).Build();
    }

    // part curves run each their own way: piece k is turned to start where the one before it ends, the first to end where the
    // second starts, by the shared corner's point to the last bit (curves meet at one named point); the rest as given
    void Oriented(std::vector<Curve<double, Vector3>> &pieces) {
        if (pieces.size() > 1 && !(pieces[0].poles.back() == pieces[1].poles.front()) && !(pieces[0].poles.back() == pieces[1].poles.back()) &&
            (pieces[0].poles.front() == pieces[1].poles.front() || pieces[0].poles.front() == pieces[1].poles.back()))
            pieces[0] = pieces[0].Reversed();
        for (size_t k = 1; k < pieces.size(); ++k)
            if (!(pieces[k - 1].poles.back() == pieces[k].poles.front()) && pieces[k - 1].poles.back() == pieces[k].poles.back())
                pieces[k] = pieces[k].Reversed();
    }

    // the face of a fill's piece given as (edges, face) tangent to it or (edges, face, continuity)
    LoftEnd FillSupportArg(const py::tuple &piece) {
        size_t order = 1;
        if (piece.size() == 3) {
            const std::optional<Continuity> c = PropagationOf(piece[2], "Face(continuity)");
            if (!c)
                throw py::type_error("Face: the continuity is px.Coincident, px.Tangent or px.Curvature");
            order = *c == Continuity::Point ? 0 : *c == Continuity::Tangent ? 1 : 2;
        }
        return BlendFaceArg(piece[1], order, "Face");
    }

    // px3.Face on the own kernel: planex Wires on one plane (an outer loop and its holes) the plane's face; else the pieces
    // (planex Wires, or curves as (degree, knots, poles, weights)) in order around, four a Coons patch, others patches about
    // a centre; supports as (curve, shape, face index, order[, tension]); no surface= or through= curves yet
    Shape3d FillOf(const py::list &boundaryGiven, const py::object &surfaceGiven, const py::list &points, const py::list &curvesGiven, OptDouble tol) {
        py::list boundary;
        for (const py::handle &x : boundaryGiven)
            boundary.append(py::isinstance<py::tuple>(x) && py::len(x) == 2 ? py::object(PieceGiven(x, "Face")) : Given(py::reinterpret_borrow<py::object>(x)));
        const py::list curves = Given(curvesGiven);
        const py::object surface = Given(surfaceGiven);
        if (tol)
            SizeArg(*tol, "tol", "Face");
        if (points.size() > 1)
            throw py::value_error("Face(through=): one passing point is built; give one");
        std::vector<Wire> wires;
        std::vector<Curve<double, Vector3>> pieces;
        std::vector<LoftEnd> supports;
        for (const py::handle &x : boundary) {
            if (IsA<Wire>(x)) {
                wires.push_back(x.cast<Wire>());
                for (Curve<double, Vector3> &c : PiecesOf(wires.back()))
                    pieces.push_back(std::move(c));
            } else if (py::isinstance<py::tuple>(x) && py::len(x) == 4 && py::isinstance<py::int_>(x.cast<py::tuple>()[0]))
                pieces.push_back(PieceArg(x));
            else if (py::isinstance<py::tuple>(x) && py::len(x) >= 4 && py::isinstance<py::tuple>(x.cast<py::tuple>()[0])) {
                const py::tuple t = x.cast<py::tuple>();
                pieces.push_back(PieceArg(t[0]));
                supports.resize(pieces.size() - 1);
                const size_t face = t[2].cast<size_t>();
                const Shape3d support = t[1].cast<Shape3d>();
                const Face3d &f = support.Faces().at(face);
                supports.push_back({t[3].cast<size_t>(), f.Map(), py::len(t) > 4 ? t[4].cast<double>() : 1.0, "face " + std::to_string(face), f.Tolerance()});
            } else if (IsChain(x) || (py::isinstance<py::tuple>(x) && py::len(x) >= 2 && py::len(x) <= 3 && IsChain(x.cast<py::tuple>()[0]))) {
                const py::tuple t = IsChain(x) ? py::make_tuple(x) : x.cast<py::tuple>();
                const std::vector<Curve<double, Vector3>> edges = ChainCurves(t[0], {}, "Face");
                for (const Curve<double, Vector3> &c : edges)
                    pieces.push_back(c);
                if (t.size() > 1) {
                    supports.resize(pieces.size() - edges.size());
                    supports.insert(supports.end(), edges.size(), FillSupportArg(t));
                }
            } else if (py::isinstance<py::tuple>(x) && py::len(x) >= 2 && py::len(x) <= 3 && IsA<Wire>(x.cast<py::tuple>()[0])) {
                const py::tuple t = x.cast<py::tuple>();
                const std::vector<Curve<double, Vector3>> edges = PiecesOf(t[0].cast<Wire>());
                pieces.insert(pieces.end(), edges.begin(), edges.end());
                supports.resize(pieces.size() - edges.size());
                supports.insert(supports.end(), edges.size(), FillSupportArg(t));
            } else if (py::isinstance<py::tuple>(x))
                NotOwnYet("px3.Face with supports other than (curve, shape, face index, order)");
            else
                throw py::type_error("Face(boundary): a planex Wire or a curve (degree, knots, poles, weights) per piece");
        }
        if (pieces.empty())
            throw py::value_error("Face(boundary): give the boundary's pieces");
        const std::optional<Vector3> through = points.empty() ? std::nullopt : XYZArg(py::object(points[0]), "Face(through=)");
        std::vector<Curve<double, Vector3>> passing;
        for (const py::handle &c : curves)
            passing.push_back(IsChain(c) ? JoinedCurveOf(ChainCurves(c, {}, "Face")) : PieceArg(c));
        Oriented(pieces);
        std::optional<Shape3d> onSurface;
        if (!surface.is_none()) {
            if (!supports.empty() || through || !passing.empty())
                throw py::value_error("Face(surface=): the boundary lies on the surface; leave out supports and through=");
            onSurface = FaceShape(surface);
        }
        py::gil_scoped_release release;
        if (onSurface)
            return FaceOnSurface(*onSurface, pieces, "Face");
        if (wires.size() == boundary.size() && !through && passing.empty())
            return PlanarFill(wires, "Face");
        std::optional<AxisSystem> plane;
        if (supports.empty() && !through && passing.empty()) {
            CloseEnds(pieces, "Face");
            plane = PlaneOfCurves(pieces);
        }
        return plane ? PlanarFill({WireOn(*plane, pieces)}, "Face") : FilledBoundary(pieces, through, "Face", supports, passing);
    }

    LoftCoupling LoftCouplingArg(const std::string &kind) {
        return kind == "ratio" ? LoftCoupling::Ratio : kind == "vertices" ? LoftCoupling::Vertices : LoftCoupling::Auto;
    }

    // the OCC module's export, in the own lists' order; kind -1 the whole part
    py::object Exported(const py::object &part, int kind, uint32_t i, const char *call) {
        const py::module_ core = py::module_::import("planex._planex");
        if (!py::hasattr(core, "_OwnOcc"))
            NeedsOCC(call);
        return core.attr("_OwnOcc")(part, kind, i);
    }

    py::tuple BoxTuple3(const BBox3 &b) {
        if (!(b.lo.x <= b.hi.x))
            return py::make_tuple(Tuple3({}), Tuple3({}));
        return py::make_tuple(Tuple3(b.lo), Tuple3(b.hi));
    }

    py::dict MeasuredDict(const Measured3d &m) {
        py::dict d;
        d["type"] = m.type;
        if (m.solids) {
            d["solids"] = m.solids;
            d["volume"] = m.volume;
        }
        d["faces"] = m.faces;
        d["area"] = m.area;
        d["edges"] = m.edges;
        d["length"] = m.length;
        d["center"] = Tuple3(m.center);
        py::list rows;
        for (const std::array<double, 3> &r : m.inertia)
            rows.append(py::make_tuple(r[0], r[1], r[2]));
        d["inertia"] = py::tuple(rows);
        d["bounding_box"] = BoxTuple3(m.box);
        if (m.direction)
            d["direction"] = Tuple3(*m.direction);
        if (m.normal)
            d["normal"] = Tuple3(*m.normal);
        if (m.axis)
            d["axis"] = py::make_tuple(Tuple3((*m.axis)[0]), Tuple3((*m.axis)[1]));
        if (m.radius)
            d["radius"] = *m.radius;
        if (m.radius2)
            d["radius2"] = *m.radius2;
        if (m.halfAngle)
            d["half_angle"] = *m.halfAngle;
        if (m.angle)
            d["angle"] = *m.angle;
        return d;
    }

    // a flat face with its second moments in its sketch axes, read off the tensor about its centre
    py::dict FaceMeasuredDict(const Part3d &part, uint32_t face) {
        const Measured3d m = part.MeasureAt(Kind3d::Face, face);
        py::dict d = MeasuredDict(m);
        const std::optional<Axis> plane = part.PlaneAt(face);
        if (!plane)
            return d;
        const AxisSystem at = AxesThrough(plane->origin, plane->direction, std::nullopt, std::nullopt);
        const auto about = [&](const Vector3 &a, const Vector3 &b) {
            const std::array<double, 3> x{a.x, a.y, a.z}, y{b.x, b.y, b.z};
            double sum = 0.0;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    sum += x[i] * m.inertia[i][j] * y[j];
            return sum;
        };
        MassProps p;
        p.jvv = about(at.XDirection(), at.XDirection());
        p.juu = about(at.YDirection(), at.YDirection());
        p.juv = -about(at.XDirection(), at.YDirection());
        AddSection(d, SectionOf(p));
        return d;
    }

    // px3's Booleans and Compound on own parts, a px3.Part by its body; a part with faces and no solid only in a Unify of such parts (a Compound
    // takes any)
    Part3d CombinedArg(Combination how, const py::object &parts, const py::object &id, const std::string &scope, const char *call) {
        std::vector<Part3d> all;
        for (py::handle h : parts) {
            std::optional<Part3d> p = PartGiven(h);
            if (!p)
                throw py::type_error(std::string(call) + ": " + py::repr(h).cast<std::string>() + " is no px3 part, planex Face or Shape, or netgen shape");
            all.push_back(*std::move(p));
        }
        const bool isSolid = std::ranges::any_of(all, [](const Part3d &p) { return p.Count(Kind3d::Solid) > 0; });
        for (const Part3d &p : all)
            if (how == Combination::Unify && isSolid && p.Count(Kind3d::Solid) == 0 && p.Count(Kind3d::Face) > 0)
                NotOwnYet(std::string("px3.") + call + " of a solid and a part without one");
        if (how == Combination::Subtract && all.size() > 1 && all[0].Count(Kind3d::Solid) > 0)
            for (size_t k = 1; k < all.size(); ++k)
                if (all[k].Count(Kind3d::Solid) == 0 && all[k].Count(Kind3d::Face) > 0)
                    throw py::value_error(std::string(call) + ": part " + std::to_string(k + 1) + " is a surface, which takes nothing away from a solid; Split cuts along it");
        std::string s = scope;
        if (s.empty() && id.is_none())
            s = NextId(call);
        else if (s.empty()) {
            s = id.cast<std::string>();
            CheckUserId(s);
        }
        py::gil_scoped_release release;
        return Part3d::Combined(how, std::move(all), s);
    }

    // Measure of several elements together, of one part or several, as px3 on OCC measures the compound of them: per part
    // its whole shape or its solids, faces (their shells), edges (their curves) and vertices picked, side by side
    Measured3d MeasuredTogether(const py::handle &items) {
        struct Picked {
            const Part3d *body;
            bool isWhole = false;
            std::array<std::vector<uint32_t>, 4> of;
        };
        std::vector<Picked> parts;
        const auto of = [&](const Part3d &body) -> Picked & {
            const auto at = std::find_if(parts.begin(), parts.end(), [&](const Picked &p) { return p.body == &body; });
            return at == parts.end() ? parts.emplace_back(Picked{&body}) : *at;
        };
        for (py::handle h : items) {
            if (py::hasattr(h, "_shape3"))
                h = h.attr("_shape3");
            if (py::isinstance<Part3d>(h))
                of(h.cast<const Part3d &>()).isWhole = true;
            else if (py::isinstance<PartView<Kind3d::Solid>>(h))
                of(h.cast<const PartView<Kind3d::Solid> &>().Body()).of[(size_t)Kind3d::Solid].push_back(h.cast<const PartView<Kind3d::Solid> &>().i);
            else if (py::isinstance<PartView<Kind3d::Face>>(h))
                of(h.cast<const PartView<Kind3d::Face> &>().Body()).of[(size_t)Kind3d::Face].push_back(h.cast<const PartView<Kind3d::Face> &>().i);
            else if (py::isinstance<PartView<Kind3d::Edge>>(h))
                of(h.cast<const PartView<Kind3d::Edge> &>().Body()).of[(size_t)Kind3d::Edge].push_back(h.cast<const PartView<Kind3d::Edge> &>().i);
            else if (py::isinstance<PartView<Kind3d::Vertex>>(h))
                of(h.cast<const PartView<Kind3d::Vertex> &>().Body()).of[(size_t)Kind3d::Vertex].push_back(h.cast<const PartView<Kind3d::Vertex> &>().i);
            else
                throw py::type_error("Measure: " + py::repr(h).cast<std::string>() + " is no px3 part, solid, face, edge or vertex");
        }
        Shape3d all;
        for (const Picked &p : parts) {
            const Shape3d &s = p.body->Shape();
            if (p.isWhole)
                all.Add(s);
            all.Add(SolidsOf(s, p.of[(size_t)Kind3d::Solid], "Measure"));
            all.Add(ShellsOf(s, p.of[(size_t)Kind3d::Face]));
            all.Add(CurvesOf(s, p.of[(size_t)Kind3d::Edge]));
            for (const uint32_t v : p.of[(size_t)Kind3d::Vertex])
                all.Add(PointShape(s.Vertices()[v].point));
        }
        Measured3d m = Part3d(std::move(all), "").Measure();
        m.type = "compound";
        return m;
    }

    template <Kind3d K>
    py::list ViewsOf(const py::object &body, const std::vector<uint32_t> &indices) {
        Part3d *part = body.cast<Part3d *>();
        py::list out;
        for (uint32_t i : indices) {
            py::object v = py::cast(PartView<K>{part, i});
            py::detail::keep_alive_impl(v, body);
            out.append(v);
        }
        return out;
    }

    template <Kind3d K>
    py::list AllViews(const py::object &body) {
        std::vector<uint32_t> all(body.cast<const Part3d &>().Count(K));
        for (uint32_t k = 0; k < (uint32_t)all.size(); ++k)
            all[k] = k;
        return ViewsOf<K>(body, all);
    }

    template <Kind3d K>
    py::object BodyOf(const PartView<K> &v) {
        return py::cast(v.body, py::return_value_policy::reference);
    }

    Part3d NamedCopy(Part3d copy, const py::object &id) {
        if (!id.is_none()) {
            const std::string given = id.cast<std::string>();
            CheckUserId(given);
            copy.SetId(given);
        }
        copy.Id();
        return copy;
    }

    template <class Move>
    void BindTransform(py::class_<Part3d> &part, const char *verb, const char *copy, Move move, const std::string &doc) {
        part.def(verb, [move](const py::object &self, const py::args &args) {
            move(self.cast<Part3d &>(), args);
            return self;
        }, Doc(doc));
        part.def(copy, [move](const Part3d &s, const py::args &args, const py::object &id) {
            Part3d out = NamedCopy(s, id);
            move(out, args);
            return out;
        }, py::arg("id") = py::none(), Doc(doc + "\n\nThe copy takes id=: the new part's id (part.id); default Shape and the next number."));
    }

    template <Kind3d K, class Fields>
    py::class_<PartView<K>> BindView(py::module_ &m, const char *name, Fields fields, const char *doc) {
        using V = PartView<K>;
        py::class_<V> c(m, name, doc);
        c.def_property("id", [](const V &v) {
             Part3d &p = *v.body;
             return p.Id() + "." + v.Body().IdAt(K, v.i);
         }, [](V &v, const std::string &id) {
             v.Body();
             v.body->SetIdAt(K, v.i, id);
         }, "id: str\n\nThe full id: the part's id, then the id given where it was made (Shape.1.Box.1.Face.6); set it to give "
            "the element an id of its own in its part.")
            .def_property_readonly("_local", [](const V &v) { return v.Body().IdAt(K, v.i); })
            .def_property_readonly("_reference", [](const V &v) { return ReferenceDict(ReferenceOf(v.Body(), K, v.i)); })
            .def_property_readonly("_axes", [](const V &v) {
                if constexpr (K == Kind3d::Face)
                    if (const std::optional<Axis> plane = v.Body().PlaneAt(v.i))
                        return AxesThrough(plane->origin, plane->direction, std::nullopt, std::nullopt);
                throw py::value_error(v.body->Id() + "." + v.Body().IdAt(K, v.i) + " is no planar face: a sketch goes on a plane or a planar face");
            })
            .def_property_readonly("_body", [](const V &v) { return BodyOf(v); })
            .def("_Copy", [](const V &v, const py::object &id) {
                const Shape3d &s = v.Body().Shape();
                Shape3d alone;
                if constexpr (K == Kind3d::Solid)
                    alone = SolidsOf(s, {v.i}, "Copy");
                else if constexpr (K == Kind3d::Face)
                    alone = ShellsOf(s, {v.i});
                else if constexpr (K == Kind3d::Edge)
                    alone = CurvesOf(s, {v.i});
                else {
                    alone = PointShape(s.Vertices()[v.i].point);
                    alone.SetVertexProps(0, s.Vertices()[v.i].props);
                }
                return NamedCopy(Part3d(std::move(alone), ""), id);
            }, py::arg("id") = py::none())
            .def_property_readonly("_index", [](const V &v) {
                v.Body();
                return v.i;
            })
            .def_property_readonly("kind", [](const V &v) { return v.Body().KindAt(K, v.i); },
                                   "kind: str\n\nThe surface of a face ('plane', 'cylinder', 'cone', 'sphere', 'torus', 'fillet', "
                                   "'bspline'), the curve of an edge ('line', 'circle', 'arc', 'bspline'), 'solid' or 'vertex'.")
            .def_property_readonly("center", [](const V &v) { return Tuple3(v.Body().MomentsAt(K, v.i).center); },
                                   "center: tuple[float, float, float]\n\nThe center of mass (of a vertex its point).")
            .def_property_readonly("mass", [](const V &v) { return v.Body().MomentsAt(K, v.i).mass; },
                                   "mass: float\n\nThe volume of a solid, the area of a face, the length of an edge, 0 for a vertex.")
            .def_property_readonly("bounding_box", [](const V &v) { return BoxTuple3(v.Body().BoxAt(K, v.i)); },
                                   "bounding_box: tuple[tuple[float, float, float], tuple[float, float, float]]\n\nThe lowest and the "
                                   "highest corner.")
            .def("ToOCCShape", [](const py::object &self) {
                const V &v = self.cast<const V &>();
                v.Body();
                return Exported(BodyOf(v), (int)K, v.i, "ToOCCShape");
            }, "ToOCCShape() -> TopoDS_Shape\n\nIt as netgen's OCC shape, its properties in netgen's table.")
            .def("__eq__", [](const V &a, const py::object &b) {
                return py::isinstance<V>(b) && a.body == b.cast<const V &>().body && a.i == b.cast<const V &>().i;
            })
            .def("__hash__", [](const V &v) { return py::hash(py::make_tuple((uintptr_t)v.body, v.i)); })
            .def("__repr__", [name](const V &v) {
                const Name n = PropsOrDefault(v.Props()).name;
                return std::string(name) + "(" + std::to_string(v.i + 1) + (n ? ", name='" + *n + "'" : "") + ")";
            });
        fields([&](const char *field, auto get, auto set) {
            using T = SetterValueOf<decltype(set)>;
            c.def_property(field, [get](const V &v) { return get(PropsOrDefault(v.Props())); },
                           [set](V &v, const T &x) { v.SetProps(ChangedProperties(v.Props(), [&](ShapeProperties &q) { set(q, x); })); },
                           FieldDoc(field, std::string(" of this ") + V::word + "; None if not set; set in the part."));
        });
        return c;
    }

    // px3's face of this part, with px3's messages
    uint32_t FaceOfPart(const Part3d &part, const py::handle &x, const std::string &call) {
        if (!py::isinstance<PartView<Kind3d::Face>>(x))
            throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no face of a px3.Shape; give the part's faces or a "
                                 "selection of them, e.g. part.faces.Max(px.z)");
        const PartView<Kind3d::Face> &f = x.cast<const PartView<Kind3d::Face> &>();
        if (f.body != &part)
            throw py::value_error(call + ": Face." + std::to_string(f.i + 1) + " is a face of another part");
        f.Body();
        return f.i;
    }

    // px3's faces of this part: a view, a selection or a list of views
    std::vector<uint32_t> FacesOf(const Part3d &part, const py::handle &faces, const std::string &call) {
        std::vector<uint32_t> out;
        if (py::isinstance<PartView<Kind3d::Face>>(faces) || !py::isinstance<py::iterable>(faces))
            out.push_back(FaceOfPart(part, faces, call));
        else
            for (const py::handle &x : py::iter(faces))
                out.push_back(FaceOfPart(part, x, call));
        return out;
    }

    // flat px3 faces as planex faces (px3 on OCC reads them as px.FromOCC does): each face's edges on its plane, with the
    // face's properties
    std::vector<Face> FlatFacesOf(const Part3d &body, const std::vector<uint32_t> &faces, const std::string &call) {
        const Shape3d &s = body.Shape();
        std::vector<Face> out;
        for (const uint32_t f : faces) {
            std::vector<uint32_t> edges;
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                if (std::ranges::count(s.Edges()[e].faces, f) > 0)
                    edges.push_back(e);
            const std::optional<Wire> w = std::holds_alternative<PlaneMap>(s.Faces()[f].Map()) ? FlatWireOf(CurvesOf(s, edges)) : std::nullopt;
            if (!w)
                throw py::value_error(call + "(profile): Face." + std::to_string(f + 1) + " is not flat; a profile is flat");
            Face made(*w);
            made.SetProps(Carried(s.Faces()[f].Domain().Props()));
            out.push_back(std::move(made));
        }
        return out;
    }

    // the faces of a planex Face, Shape, Sketch or QuickSketch, or of flat px3 faces (a part, a face or a selection of
    // faces of one part), as px3's profile
    std::vector<Face> ProfileFaces(const py::object &x, const std::string &call) {
        const py::object profile = Given(x);
        py::object given = profile;
        if (!IsA<Face>(profile) && !IsA<Shape>(profile)) {
            if (py::isinstance<Part3d>(profile)) {
                const Part3d &part = profile.cast<const Part3d &>();
                if (part.Count(Kind3d::Solid) > 0)
                    throw py::value_error(call + "(profile): the profile is a solid; a profile is flat, e.g. a face of it");
                std::vector<uint32_t> all(part.Count(Kind3d::Face));
                std::iota(all.begin(), all.end(), 0u);
                return FlatFacesOf(part, all, call);
            }
            const bool isFaces = py::isinstance<PartView<Kind3d::Face>>(profile) ||
                                 (!py::hasattr(profile, "_axes") && py::hasattr(profile, "__len__") && py::len(profile) > 0 &&
                                  py::isinstance<PartView<Kind3d::Face>>(profile[py::int_(0)]));
            if (isFaces) {
                const Part3d &body = py::isinstance<PartView<Kind3d::Face>>(profile) ? profile.cast<const PartView<Kind3d::Face> &>().Body()
                                                                                      : profile[py::int_(0)].cast<const PartView<Kind3d::Face> &>().Body();
                return FlatFacesOf(body, FacesOf(body, profile, call), call);
            }
            if (!py::hasattr(profile, "_axes") || IsA<AxisSystem>(profile))
                throw py::type_error(call + "(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
            given = py::hasattr(profile, "Shape") ? profile.attr("Shape")() : profile.attr("Face")();
        }
        ShapeList shapes;
        AddShapes(given, shapes);
        std::vector<Face> faces;
        for (const Shape &s : shapes)
            for (const Face &f : s.Faces())
                faces.push_back(f);
        if (faces.empty())
            throw py::value_error(call + "(profile): the outline encloses nothing");
        return faces;
    }

    // px3's direction of a prism (PrismDirection on OCC): the normal, a Pocket's against it, unless dir is given, turned
    // around by reverse; true against the normal, and the direction where it is tilted from the normal
    std::pair<bool, std::optional<Vector3>> DirectionArg(const Vector3 &normal, const py::object &dir, bool reverse, bool isPocket, const std::string &call) {
        const std::optional<Vector3> given = IsPlainAuto(dir, call, "dir") ? std::nullopt : XYZArg(dir, call + "(dir)");
        if (!given)
            return {isPocket != reverse, std::nullopt};
        // OCC's Precision::Confusion, as px3 on OCC
        if (!(Norm(*given) > 1e-7))
            throw py::value_error(call + "(dir): the direction is zero; give a direction that leaves the profile's plane, e.g. dir=(0, 0, 1)");
        const double along = Dot(Normalized(*given), normal);
        if (std::abs(along) <= 1e-9)
            throw py::value_error(call + "(dir): the direction runs parallel to the profile's plane; give one that leaves it, e.g. dir=(0, 0, 1)");
        const bool isDown = (along < 0.0) != reverse;
        // px3's bound for a draft's dir along the normal
        if (std::abs(along) < 1.0 - 1e-12)
            return {isDown, Normalized(*given) * (reverse ? -1.0 : 1.0)};
        return {isDown, std::nullopt};
    }

    // the face of the shape alone, facing out of the material it bounded
    Shape3d FaceAlone(const Shape3d &s, uint32_t face, const std::string &call) {
        Shape3d all = s;
        all.Disassemble();
        std::vector<bool> isDropped(all.Faces().size(), true);
        isDropped[face] = false;
        return Shape3dBuilder(all, call, isDropped).Build();
    }

    // px3's until=: px.first, px.last, a plane, or a face (a selection of one); a curved face alone
    std::tuple<Until, std::optional<AxisSystem>, std::optional<Shape3d>> EndArg(const py::object &until, const std::string &call) {
        if (until.is_none())
            return {Until::No, std::nullopt, std::nullopt};
        if (IsA<Until>(until))
            return {until.cast<Until>(), std::nullopt, std::nullopt};
        py::object one = until;
        if ((py::isinstance<py::list>(until) || py::isinstance<py::tuple>(until)) && py::len(until) == 1)
            one = until[py::int_(0)];
        else if (py::hasattr(until, "_items") && py::len(until.attr("_items")) == 1)
            one = until.attr("_items")[py::int_(0)];
        if (py::isinstance<PartView<Kind3d::Face>>(one)) {
            const PartView<Kind3d::Face> &v = one.cast<const PartView<Kind3d::Face> &>();
            const PlaneMap *plane = std::get_if<PlaneMap>(&v.Body().Shape().Faces()[v.i].Map());
            if (!plane)
                return {Until::No, std::nullopt, FaceAlone(v.Body().Shape(), v.i, call)};
            return {Until::No, plane->frame, std::nullopt};
        }
        return {Until::No, AxesArg(one, call), std::nullopt};
    }

    // px3's cutter: a plane or a flat face cuts along its whole plane (a square over the part's reach, as px3 on OCC); a
    // curved face, a surface or a solid part cuts with its faces; curves not yet (they need their pictures by knowing)
    Shape3d CutterArg(const Part3d &part, const py::object &cutter, const std::string &call) {
        const py::object given = Given(cutter);
        const bool isListOfOne = (py::isinstance<py::list>(given) || py::isinstance<py::tuple>(given)) && py::len(given) == 1;
        const py::object one = isListOfOne ? py::object(given[py::int_(0)]) : given;
        std::optional<AxisSystem> plane;
        if (py::isinstance<PartView<Kind3d::Face>>(one)) {
            const PartView<Kind3d::Face> &v = one.cast<const PartView<Kind3d::Face> &>();
            Shape3d alone = FaceAlone(v.Body().Shape(), v.i, call);
            const PlaneMap *flat = std::get_if<PlaneMap>(&alone.Faces()[0].Map());
            if (!flat)
                return alone;
            const AxisSystem &frame = flat->frame;
            plane = alone.Shells()[0].faces[0].isReversed ? AxisSystem(frame.Origin(), frame.Normal() * -1.0, frame.XDirection()) : frame;
        } else if (py::isinstance<Part3d>(one)) {
            const Part3d &p = one.cast<const Part3d &>();
            if (p.Count(Kind3d::Face) == 0)
                throw py::value_error(call + "(cutter): the cutter is empty");
            return p.Shape();
        } else
            plane = AxesArg(one, call + "(cutter)");
        BBox3 box;
        for (const Face3d &f : part.Shape().Faces())
            box.Grow(f.Box());
        const Vector3 middle = (box.lo + box.hi) * 0.5, onPlane = middle - plane->Normal() * Dot(middle - plane->Origin(), plane->Normal());
        return PlaneSheet(AxisSystem(onPlane, plane->Normal(), plane->XDirection()), 2.0 * Norm(box.hi - box.lo));
    }

    // the curves of a cutter that has no faces: a part of curves, edges of one, planex wires, edges or sketches; none for another cutter
    std::optional<Shape3d> CurvesArg(const py::object &cutter) {
        const py::object given = Given(cutter);
        if (py::isinstance<Part3d>(given)) {
            const Part3d &p = given.cast<const Part3d &>();
            return p.Count(Kind3d::Face) == 0 && p.Count(Kind3d::Edge) > 0 ? std::optional(p.Shape()) : std::nullopt;
        }
        py::list items;
        if (py::isinstance<py::list>(given) || py::isinstance<py::tuple>(given))
            items = py::list(given);
        else
            items.append(given);
        Shape3d out;
        for (const py::handle item : items) {
            if (py::isinstance<PartView<Kind3d::Edge>>(item)) {
                const PartView<Kind3d::Edge> &v = item.cast<const PartView<Kind3d::Edge> &>();
                out.Add(CurvesOf(v.Body().Shape(), {v.i}));
                continue;
            }
            const py::object one = py::reinterpret_borrow<py::object>(item);
            if (IsA<Wire>(one))
                out.Add(CurvesInPlane(one.cast<const Wire &>()));
            else if (py::hasattr(one, "ToOCCWire") && py::hasattr(one, "Wires"))
                for (const py::handle w : one.attr("Wires")())
                    out.Add(CurvesInPlane(w.cast<const Wire &>()));
            else
                return std::nullopt;
        }
        return out.Edges().empty() ? std::nullopt : std::optional(std::move(out));
    }

    CurveImprint ImprintArg(const Part3d &part, const Shape3d &curves, const std::string &call) {
        CurveImprint out;
        {
            py::gil_scoped_release release;
            out = ImprintedAlong(part.Shape(), curves, call);
        }
        for (const uint32_t k : out.missed)
            Warning() << call << ": the curve " << curves.EdgeText(k) << " lies on no face of the part over its whole length";
        return out;
    }

    TrimRule3d TrimRuleArg(const py::object &keepClosest, const py::object &removeClosest, bool largest, bool smallest, bool left, bool right) {
        if (!keepClosest.is_none() + !removeClosest.is_none() + largest + smallest + left + right != 1)
            throw py::value_error("Trim: give exactly one of keep_closest_to, remove_closest_to, keep_largest, keep_smallest, keep_left and "
                                  "keep_right");
        if (!keepClosest.is_none())
            return {TrimRule::KeepClosest, *XYZArg(keepClosest, "Trim(keep_closest_to=)")};
        if (!removeClosest.is_none())
            return {TrimRule::RemoveClosest, *XYZArg(removeClosest, "Trim(remove_closest_to=)")};
        return {largest ? TrimRule::KeepLargest : smallest ? TrimRule::KeepSmallest : left ? TrimRule::KeepLeft : TrimRule::KeepRight, {}};
    }

    // as one split: the pieces of the part's elements numbered across the pieces by their boxes' centres; with each
    // piece's faces' order boxes, computed once for the numbering and the caller's order or rule
    std::pair<std::vector<Part3d>, std::vector<std::vector<BBox3>>> NumberedPieces(const Part3d &part, std::vector<SplitPiece> &pieces) {
        std::set<std::string> held;
        for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
            for (uint32_t i = 0; i < part.Count(k); ++i)
                if (const Properties &p = part.Props(k, i); p && p->id)
                    held.insert(*p->id);
        static const Timer making("planex trim pieces as parts"), boxing("planex trim face order boxes"), numbering("planex trim number pieces");
        std::optional<Region> timed(std::in_place, making);
        std::vector<Part3d> out;
        for (SplitPiece &p : pieces)
            out.emplace_back(std::move(p.shape), "");
        std::vector<Part3d *> all;
        for (Part3d &p : out)
            all.push_back(&p);
        timed.emplace(boxing);
        std::vector<std::vector<BBox3>> boxes;
        for (const Part3d &p : out)
            boxes.push_back(p.FaceOrderBoxes());
        timed.emplace(numbering);
        Part3d::NumberPieces(all, &held, &boxes);
        return {std::move(out), std::move(boxes)};
    }

    bool Separates(const std::vector<SplitPiece> &pieces) {
        std::map<uint32_t, int> count;
        for (const SplitPiece &p : pieces)
            if (++count[p.body] > 1)
                return true;
        return false;
    }

    Prism3d PrismArg(const std::string &call, const Vector3 &normal, const std::optional<double> &length, double length2, const py::object &dir,
                     bool reverse, const py::object &until, double offset, double draft, const py::object &face, bool isPocket) {
        if (py::type::of(dir).attr("__name__").cast<std::string>() == "_NormalFlag")
            NotOwnYet("px3." + call + "(dir=px3.Normal)");
        if (!face.is_none())
            throw py::type_error(call + "(face=): face= goes with dir=px3.Normal");
        if (draft != 0.0)
            NotOwnYet("px3." + call + "(draft=)");
        Prism3d c;
        c.call = call;
        std::tie(c.isDown, c.slant) = DirectionArg(normal, dir, reverse, isPocket, call);
        c.length = length;
        c.length2 = length2;
        std::tie(c.reach, c.plane, c.surface) = EndArg(until, call);
        c.offset = offset;
        c.Check(isPocket);
        return c;
    }

    const Part3d &TargetArg(const py::object &target, const std::string &call) {
        if (!py::isinstance<Part3d>(target))
            NotOwnYet("px3." + call + " of anything but px3 parts");
        const Part3d &p = target.cast<const Part3d &>();
        if (p.Count(Kind3d::Solid) == 0)
            throw py::value_error(call + "(target): the target has no solid; a " + call + " subtracts from a solid");
        return p;
    }

    double VolumeOf(const Part3d &p) {
        double v = 0.0;
        for (uint32_t i = 0; i < p.Count(Kind3d::Solid); ++i)
            v += p.MomentsAt(Kind3d::Solid, i).mass;
        return v;
    }

    // a cut feature's tools: their faces numbered under its scope in one run, then cut from the target in one Subtract
    Part3d CutFrom(const Part3d &target, std::vector<Shape3d> tools, const std::string &scope, const std::string &removesAll,
                   const std::string &removesNothing) {
        std::vector<Part3d> parts{target};
        int n = 0;
        for (Shape3d &t : tools) {
            for (uint32_t f = 0; f < (uint32_t)t.Faces().size(); ++f)
                t.SetFaceProps(f, ChangedProperties(t.Faces()[f].Domain().Props(), [&](ShapeProperties &q) { q.id = scope + ".Face." + std::to_string(++n); }));
            parts.emplace_back(std::move(t), "");
        }
        std::optional<Part3d> out;
        {
            py::gil_scoped_release release;
            out = Part3d::Combined(Combination::Subtract, std::move(parts), scope);
        }
        if (out->Count(Kind3d::Solid) == 0)
            throw py::value_error(removesAll);
        const double before = VolumeOf(target);
        if (std::abs(VolumeOf(*out) - before) <= 1e-9 * before)
            throw py::value_error(removesNothing);
        return std::move(*out);
    }

    // the spine and how the profile turns along it
    struct SweepSpine {
        std::optional<Wire> spine;
        std::optional<Curve<double, Vector3>> curve;
        SweepTurn turn;
    };

    // a profile swept: along the planar spine as `SweptSolid` takes it, else along the 3D curve
    Shape3d SweptOf(const Face &profile, const SweepSpine &w, const std::string &call) {
        return w.spine ? SweptSolid(profile, *w.spine, w.turn, call) : SweptAlong(profile, *w.curve, std::nullopt, w.turn, call);
    }

    // the angle law as px3 on OCC reads it: a number two pairs at 0 and 1, pairs sorted by their fraction; here a monotone
    // cubic through them, the first or last pair's angle beyond them
    std::vector<std::pair<double, double>> AngleArg(const py::object &angle, const std::string &call) {
        std::vector<std::pair<double, double>> out;
        if (py::isinstance<py::iterable>(angle))
            for (const py::handle &pair : py::iter(angle)) {
                const auto [at, degrees] = pair.cast<std::pair<double, double>>();
                if (!(at >= 0.0 && at <= 1.0))
                    throw py::value_error(call + "(angle=): a place along the spine is a fraction in [0, 1], got " + std::to_string(at));
                out.emplace_back(at, degrees);
            }
        else
            out = {{0.0, angle.cast<double>()}, {1.0, angle.cast<double>()}};
        if (out.size() < 2)
            throw py::value_error(call + "(angle=): give a number or two or more (fraction, degrees) pairs");
        std::sort(out.begin(), out.end());
        for (size_t i = 1; i < out.size(); ++i)
            if (out[i].first == out[i - 1].first)
                throw py::value_error(call + "(angle=): two pairs at the fraction " + std::to_string(out[i].first) + "; give each place along the spine once");
        return out;
    }

    // the reference surface's normal where it is one planar face of a px3 shape and the spine lies on it
    Vector3 SurfaceNormalArg(const py::object &surface, const Wire &spine, const std::string &call) {
        if (!py::isinstance<PartView<Kind3d::Face>>(surface))
            NotOwnYet("px3." + call + "(surface=) other than one face of a px3 shape");
        const PartView<Kind3d::Face> &face = surface.cast<const PartView<Kind3d::Face> &>();
        const std::optional<Axis> plane = face.Body().PlaneAt(face.i);
        if (!plane)
            NotOwnYet("px3." + call + "(surface=) other than a planar face");
        const AxisSystem at = AxesThrough(plane->origin, plane->direction, std::nullopt, std::nullopt);
        for (const Vector3 &p : JoinedCurveOf(spine).poles)
            if (!at.IsOn(p))
                throw py::value_error(call + "(surface=): the spine does not lie on the surface; give a spine on it");
        return plane->direction;
    }

    // the one guide of px3.Sweep as a curve on [0, 1]: a planex Wire or a chain of part curves, alone (it sets the turn)
    Curve<double, Vector3> SweepGuideArg(const py::object &guides, const SweepTurn &turn, const py::object &angle, const py::object &surface, bool fixed,
                                         const std::string &call) {
        py::object g = guides;
        if ((py::isinstance<py::list>(guides) || py::isinstance<py::tuple>(guides)) && !IsChain(guides)) {
            if (py::len(guides) != 1)
                throw py::value_error(call + "(guides): " + std::to_string(py::len(guides)) + " guides; the sweep keeps one guide, and two or more skin through "
                                                                                             "px3.MultiSections(guides=)");
            g = guides[py::int_(0)];
        }
        if (turn.binormal || !angle.is_none() || !surface.is_none() || fixed)
            throw py::value_error(call + "(guides): the guide sets how the profile turns; leave direction=, surface=, angle= and fixed= out");
        if (IsA<Wire>(g))
            return JoinedCurveOf(g.cast<Wire>());
        if (!IsChain(g))
            NotOwnYet("px3." + call + "(guides=) other than a planex Wire or part curves");
        return JoinedCurveOf(ChainCurves(g, {}, call));
    }

    // px3.Sweep's options as px3 on OCC checks them; on the own kernel the spine a planex Wire
    SweepSpine SweepSpineArg(const py::object &spineGiven, const py::object &direction, const py::object &surfaceGiven, bool fixed, const py::object &angle,
                             bool moveToPath, const py::object &guidesGiven, const py::object &corners, const std::string &call) {
        SweepTurn turn;
        const py::object spine = Given(spineGiven), guides = Given(guidesGiven), faces = Given(surfaceGiven);
        const py::object surface = py::isinstance<py::list>(faces) && py::len(faces) == 1 ? py::object(faces[py::int_(0)]) : faces;
        if (!direction.is_none()) {
            turn.binormal = XYZArg(direction, call + "(direction=)");
            if (turn.binormal->x == 0.0 && turn.binormal->y == 0.0 && turn.binormal->z == 0.0)
                throw py::value_error(call + "(direction=): the direction is (0, 0, 0)");
        }
        if ((int)turn.binormal.has_value() + (int)!surface.is_none() + (int)fixed > 1)
            throw py::value_error(call + ": give one of direction=, surface= and fixed=, which each say how the profile turns");
        if (!angle.is_none() && surface.is_none())
            throw py::value_error(call + "(angle=): the angle is to the reference surface; give surface= with it");
        const OffsetCorner form = Px3CornersArg(corners, call);
        if (!IsChain(spine) && !IsA<Wire>(spine))
            NotOwnYet("px3." + call + " with a spine other than a planex Wire or a part curve");
        if (!guides.is_none())
            turn.guide = SweepGuideArg(guides, turn, angle, surface, fixed, call);
        SweepSpine out;
        if (IsA<Wire>(spine))
            out.spine = spine.cast<Wire>();
        else {
            const std::vector<Curve<double, Vector3>> cs = ChainCurves(spine, {}, call);
            if (const std::optional<AxisSystem> plane = PlaneOfCurves(cs))
                out.spine = WireOn(*plane, cs);
            else
                out.curve = JoinedCurveOf(cs);
        }
        if (!surface.is_none()) {
            if (!out.spine)
                NotOwnYet("px3." + call + "(surface=) along a part curve in no plane");
            turn.binormal = SurfaceNormalArg(surface, *out.spine, call);
        }
        if (!angle.is_none())
            turn.angles = AngleArg(angle, call);
        turn.isFixed = fixed;
        turn.moveToPath = moveToPath;
        turn.isRound = form == OffsetCorner::Round;
        out.turn = std::move(turn);
        return out;
    }

    // px3's axis as a point and a direction; inPlane its point and direction in the plane's (h, v) where px3 on OCC's own
    // test finds it in the profile's plane
    struct RevolveAxis {
        Axis axis;
        std::optional<std::pair<Vertex, Vertex>> inPlane;
    };

    RevolveAxis AxisOf(const AxisSystem &plane, const py::object &point, const py::object &dir, const std::string &call) {
        const std::optional<Vector3> p = XYZArg(point, call + "(axis)"), d = XYZArg(dir, call + "(axis)");
        if (!p || !d)
            throw py::type_error(call + "(axis): the axis is a point and a direction, e.g. ((0, 0, 0), (0, 0, 1))");
        if (d->x == 0.0 && d->y == 0.0 && d->z == 0.0)
            throw py::value_error(call + "(axis): the axis's direction is (0, 0, 0)");
        // px3 on OCC's own test of an axis in the profile's plane: 1e-9 on the cosine, Precision::Confusion on the distance
        if (Norm(Cross(plane.Normal(), Normalized(*d))) <= 1e-9)
            throw py::value_error(call + "(axis): the axis runs along the profile's normal, so the profile would turn within its own plane; give an "
                                  "axis in the profile's plane or beside it");
        if (std::abs(Dot(Normalized(*d), plane.Normal())) > 1e-9 || std::abs(Dot(*p - plane.Origin(), plane.Normal())) > 1e-7) {
            return {Axis{*p, *d}, std::nullopt};
        }
        return {Axis{*p, *d}, std::pair<Vertex, Vertex>{plane.ToHV(*p), Vertex{Dot(*d, plane.XDirection()), Dot(*d, plane.YDirection())}}};
    }

    // the plane turned back by angle2 about the axis, where px3's turn starts
    AxisSystem TurnStart(const AxisSystem &plane, const RevolveAxis &axis, double angle2) {
        AxisSystem start = plane;
        if (angle2 == 0.0)
            return start;
        if (axis.inPlane)
            start.Rotate(Axis{plane.ToXYZ(axis.inPlane->first), plane.XDirection() * axis.inPlane->second.x + plane.YDirection() * axis.inPlane->second.y}, -angle2);
        else
            start.Rotate(axis.axis, -angle2);
        return start;
    }

    // a solid per profile face, turned from -angle2 to angle
    std::vector<Shape3d> Revolved(const std::vector<Face> &faces, const py::object &point, const py::object &dir, double angle, double angle2, const std::string &call) {
        std::vector<Shape3d> solids;
        for (const Face &f : faces) {
            const RevolveAxis axis = AxisOf(f.Axes(), point, dir, call);
            const AxisSystem start = TurnStart(f.Axes(), axis, angle2);
            py::gil_scoped_release release;
            solids.push_back(axis.inPlane ? RevolvedSolid(f, start, axis.inPlane->first, axis.inPlane->second, angle + angle2, true, call)
                                          : RevolvedSolid(f, start, axis.axis, angle + angle2, true, call));
        }
        return solids;
    }

    // px3's edges of this part: a view, a selection or a list of views
    std::vector<uint32_t> EdgesOf(const Part3d &part, const py::object &edges, const std::string &call) {
        py::object items = edges;
        if (py::isinstance<PartView<Kind3d::Edge>>(edges))
            items = py::make_tuple(edges);
        else if (py::hasattr(edges, "_items"))
            items = edges.attr("_items");
        else if (!py::isinstance<py::list>(edges) && !py::isinstance<py::tuple>(edges))
            throw py::type_error(call + ": " + py::repr(edges).cast<std::string>() + " is no edge of a px3.Shape");
        std::vector<uint32_t> out;
        for (const py::handle h : items) {
            if (!py::isinstance<PartView<Kind3d::Edge>>(h))
                throw py::type_error(call + ": " + py::repr(h).cast<std::string>() + " is no edge of a px3.Shape");
            const PartView<Kind3d::Edge> &v = h.cast<const PartView<Kind3d::Edge> &>();
            if (v.body != &part)
                throw py::value_error(call + ": " + v.Body().IdAt(Kind3d::Edge, v.i) + " is an edge of another part");
            v.Body();
            out.push_back(v.i);
        }
        if (out.empty())
            throw py::value_error(call + ": no edge given");
        return out;
    }

    Part3d FilletedPart(const Part3d &s, const py::object &edges, const py::object &r, const std::string &scope, bool curvature) {
        const std::vector<uint32_t> list = EdgesOf(s, edges, "Fillet");
        if (!IsNumber(r))
            NotOwnYet("px3.Fillet with a varying radius");
        const double radius = SizeArg(r.cast<double>(), "r", "Fillet");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = Filleted(s.Shape(), list, radius, Setbacks{}, curvature ? Continuity::Curvature : Continuity::Tangent);
        }
        return s.Rounded(std::move(out), list, scope);
    }

    // d on the edge's first face (first in the part's list), d2 on the other; reverse swaps them; an angle from the first
    // face gives d2 by the faces' angle at the edge
    Part3d ChamferedPart(const Part3d &s, const py::object &edges, double d, const std::optional<double> &d2, const std::optional<double> &angle, bool reverse,
                         const std::string &scope) {
        if (d2 && angle)
            throw py::type_error("Chamfer: give d2= or angle=, not both");
        SizeArg(d, "d", "Chamfer");
        if (d2)
            SizeArg(*d2, "d2", "Chamfer");
        if (angle && !(*angle > 0.0 && *angle < 90.0))
            throw py::value_error("Chamfer: angle = " + NumberText(*angle) + ", the angle is in (0, 90) degrees");
        const std::vector<uint32_t> list = EdgesOf(s, edges, "Chamfer");
        const double other = angle ? ChamferLength(s.Shape(), list.front(), d, *angle) : d2.value_or(d);
        for (size_t k = 1; angle && k < list.size(); ++k)
            if (ChamferLength(s.Shape(), list[k], d, *angle) != other)
                NotOwnYet("px3.Chamfer(angle=) of edges whose faces meet at different angles");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = Chamfered(s.Shape(), list, reverse ? other : d, reverse ? d : other);
        }
        return s.Rounded(std::move(out), list, scope);
    }

    std::string ScopeArg(const py::object &id, const std::string &call) {
        if (id.is_none())
            return NextId(call);
        const std::string given = id.cast<std::string>();
        CheckUserId(given);
        return given;
    }

    struct OwnPrimitives {
        using Axes = AxisSystem;

        static Axes At(const AxisSystem &frame, const Vector3 &p) { return AxisSystem(InSpace(frame, p), frame.Normal(), frame.XDirection()); }
        // the x direction the frame's h laid across the axis, its v where h runs along it
        static Axes Between(const AxisSystem &frame, const Vector3 &a, const Vector3 &b) {
            const Vector3 from = InSpace(frame, a), along = Normalized(InSpace(frame, b) - from);
            return AxisSystem(from, along, InPlane(along, frame.XDirection()) ? frame.XDirection() : frame.YDirection());
        }
        static Part3d Part(const Shape3d &solid, const py::object &id, const char *kind) {
            Part3d made(solid, ScopeArg(id, kind));
            made.Id();
            return made;
        }

        static Shape3d Box(const Axes &a, double l, double w, double h) { return BoxSolid(a, l, w, h); }
        static Shape3d Cylinder(const Axes &a, double r, double h, double degrees) { return CylinderSolid(a, r, h, degrees); }
        static Shape3d Cone(const Axes &a, double r1, double r2, double h, double degrees) { return ConeSolid(a, r1, r2, h, degrees); }
        static Shape3d Sphere(const Axes &a, double r, double degrees) { return SphereSolid(a, r, degrees); }
        static Shape3d Torus(const Axes &a, double r1, double r2, double degrees) { return TorusSolid(a, r1, r2, degrees); }
        static Shape3d Wedge(const Axes &a, double l, double w, double h, double top) { return WedgeSolid(a, l, w, h, top); }
        static Shape3d Ellipsoid(const Axes &, double, double, double) { NotOwnYet("px3.Ellipsoid"); }

    private:
        static Vector3 InSpace(const AxisSystem &frame, const Vector3 &p) { return frame.ToXYZ({p.x, p.y}) + frame.Normal() * p.z; }
    };

    // the curves' ends at one point one vertex, with tol those within it of each other moved onto one
    Part3d EndsJoinedPart(const Part3d &side, OptDouble tol, const std::string &scope, const std::string &call) {
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = tol ? EndsJoinedWithin(side.Shape(), *tol, call) : EndsJoined(side.Shape());
        }
        return side.Featured(std::move(out), {}, scope, true);
    }

    // px3.Faces and px3.Wires on own parts: per part the elements picked (made by pick), the parts side by side; tol:
    // their ends at one point joined across the parts
    template <Kind3d K>
    Part3d PickedOf(const py::object &items, OptDouble tol, const py::object &id, const char *call,
                    Shape3d (*pick)(const Shape3d &, const std::vector<uint32_t> &)) {
        std::vector<Part3d *> bodies;
        std::vector<std::vector<uint32_t>> picked;
        const py::object given = Given(items);
        for (const py::handle h : py::isinstance<PartView<K>>(given) ? py::object(py::make_tuple(given)) : given) {
            if (!py::isinstance<PartView<K>>(h))
                throw py::type_error(std::string(call) + ": an item is no " + PartView<K>::word + " of a px3 part");
            const PartView<K> &v = h.cast<const PartView<K> &>();
            v.Body();
            const auto at = std::find(bodies.begin(), bodies.end(), v.body);
            if (at == bodies.end()) {
                bodies.push_back(v.body);
                picked.push_back({v.i});
            } else
                picked[(size_t)(at - bodies.begin())].push_back(v.i);
        }
        if (bodies.empty())
            throw py::value_error(std::string(call) + ": nothing to join; give " + PartView<K>::word + "s");
        const std::string scope = ScopeArg(id, call);
        std::vector<Part3d> parts;
        {
            py::gil_scoped_release release;
            for (size_t k = 0; k < bodies.size(); ++k)
                parts.emplace_back(pick(bodies[k]->Shape(), picked[k]), "");
        }
        const Part3d side = Part3d::Combined(Combination::Compound, std::move(parts), scope);
        return tol ? EndsJoinedPart(side, tol, scope, std::string("px3.") + call) : side;
    }

    // a surface's profile of edges that lie in no plane, or (across) in one square to that direction: its part's shape
    const Shape3d *SpatialChainOf(const py::object &profile, const std::optional<Vector3> &across = std::nullopt) {
        if (!py::isinstance<Part3d>(profile))
            return nullptr;
        const Shape3d &s = profile.cast<const Part3d &>().Shape();
        if (!s.Faces().empty())
            return nullptr;
        const std::optional<Wire> flat = FlatWireOf(s);
        // OCC's test of an axis along the profile's normal, as `AxisOf`'s
        return !flat || (across && Norm(Cross(flat->Axes().Normal(), Normalized(*across))) <= 1e-9) ? &s : nullptr;
    }

    // px3's wires of a surface's profile (solid=False): a planex Wire, a sketch's wires, or a px3 part of flat curves (px3
    // on OCC reads it as px.FromOCC does)
    std::vector<Wire> ProfileWires(const py::object &x, const std::string &call) {
        const py::object profile = Given(x);
        if (IsChain(profile))
            return {PlanarWireOf(profile, {}, call)};
        if (IsA<Wire>(profile))
            return {profile.cast<Wire>()};
        if (py::hasattr(profile, "_axes") && py::hasattr(profile, "Wires")) {
            std::vector<Wire> wires = profile.attr("Wires")().cast<std::vector<Wire>>();
            if (wires.empty())
                throw py::value_error(call + "(profile): the profile has no wire");
            return wires;
        }
        if (!py::isinstance<Part3d>(profile))
            NotOwnYet("px3." + call + "(solid=False) of anything but a planex Wire, Sketch or QuickSketch or a flat px3 part");
        const std::optional<Wire> w = FlatWireOf(profile.cast<const Part3d &>().Shape());
        if (!w)
            throw py::value_error(call + "(profile): the curves lie in no plane; a profile is flat");
        return {*w};
    }

    // what px3.Part.Intersection meets: the body, a shape, faces (their shells) or edges (their curves) of one part; none
    // for a plane
    std::optional<Shape3d> SectionOperand(const py::object &x) {
        const py::object given = Given(x);
        if (py::isinstance<Part3d>(given))
            return given.cast<const Part3d &>().Shape();
        const py::object items = py::isinstance<PartView<Kind3d::Face>>(given) || py::isinstance<PartView<Kind3d::Edge>>(given) ? py::object(py::make_tuple(given)) : given;
        if (!py::isinstance<py::list>(items) && !py::isinstance<py::tuple>(items))
            return std::nullopt;
        if (py::len(items) == 0)
            throw py::value_error("Intersection: an operand chooses nothing");
        const bool isFaces = py::isinstance<PartView<Kind3d::Face>>(items[py::int_(0)]);
        const Part3d *body = nullptr;
        std::vector<uint32_t> picked;
        for (const py::handle h : items) {
            if (isFaces ? !py::isinstance<PartView<Kind3d::Face>>(h) : !py::isinstance<PartView<Kind3d::Edge>>(h))
                NotOwnYet("px3.Part.Intersection of a point or of faces and edges mixed");
            const Part3d &b = isFaces ? h.cast<const PartView<Kind3d::Face> &>().Body() : h.cast<const PartView<Kind3d::Edge> &>().Body();
            if (body && body != &b)
                NotOwnYet("px3.Part.Intersection of elements of several parts as one operand");
            body = &b;
            picked.push_back(isFaces ? h.cast<const PartView<Kind3d::Face> &>().i : h.cast<const PartView<Kind3d::Edge> &>().i);
        }
        return isFaces ? ShellsOf(body->Shape(), picked) : CurvesOf(body->Shape(), picked);
    }

    // a view of px3.Part.Combine: a planex Wire, a sketch with one wire, or a part's edges end to end (a flat chain as the
    // wire on its plane), seen along the direction given or its plane's normal
    CurveView CurveViewArg(const py::object &curve, const py::object &direction, const std::string &call) {
        CurveView view;
        const bool isSketch = py::hasattr(curve, "_axes") && py::hasattr(curve, "Wires");
        if (IsA<Wire>(curve))
            view.curve = curve.cast<Wire>();
        else if (isSketch) {
            const std::vector<Wire> wires = curve.attr("Wires")().cast<std::vector<Wire>>();
            if (wires.size() != 1)
                throw py::value_error(call + ": the sketch has " + std::to_string(wires.size()) + " wires; a view is one curve");
            view.curve = wires.front();
        } else {
            const std::vector<Curve<double, Vector3>> cs = ChainCurves(curve, {}, call);
            const EdgeRef first = ChainOf(curve).front();
            std::vector<uint32_t> picked;
            for (const EdgeRef &e : ChainOf(curve))
                picked.push_back(e.i);
            const bool isStraight = cs.size() == 1 && cs[0].degree == 1;
            const bool isOnePart = std::ranges::all_of(ChainOf(curve), [&](const EdgeRef &e) { return &e.Body() == &first.Body(); });
            std::optional<Wire> flat;
            if (!isStraight && isOnePart)
                flat = FlatWireOf(CurvesOf(first.Body().Shape(), picked));
            if (flat)
                view.curve = *flat;
            else {
                view.curve = cs;
                if (direction.is_none())
                    throw py::value_error(call + ": a curve that lies in no one plane gives no direction it is seen along; give directions=");
            }
        }
        const Wire *flat = std::get_if<Wire>(&view.curve);
        const Vector3 d = direction.is_none() ? flat->Axes().Normal() : *XYZArg(direction, call + "(directions=)");
        if (!(Norm(d) > 0.0))
            throw py::value_error(call + "(directions=): the direction is (0, 0, 0)");
        view.direction = Normalized(d);
        return view;
    }

    // a curve of one edge or a point is named by its id itself, its other elements under it (id.Vertex.1, id.Edge.2)
    Part3d CurveOf(Shape3d shape, const std::string &id, bool isOne) {
        const Properties named = ChangedProperties(nullptr, [&](ShapeProperties &q) { q.id = id; });
        if (isOne && shape.Edges().empty())
            shape.SetVertexProps(0, named);
        if (isOne && shape.Edges().size() == 1)
            shape.SetEdgeProps(0, named);
        return Part3d(std::move(shape), id);
    }

    Shape3d OneEdge(const Curve3d &curve, const Vector3 &a, const Vector3 &b) { return ChainShape({curve}, {a, b}); }

    const Edge3d &EdgeOf(const PartView<Kind3d::Edge> &v) { return v.Body().Shape().Edges()[v.i]; }

    py::tuple PointTangent(const Vector3 &p, const Vector3 &tangent) { return py::make_tuple(Tuple3(p), Tuple3(tangent)); }

    // where the cutter meets the curve: a point, edges (of a curve or a body), faces, a part's body (its faces) or a plane
    std::vector<CurveCut> CurveCuts(const Shape3d &curve, const py::object &cutter, const std::string &call) {
        if (IsOneXYZ(cutter))
            return CutsAtPoint(curve, Pnt3(cutter.cast<std::array<double, 3>>()));
        py::list items;
        if (py::isinstance<py::list>(cutter))
            items = cutter;
        else if (py::isinstance<PartView<Kind3d::Edge>>(cutter) || py::isinstance<PartView<Kind3d::Face>>(cutter))
            items.append(cutter);
        std::vector<const Face3d *> faces;
        if (py::isinstance<Part3d>(cutter))
            for (const Face3d &f : cutter.cast<const Part3d &>().Shape().Faces())
                faces.push_back(&f);
        else if (items.empty())
            return CutsAtPlane(curve, AxesArg(cutter, call));
        else if (py::isinstance<PartView<Kind3d::Edge>>(items[0])) {
            std::vector<const Edge3d *> edges;
            for (const py::handle v : items)
                edges.push_back(&EdgeOf(v.cast<const PartView<Kind3d::Edge> &>()));
            return CutsAtEdges(curve, edges);
        } else
            for (const py::handle v : items) {
                const PartView<Kind3d::Face> &view = v.cast<const PartView<Kind3d::Face> &>();
                faces.push_back(&view.Body().Shape().Faces()[view.i]);
            }
        return CutsAtFaces(curve, faces);
    }

    // the box of what a curve is made longer until: a point, edges, faces, a part's body; of a plane its origin
    BBox3 TargetBox(const py::object &target) {
        BBox3 box;
        if (IsOneXYZ(target)) {
            box.Grow(Pnt3(target.cast<std::array<double, 3>>()));
            return box;
        }
        py::list items;
        if (py::isinstance<py::list>(target))
            items = target;
        else if (py::isinstance<PartView<Kind3d::Edge>>(target) || py::isinstance<PartView<Kind3d::Face>>(target))
            items.append(target);
        if (py::isinstance<Part3d>(target)) {
            const Part3d &part = target.cast<const Part3d &>();
            for (uint32_t k = 0; k < (uint32_t)part.Count(Kind3d::Face); ++k)
                box.Grow(part.BoxAt(Kind3d::Face, k));
        } else if (items.empty())
            box.Grow(AxesArg(target, "Extend").Origin());
        for (const py::handle v : items)
            box.Grow(py::isinstance<PartView<Kind3d::Edge>>(v) ? EdgeOf(v.cast<const PartView<Kind3d::Edge> &>()).TightBox()
                                                              : v.cast<const PartView<Kind3d::Face> &>().Body().BoxAt(Kind3d::Face, v.cast<const PartView<Kind3d::Face> &>().i));
        return box;
    }

    // OCC's reach: twice the box of the edge and the target
    ExtendedCurve ExtendedUntil(const Edge3d &e, const std::array<Vector3, 2> &ends, bool atEnd, const py::object &target, bool curvature) {
        BBox3 box = TargetBox(target);
        box.Grow(e.TightBox());
        const ExtendedCurve longer = Extended(e, ends, atEnd, 2.0 * Norm(box.hi - box.lo), curvature, true);
        const Shape3d alone = OneEdge(longer.curve, atEnd ? ends[0] : longer.far, atEnd ? longer.far : ends[1]);
        return CutBack(longer, ends[atEnd], atEnd, CurveCuts(alone, target, "Extend"));
    }

    std::array<Vector3, 2> EndsOf(const Shape3d &s, const Edge3d &e) { return {s.Vertices()[e.start].point, s.Vertices()[e.end].point}; }

    // a curve of one edge with that edge's properties, from ends[0] to ends[1]
    Part3d OneEdgePart(const Curve3d &curve, const std::array<Vector3, 2> &ends, const Properties &props) {
        Shape3d shape = OneEdge(curve, ends[0], ends[1]);
        shape.SetEdgeProps(0, props);
        return Part3d(std::move(shape), "");
    }

    // px3's curves in space on the own kernel: the OCC module's calls of the same names on own edges
    // px3.Projection on the own kernel along a direction: each curve (exact NURBS) swept along the direction past the
    // face both ways into a ruled sheet (the ruled loft of two copies), cut with the face alone: the cut's edges the
    // curve, each with its curve's props. nearest: of two pieces of one curve's sheet over a common stretch of the curve
    // (the sheet's u), the one nearer the curve (the sheet's v from its middle)
    Shape3d ProjectedCurves(const std::vector<Curve<double, Vector3>> &cs, const std::vector<Properties> &props, const PartView<Kind3d::Face> &face,
                            const Vector3 &d, bool nearest) {
        const Shape3d target = FaceAlone(face.Body().Shape(), (uint32_t)face.i, "Projection");
        const BBox3 box = target.Faces()[0].Box();
        const Vector3 middle = (box.lo + box.hi) * 0.5;
        double reach = Norm(box.hi - box.lo);
        for (const Curve<double, Vector3> &c : cs)
            reach = std::max({reach, 2.0 * Norm(c.poles.front() - middle), 2.0 * Norm(c.poles.back() - middle)});
        Shape3d out;
        std::vector<Vector3> made;
        const auto vertexAt = [&](const Vector3 &p) {
            for (uint32_t k = 0; k < (uint32_t)made.size(); ++k)
                if (made[k] == p)
                    return k;
            made.push_back(p);
            return out.AddVertex(p);
        };
        for (size_t n = 0; n < cs.size(); ++n) {
            Curve<double, Vector3> low = cs[n], high = cs[n];
            for (Vector3 &p : low.poles)
                p = p - d * reach;
            for (Vector3 &p : high.poles)
                p = p + d * reach;
            const Shape3d sheet = Loft({Chain3{{low}}, Chain3{{high}}}, false, LoftCoupling::Auto, true, {}, {}, std::nullopt, "Projection");
            const ssi::CutEdges cuts = ssi::Intersection(sheet, target);
            if (cuts.refused)
                throw py::value_error("Projection: " + *cuts.refused);
            // each piece's stretch along the curve (the sheet's u), its offset from the curve across: on a closed curve's sheet a
            // piece whose middle lies outside its ends' stretch runs across the seam, from the larger end on by a turn
            struct Piece {
                size_t k;
                double u0, u1, off;
            };
            std::vector<Piece> pieces;
            double period = 0.0;
            for (size_t k = 0; k < cuts.edges.size(); ++k) {
                const ssi::CutEdge &x = cuts.edges[k];
                const Face3d &on = sheet.Faces()[x.a];
                const BSplineMap &map = std::get<BSplineMap>(on.Map());
                const double v0 = map.vKnots.front() * map.vScale, v1 = map.vKnots.back() * map.vScale;
                const Vertex a = on.UVOf(cuts.points[x.start]), b = on.UVOf(cuts.points[x.end]), m = on.UVOf(Edge3d{x.curve, 0, 1}.PointAlong(0.5));
                const double lo = std::min(a.x, b.x), hi = std::max(a.x, b.x);
                period = cs[n].poles.front() == cs[n].poles.back() ? (map.uKnots[map.UCount()] - map.uKnots[map.uDegree]) * map.uScale : 0.0;
                const bool isAcross = period > 0.0 && !(lo < m.x && m.x < hi);
                pieces.push_back({k, isAcross ? hi : lo, isAcross ? lo + period : hi, std::abs((m.y - v0) / (v1 - v0) - 0.5)});
            }
            const auto overlaps = [&](const Piece &p, const Piece &q) {
                for (const double shift : period > 0.0 ? std::vector<double>{-period, 0.0, period} : std::vector<double>{0.0})
                    if (q.u0 + shift < p.u1 && p.u0 < q.u1 + shift)
                        return true;
                return false;
            };
            for (const Piece &p : pieces) {
                if (nearest && std::any_of(pieces.begin(), pieces.end(), [&](const Piece &q) { return q.off < p.off && overlaps(p, q); }))
                    continue;
                const ssi::CutEdge &x = cuts.edges[p.k];
                out.Add(Edge3d{x.curve, vertexAt(cuts.points[x.start]), vertexAt(cuts.points[x.end]), {}, props[n]});
            }
        }
        if (out.Edges().empty())
            throw py::value_error("Projection: the curve projected along the direction misses the face");
        return out;
    }

    void BindCurves(py::module_ &m) {
        using Point = std::array<double, 3>;
        using EdgeView = PartView<Kind3d::Edge>;
        m.def("_CurveVertex", [](const Point &p, const std::string &id) { return CurveOf(PointShape(Pnt3(p)), id, true); }, py::arg("point"),
              py::arg("id"));
        m.def("_CurveLine", [](const Point &a, const Point &b, const std::string &id) {
            return CurveOf(OneEdge(FreeLineBetween(Pnt3(a), Pnt3(b)), Pnt3(a), Pnt3(b)), id, true);
        }, py::arg("a"), py::arg("b"), py::arg("id"));
        m.def("_ArcThrough", [](const Point &a, const Point &through, const Point &b, const std::string &id) {
            return CurveOf(OneEdge(FreeArcThrough(Pnt3(a), Pnt3(through), Pnt3(b)), Pnt3(a), Pnt3(b)), id, true);
        }, py::arg("a"), py::arg("through"), py::arg("b"), py::arg("id"));
        m.def("_ArcAround", [](const Point &a, const Point &b, const Point &center, bool longWay, const std::string &id) {
            const Arc3d arc = FreeArcAround(Pnt3(a), Pnt3(b), Pnt3(center), longWay);
            return CurveOf(OneEdge(arc, Pnt3(a), arc.End()), id, true);
        }, py::arg("a"), py::arg("b"), py::arg("center"), py::arg("long_way"), py::arg("id"));
        m.def("_ArcLeaving", [](const Point &a, const Point &tangent, const Point &b, const std::string &id) {
            return CurveOf(OneEdge(FreeArcLeaving(Pnt3(a), Vec3(tangent), Pnt3(b)), Pnt3(a), Pnt3(b)), id, true);
        }, py::arg("a"), py::arg("tangent"), py::arg("b"), py::arg("id"));
        m.def("_ArcOfRadius", [](const Point &a, const Point &b, double r, const Point &normal, bool longWay, const std::string &id) {
            if (r == 0.0)
                throw py::value_error("Arc: the radius is 0");
            return CurveOf(OneEdge(FreeArcOfRadius(Pnt3(a), Pnt3(b), r, Normalized(Vec3(normal)), longWay), Pnt3(a), Pnt3(b)), id, true);
        }, py::arg("a"), py::arg("b"), py::arg("r"), py::arg("normal"), py::arg("long_way"), py::arg("id"));
        m.def("_PolylineCurve", [](const std::vector<Point> &points, bool closed, const std::map<size_t, double> &radii, const std::string &id) {
            std::vector<Vector3> at;
            for (const Point &p : points)
                at.push_back(Pnt3(p));
            return CurveOf(PolylineShape(at, closed, radii), id, false);
        }, py::arg("points"), py::arg("closed"), py::arg("radii"), py::arg("id"));
        m.def("_SplineCurve", [](const std::vector<Point> &points, bool periodic, double tol, const std::map<size_t, Point> &tangents,
                                 const py::object &style, const std::optional<std::map<size_t, double>> &tensions,
                                 const std::optional<std::map<size_t, double>> &radii, const std::string &id) {
            std::vector<Vector3> at;
            for (const Point &p : points)
                at.push_back(Pnt3(p));
            std::map<size_t, Vector3> given;
            for (const auto &[i, t] : tangents)
                given[i] = Vec3(t);
            const Curve3d curve = FreeSplineThrough(at, given, periodic, tol, StyleArg(style, "Spline"), TangentSettingsArg(tensions, radii, "Spline"));
            return CurveOf(periodic ? ChainShape({curve}, {at.front()}) : OneEdge(curve, at.front(), at.back()), id, true);
        }, py::arg("points"), py::arg("periodic"), py::arg("tol"), py::arg("tangents"), py::arg("style"), py::arg("tensions"),
           py::arg("curvature_radii"), py::arg("id"));
        m.def("_ConnectCurve", [](const Point &p0, const Point &t0, const Point &k0, const Point &p1, const Point &t1, const Point &k1, bool curvature,
                                  double tension0, double tension1, const std::string &id) {
            if (!(tension0 > 0.0) || !(tension1 > 0.0))
                throw py::value_error("Connect: a tension is positive");
            const Curve3d curve = FreeConnect(Pnt3(p0), Vec3(t0), Vec3(k0), Pnt3(p1), Vec3(t1), Vec3(k1), curvature, tension0, tension1);
            return CurveOf(OneEdge(curve, Pnt3(p0), Pnt3(p1)), id, true);
        }, py::arg("p0"), py::arg("t0"), py::arg("k0"), py::arg("p1"), py::arg("t1"), py::arg("k1"), py::arg("curvature"), py::arg("tension0"),
           py::arg("tension1"), py::arg("id"));
        m.def("_ProjectCurve", [](const Part3d &curve, const PartView<Kind3d::Face> &face, const std::optional<std::array<double, 3>> &direction, bool nearest, const std::string &id) {
            const Shape3d &s = curve.Shape();
            std::vector<Curve<double, Vector3>> cs;
            for (const Edge3d &e : s.Edges()) {
                const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, {s.Vertices()[e.start].point, s.Vertices()[e.end].point});
                if (!c)
                    NotOwnYet("px3.Part.Projection of a curve on a fillet's surface");
                cs.push_back(*c);
            }
            // no direction: the normal of the plane the curve's poles lie in (the polygon's area vector, every pole within the
            // rounding of that plane), refused where they lie in none
            const auto planeNormal = [&] {
                std::vector<Vector3> poles;
                for (const Curve<double, Vector3> &c : cs)
                    poles.insert(poles.end(), c.poles.begin(), c.poles.end());
                Vector3 area;
                for (size_t k = 0; k < poles.size(); ++k)
                    area = area + Cross(poles[k], poles[(k + 1) % poles.size()]);
                if (!(Norm(area) > 0.0))
                    throw py::value_error("Projection: the curve lies in no plane (a straight curve gives none): give direction=");
                const Vector3 n = Normalized(area);
                for (const Vector3 &p : poles)
                    if (std::abs(Dot(p - poles[0], n)) > ssi::PointRounding(Norm(p)))
                        throw py::value_error("Projection: the curve lies in no plane, which gives no direction: give direction=");
                return n;
            };
            const Vector3 d = direction ? Normalized(Pnt3(*direction)) : planeNormal();
            Shape3d out = ProjectedCurves(cs, std::vector<Properties>(cs.size()), face, d, nearest);
            const bool isOne = out.Edges().size() == 1;
            return CurveOf(std::move(out), id, isOne);
        }, py::arg("curve"), py::arg("face"), py::arg("direction"), py::arg("nearest"), py::arg("id"));
        m.def("_SectionCurve", [](const py::object &a, const py::object &b, const std::string &id) {
            const std::optional<Shape3d> sa = SectionOperand(a), sb = SectionOperand(b);
            if (!sa && !sb)
                throw py::value_error("Intersection: two planes; give a face or a body for one of them");
            if ((!sa && sb->Faces().empty()) || (!sb && sa->Faces().empty()))
                NotOwnYet("px3.Part.Intersection of a curve and a plane");
            const Shape3d first = sa ? *sa : CutterArg(Part3d(*sb, ""), a, "Intersection");
            const Shape3d second = sb ? *sb : CutterArg(Part3d(first, ""), b, "Intersection");
            Shape3d out;
            {
                py::gil_scoped_release release;
                out = SectionOf(first, second, "Intersection");
            }
            // as px3 on OCC: its section is a compound, one point alone a vertex
            const bool isOne = out.Edges().empty() && out.Vertices().size() == 1;
            return CurveOf(std::move(out), id, isOne);
        }, py::arg("a"), py::arg("b"), py::arg("id"));
        m.def("_CombineCurve", [](const py::object &a, const py::object &b, const std::array<py::object, 2> &directions, const std::string &id) {
            Shape3d out = CombinedCurve({CurveViewArg(a, directions[0], "Combine"), CurveViewArg(b, directions[1], "Combine")}, "Combine");
            const bool isOne = out.Edges().size() == 1;
            return CurveOf(std::move(out), id, isOne);
        }, py::arg("a"), py::arg("b"), py::arg("directions"), py::arg("id"));
        m.def("_CutCurve", [](const Part3d &curve, const py::object &cutter, const py::list &through, const std::string &id) {
            return Part3d(SplitCurve(curve.Shape(), CurveCuts(curve.Shape(), cutter, "Split"), PointsArg(through), id), id);
        }, py::arg("curve"), py::arg("cutter"), py::arg("through"), py::arg("id"));
        m.def("_TrimCurve", [](const Part3d &curve, const py::object &cutter, const py::list &through, const Point &near, bool reverse, const std::string &id) {
            return Part3d(TrimCurve(curve.Shape(), CurveCuts(curve.Shape(), cutter, "Trim"), PointsArg(through), Pnt3(near), reverse, id), id);
        }, py::arg("curve"), py::arg("cutter"), py::arg("through"), py::arg("near"), py::arg("reverse"), py::arg("id"));
        // px3.Part.Fillet of curves: the arc a curve of its own, each edge's kept piece a curve of one edge with its properties
        m.def("_FilletCorner", [](const EdgeView &a, const EdgeView &b, const Point &corner, double r, bool curvature, const std::string &id) {
            if (!(r > 0.0))
                throw py::value_error("Fillet: the radius " + NumberText(r) + " is not above 0");
            const Edge3d &ea = EdgeOf(a), &eb = EdgeOf(b);
            const RoundedCorner c = CornerRounded(ea, EndsOf(a.Body().Shape(), ea), eb, EndsOf(b.Body().Shape(), eb), Pnt3(corner), r, curvature);
            return py::make_tuple(CurveOf(OneEdge(c.arc, c.arcEnds[0], c.arcEnds[1]), id, true),
                                  OneEdgePart(c.keptA, c.endsA, ea.props), OneEdgePart(c.keptB, c.endsB, eb.props));
        }, py::arg("a"), py::arg("b"), py::arg("corner"), py::arg("r"), py::arg("curvature"), py::arg("id"));
        m.def("_ReplaceEdges", [](const Part3d &curve, const std::vector<EdgeView> &olds, const std::vector<Part3d> &news, const std::string &id) {
            std::vector<uint32_t> at;
            std::vector<const Shape3d *> by;
            for (size_t k = 0; k < olds.size(); ++k) {
                at.push_back(olds[k].i);
                by.push_back(&news[k].Shape());
            }
            return Part3d(EdgesReplaced(curve.Shape(), at, by), id);
        }, py::arg("curve"), py::arg("olds"), py::arg("news"), py::arg("id"));
        // px3.Part.Extend: the curve's first or last edge made longer (its id kept), by a length or until the target past
        // its end, extended first by twice the box of both (OCC's reach)
        m.def("_ExtendCurve", [](const Part3d &curve, bool atEnd, const py::object &by, bool curvature, const std::string &id) {
            const Shape3d &s = curve.Shape();
            const uint32_t k = atEnd ? (uint32_t)s.Edges().size() - 1 : 0;
            const Edge3d &e = s.Edges()[k];
            const std::array<Vector3, 2> ends = EndsOf(s, e);
            if (IsNumber(by) && !(by.cast<double>() > 0.0))
                throw py::value_error("Extend: the length " + NumberText(by.cast<double>()) + " is not above 0");
            const ExtendedCurve made = IsNumber(by) ? Extended(e, ends, atEnd, by.cast<double>(), curvature) : ExtendedUntil(e, ends, atEnd, by, curvature);
            Shape3d one = OneEdge(made.curve, atEnd ? ends[0] : made.far, atEnd ? made.far : ends[1]);
            one.SetEdgeProps(0, e.props);
            return Part3d(EdgesReplaced(s, {k}, {&one}), id);
        }, py::arg("curve"), py::arg("at_end"), py::arg("by"), py::arg("curvature"), py::arg("id"));
        m.def("_ExtendedSurfacePoints", [](const PartView<Kind3d::Face> &v, size_t side, double by) {
            const BSplineMap &was = std::get<BSplineMap>(v.Body().Shape().Faces()[v.i].Map());
            const BSplineMap made = was.Extended(side, by);
            const Vertex lo{was.uScale * was.uKnots[was.uDegree], was.vScale * was.vKnots[was.vDegree]},
                hi{was.uScale * was.uKnots[was.UCount()], was.vScale * was.vKnots[was.VCount()]}, size = hi - lo;
            py::list before, after, past;
            for (int i = 0; i <= 8; ++i)
                for (int j = 0; j <= 8; ++j) {
                    const Vertex uv{lo.x + size.x * i / 8.0, lo.y + size.y * j / 8.0};
                    before.append(Tuple3(was.ToXYZ(uv)));
                    after.append(Tuple3(made.ToXYZ(uv)));
                }
            // from by inside the border to by past it, across the border's middle
            for (int k = 0; k <= 8; ++k) {
                const double t = by * (k - 4) / 4.0 * 0.5;
                const Vertex middle = (lo + hi) * 0.5;
                past.append(Tuple3(made.ToXYZ(side < 2 ? Vertex{middle.x, side == 1 ? hi.y + t : lo.y - t} : Vertex{side == 3 ? hi.x + t : lo.x - t, middle.y})));
            }
            return py::make_tuple(before, after, past);
        }, py::arg("face"), py::arg("side"), py::arg("by"),
              "_ExtendedSurfacePoints(face, side: int, by: float) -> tuple\n\ntest hook: a B-spline face's surface made longer past a border (0, 1: low, high v; 2, 3: low, "
              "high u): points on it before, the same (u, v) after, and points across the border");
        m.def("_PointAlong", [](const EdgeView &v, double fraction) {
            const Shape3d &s = v.Body().Shape();
            const Edge3d &e = EdgeOf(v);
            if (fraction == 0.0 || fraction == 1.0)
                return PointTangent(s.Vertices()[fraction == 0.0 ? e.start : e.end].point, e.TangentAlong(fraction));
            return PointTangent(e.PointAlong(fraction), e.TangentAlong(fraction));
        }, py::arg("edge"), py::arg("fraction"));
        m.def("_NearestOn", [](const EdgeView &v, const Point &p) {
            const Edge3d &e = EdgeOf(v);
            if (std::holds_alternative<Spline3d>(e.curve))
                NotOwnYet("the nearest point on a body edge that is a spline");
            const double t = e.NearestFraction(Pnt3(p));
            return PointTangent(e.PointAtFraction(t), Normalized(e.TangentAtFraction(t)));
        }, py::arg("edge"), py::arg("point"));
        m.def("_CurvatureAt", [](const EdgeView &v, double fraction) {
            if (std::holds_alternative<Spline3d>(EdgeOf(v).curve))
                NotOwnYet("the curvature of a body edge that is a spline");
            return Tuple3(EdgeOf(v).CurvatureAlong(fraction));
        }, py::arg("edge"), py::arg("fraction"));
        m.def("_CenterOf", [](const EdgeView &v) -> py::object {
            const std::optional<Vector3> c = EdgeOf(v).Center();
            return c ? py::object(Tuple3(*c)) : py::object(py::none());
        }, py::arg("edge"));
        m.def("_IsStraight", [](const EdgeView &v) { return EdgeOf(v).IsLine(); }, py::arg("edge"));
        m.def("_CurvePoles", [](const EdgeView &v) -> py::object {
            const FreeSpline3d *s = std::get_if<FreeSpline3d>(&EdgeOf(v).curve);
            if (!s)
                return py::none();
            py::list poles;
            for (const Vector3 &p : s->curve.poles)
                poles.append(Tuple3(p));
            return py::make_tuple(poles, s->curve.knots, s->curve.degree);
        }, py::arg("edge"), "_CurvePoles(edge: EdgeView) -> tuple | None\n\ntest hook: (poles, knots, degree) of a free spline edge");
        m.def("_FaceCurvatureAt", [](const PartView<Kind3d::Face> &v, const Point &at) {
            const Face3d &f = v.Body().Shape().Faces()[v.i];
            const Vector3 p = Pnt3(at), foot = ToXYZ(f.Map(), ToUV(f.Map(), p));
            if (Norm(foot - p) > std::max(f.Tolerance(), ssi::PointRounding(Norm(p))))
                throw py::value_error("the curvature at a point: it lies " + NumberText(Norm(foot - p), 3) + " off " + v.Body().IdAt(Kind3d::Face, v.i));
            if (const ConeMap *cone = std::get_if<ConeMap>(&f.Map()); cone && Norm(p - cone->frame.Origin()) <= ssi::PointRounding(Norm(p)))
                throw py::value_error("the curvature at a point: a cone's tip has none");
            const FaceCurvature k = FaceCurvature::At(f.Map(), p, v.Body().OutwardNormal(v.i, p));
            py::dict out;
            out["k1"] = k.k1;
            out["k2"] = k.k2;
            out["d1"] = Tuple3(k.d1);
            out["d2"] = Tuple3(k.d2);
            out["gaussian"] = k.Gaussian();
            out["mean"] = k.Mean();
            out["normal"] = Tuple3(k.normal);
            return out;
        }, py::arg("face"), py::arg("point"),
              "_FaceCurvatureAt(face, point) -> dict\n\nthe principal curvatures k1 >= k2 and their directions, the Gaussian and the mean at a point of a face, against its outward "
              "normal (a ball of radius r: -1 / r); where k1 = k2 any two directions do");
        m.def("_ContinuityAlong", [](const EdgeView &v) {
            const EdgeContinuity c = EdgeContinuity::Along(v.Body().Shape(), v.i);
            const auto miss = [](const EdgeContinuity::Miss &m) {
                py::dict out;
                out["most"] = m.most;
                out["where"] = Tuple3(m.where);
                out["bound"] = m.bound ? py::object(py::float_(*m.bound)) : py::object(py::none());
                return out;
            };
            py::dict out;
            out["gap"] = miss(c.gap);
            out["angle"] = miss(c.angle);
            out["curvature"] = c.curvature ? py::object(miss(*c.curvature)) : py::object(py::none());
            return out;
        }, py::arg("edge"),
              "_ContinuityAlong(edge) -> dict\n\ngap, angle (radians) and curvature jump of the two faces along their shared edge, each with the largest found (most, where) and "
              "the bound proven for the whole edge or None; curvature None across a crease");
        m.def("_NormalNear", [](const PartView<Kind3d::Face> &v, const Point &p) { return Tuple3(v.Body().OutwardNormal(v.i, Pnt3(p))); },
              py::arg("face"), py::arg("point"));
        m.def("_FirstHit", [](const Point &from, const Point &dir, const py::object &target) -> py::object {
            const Vector3 origin = Pnt3(from), d = Vec3(dir);
            std::optional<double> hit;
            if (py::isinstance<PartView<Kind3d::Face>>(target))
                hit = target.cast<const PartView<Kind3d::Face> &>().Body().FirstHit(origin, d, {target.cast<const PartView<Kind3d::Face> &>().i});
            else if (py::isinstance<Part3d>(target)) {
                const Part3d &part = target.cast<const Part3d &>();
                std::vector<uint32_t> faces(part.Count(Kind3d::Face));
                for (uint32_t k = 0; k < (uint32_t)faces.size(); ++k)
                    faces[k] = k;
                hit = part.FirstHit(origin, d, faces);
            } else
                hit = HitOnPlane(origin, d, AxesArg(target, "Line(until=)"));
            return hit ? py::object(Tuple3(origin + d * *hit)) : py::object(py::none());
        }, py::arg("point"), py::arg("dir"), py::arg("target"));
    }


    // a part is numbered when a call makes it, not at the first look at its id
    inline void Counted(Part3d &p) { p.Id(); }
    inline void Counted(std::vector<Part3d> &parts) {
        for (Part3d &p : parts)
            p.Id();
    }

    // the module's functions; those that give a part give it numbered
    struct Calls {
        py::module_ &of;

        template <class F, class... Extra>
        void def(const char *name, F f, const Extra &...extra) {
            if constexpr (std::is_class_v<F>)
                Def(name, f, &F::operator(), extra...);
            else
                of.def(name, f, extra...);
        }

    private:
        template <class F, class R, class... A, class... Extra>
        void Def(const char *name, F f, R (F::*)(A...) const, const Extra &...extra) {
            if constexpr (std::is_same_v<R, Part3d> || std::is_same_v<R, std::vector<Part3d>>)
                of.def(name, [f](A... a) -> R {
                    R made = f(std::forward<A>(a)...);
                    Counted(made);
                    return made;
                }, extra...);
            else
                of.def(name, f, extra...);
        }
    };

}

// px3's part and its views on the own kernel, beside the OCC-based ones (planex._planex._px3) until px3's calls move here
void BindPx3Own(py::module_ &core) {
    py::options options;
    options.disable_function_signatures();
    py::class_<Shape3d>(core, "_Shape3d").def(py::init<>());
    py::module_ own = core.def_submodule("_px3own", "px3's parts on planex's own kernel");
    Calls m{own};
    py::class_<Part3d> part(own, "Shape",
                            "A 3D part on planex's own kernel: a solid, several solids or a shell.\n\n"
                            "Its solids, faces, edges and vertices are views that know the part (part.faces, part.edges, "
                            "part.vertices); a name set on one is the part's. ToOCCShape() hands it to netgen.");
    using SolidView = PartView<Kind3d::Solid>;
    using FaceView = PartView<Kind3d::Face>;
    using EdgeView = PartView<Kind3d::Edge>;
    using VertexView = PartView<Kind3d::Vertex>;

    m.def("_Part", [](const Shape3d &shape, const std::string &scope) { return Part3d(shape, scope); }, py::arg("shape"), py::arg("scope"),
          "_Part(shape: _Shape3d, scope: str) -> Shape\n\ntest hook: the own shape as px3's part, numbered under scope");
    BindPrimitives<OwnPrimitives>(own);
    m.def("_Unify", [](const py::object &parts, bool, const py::object &id, const std::string &scope) {
        return CombinedArg(Combination::Unify, parts, id, scope, "Unify");
    }, py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none(), py::arg("scope") = "");
    m.def("_Intersect", [](const py::object &parts, bool, const py::object &id) { return CombinedArg(Combination::Intersect, parts, id, "", "Intersect"); },
          py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    m.def("_Subtract", [](const py::object &parts, bool, const py::object &id) { return CombinedArg(Combination::Subtract, parts, id, "", "Subtract"); },
          py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    m.def("_Glue", [](const py::object &parts, bool, const py::object &id) { return CombinedArg(Combination::Glue, parts, id, "", "Glue"); },
          py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    // surfaces sewn where their borders meet exactly: the own Unify of parts without solids (each edge of two parts with
    // the same ends and course one edge); curves joined where their ends meet exactly
    m.def("_Join", [](const py::object &given, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Join");
        size_t curves = 0, surfaces = 0;
        py::list parts;
        for (const py::handle h : given) {
            std::optional<Part3d> p = PartGiven(h);
            if (!p)
                throw py::type_error("Join: " + py::repr(h).cast<std::string>() + " is no px3 part, planex Face or Shape, or netgen shape");
            if (p->Count(Kind3d::Solid) > 0)
                throw std::invalid_argument("px3.Join: joins surfaces and curves; a part is a solid (combine solids with px3.Unify or px3.Glue)");
            ++(p->Count(Kind3d::Face) == 0 ? curves : surfaces);
            parts.append(py::cast(*std::move(p)));
        }
        if (curves > 0 && surfaces > 0)
            throw std::invalid_argument("px3.Join: the parts are surfaces and curves mixed; join surfaces and curves apart");
        if (curves == 0 && tol) {
            const std::string scope = ScopeArg(id, "Join");
            const Part3d side = CombinedArg(Combination::Compound, parts, py::none(), scope, "Join");
            return side.Featured(JoinedAcross(side.Shape(), *tol, "px3.Join"), {}, scope, true);
        }
        if (curves == 0)
            return CombinedArg(Combination::Unify, parts, id, "", "Join");
        const std::string scope = ScopeArg(id, "Join");
        return EndsJoinedPart(CombinedArg(Combination::Compound, parts, py::none(), scope, "Join"), tol, scope, "px3.Join");
    }, py::arg("parts"), py::arg("tol") = py::none(), py::arg("id") = py::none());
    m.def("_Faces", [](const py::object &faces, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Faces");
        const Part3d side = PickedOf<Kind3d::Face>(faces, std::nullopt, id, "Faces", ShellsOf);
        return tol ? side.Featured(JoinedAcross(side.Shape(), *tol, "px3.Faces"), {}, ScopeArg(id, "Faces"), true) : side;
    }, py::arg("faces"), py::arg("tol") = py::none(), py::arg("id") = py::none());
    // edges as a feature's profile: one chain in order; closed (a solid's) the face it bounds, else a part of its curves
    m.def("_EdgesProfile", [](const py::object &edges, bool isClosed, const std::string &call) -> py::object {
        const Shape3d chain = ChainInOrder(PickedOf<Kind3d::Edge>(edges, std::nullopt, py::str("Profile"), "Wires", CurvesOf).Shape(), call + "(profile)");
        const std::vector<Edge3d> &run = chain.Edges();
        if (isClosed && run.front().start != run.back().end)
            throw py::value_error(call + "(profile): the edges do not close; give a closed chain, or solid=False");
        const std::optional<Wire> flat = FlatWireOf(chain);
        if (isClosed && !flat)
            throw py::value_error(call + "(profile): the edges lie in no plane; a solid's profile is flat, solid=False takes them");
        return isClosed ? py::cast(Face(*flat)) : py::cast(Part3d(chain, "Profile"));
    }, py::arg("edges"), py::arg("closed"), py::arg("call"));
    m.def("_Wires", [](const py::object &edges, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Wires");
        return PickedOf<Kind3d::Edge>(edges, tol, id, "Wires", CurvesOf);
    }, py::arg("edges"), py::arg("tol") = py::none(), py::arg("id") = py::none());
    m.def("_Compound", [](const py::object &parts, const py::object &id, const std::string &scope) {
        return CombinedArg(Combination::Compound, parts, id, scope, "Compound");
    }, py::arg("parts"), py::arg("id") = py::none(), py::arg("scope") = "");
    m.def("Pad", [](const py::object &profile, const std::optional<double> &length, double length2, const py::object &dir, bool reverse,
                    const py::object &until, double offset, double draft, const py::object &face, const py::object &id) {
        const std::vector<Face> faces = ProfileFaces(profile, "Pad");
        const Prism3d c = PrismArg("Pad", faces.front().Axes().Normal(), length, length2, dir, reverse, until, offset, draft, face, false);
        const std::string scope = ScopeArg(id, "Pad");
        Shape3d all;
        {
            py::gil_scoped_release release;
            for (const Face &f : faces)
                all.Add(c.Of(f));
        }
        return Part3d(std::move(all), scope);
    }, py::arg("profile"), py::arg("length") = py::none(), py::arg("length2") = 0.0, py::arg("dir") = PlainAuto(), py::arg("reverse") = false,
          py::arg("until") = py::none(), py::arg("offset") = 0.0, py::arg("draft") = 0.0, py::arg("face") = py::none(), py::kw_only(),
          py::arg("id") = py::none(), "px3.Pad on the own kernel: see px3.Pad");
    m.def("Pocket", [](const py::object &target, const py::object &profile, const std::optional<double> &length, double length2, const py::object &dir,
                       bool reverse, const py::object &until, double offset, double draft, const py::object &face, const py::object &id) {
        const Part3d &body = TargetArg(target, "Pocket");
        const std::vector<Face> faces = ProfileFaces(profile, "Pocket");
        const Prism3d c = PrismArg("Pocket", faces.front().Axes().Normal(), length, length2, dir, reverse, until, offset, draft, face, true);
        const std::string scope = ScopeArg(id, "Pocket");
        std::vector<Shape3d> tools;
        for (const Face &f : faces) {
            Prism3d one = c;
            if (c.reach != Until::No) {
                const uint32_t reached = c.Reached(f, body.Shape());
                if (const PlaneMap *plane = std::get_if<PlaneMap>(&body.Shape().Faces()[reached].Map())) {
                    one.reach = Until::No;
                    one.plane = plane->frame;
                } else
                    one.surface = FaceAlone(body.Shape(), reached, "Pocket");
            }
            tools.push_back(one.Of(f));
        }
        return CutFrom(body, std::move(tools), scope, "Pocket(profile): the prism removes the whole target; use a smaller profile or length",
                       "Pocket(profile): the prism removes nothing from the target; check the profile's place, dir and reverse");
    }, py::arg("target"), py::arg("profile"), py::arg("length") = py::none(), py::arg("length2") = 0.0, py::arg("dir") = PlainAuto(),
          py::arg("reverse") = false, py::arg("until") = py::none(), py::arg("offset") = 0.0, py::arg("draft") = 0.0, py::arg("face") = py::none(),
          py::kw_only(), py::arg("id") = py::none(), "px3.Pocket on the own kernel: see px3.Pocket");
    m.def("_Hole", [](const py::object &target, const std::vector<std::array<double, 3>> &centers, const std::vector<double> &diameters,
                      const std::array<double, 3> &normal, const py::object &dir, bool reverse, const std::optional<double> &length, const py::object &until,
                      double offset, const std::optional<double> &pointAngle, const py::object &counterbore, const py::object &countersink, const py::object &id) {
        const Part3d &body = TargetArg(target, "Hole");
        const auto size = [](double v, const std::string &what) {
            if (!(v > 0.0) || !std::isfinite(v))
                throw py::value_error("Hole: " + what + " = " + NumberText(v) + ", a size is positive and finite");
            return v;
        };
        const Vector3 n = Normalized(Vector3{normal[0], normal[1], normal[2]});
        const std::optional<Vector3> given = IsPlainAuto(dir, "Hole", "dir") ? std::nullopt : XYZArg(dir, "Hole(dir)");
        const Vector3 d = given ? *given : n * -1.0;
        // OCC's Precision::Confusion, as px3 on OCC
        if (!(Norm(d) > 1e-7))
            throw py::value_error("Hole(dir): the direction is zero; give a direction that leaves the profile's plane, e.g. dir=(0, 0, 1)");
        Hole3d h;
        h.dir = Normalized(d) * (reverse ? -1.0 : 1.0);
        if (std::abs(Dot(h.dir, n)) <= 1e-9)
            throw py::value_error("Hole(dir): the direction runs parallel to the profile's plane; give one that leaves it, e.g. dir=(0, 0, 1)");
        std::tie(h.reach, h.plane, h.surface) = EndArg(until, "Hole");
        if (offset != 0.0 && h.surface)
            throw py::value_error("Hole(until=, offset=): offset= with a curved face is not available yet");
        const bool isEndGiven = h.reach != Until::No || h.plane || h.surface;
        if (length && isEndGiven)
            throw py::value_error("Hole: give a length or until=, not both");
        if (length && !(*length > 0.0 && std::isfinite(*length)))
            throw py::value_error("Hole: length = " + NumberText(*length) + ", a length is positive and finite");
        if (offset != 0.0 && !isEndGiven)
            throw py::value_error("Hole(offset=): offset= moves the end given by until=");
        h.length = length;
        h.offset = offset;
        if (pointAngle) {
            if (!(*pointAngle > 0.0 && *pointAngle < 180.0))
                throw py::value_error("Hole(point_angle=): " + NumberText(*pointAngle) + ", the drill point's angle is in (0, 180) degrees");
            h.pointAngle = *pointAngle * std::numbers::pi / 180.0;
        }
        if (!counterbore.is_none() && !countersink.is_none())
            throw py::type_error("Hole: give counterbore= or countersink=, not both");
        if (!counterbore.is_none()) {
            const auto [cd, depth] = counterbore.cast<std::pair<double, double>>();
            h.counterbore = std::pair{size(cd, "counterbore d"), size(depth, "counterbore depth")};
        }
        if (!countersink.is_none()) {
            const auto [cd, angle] = countersink.cast<std::pair<double, double>>();
            if (!(angle > 0.0 && angle < 180.0))
                throw py::value_error("Hole(countersink=): the angle " + NumberText(angle) + " is in (0, 180) degrees");
            h.countersink = std::pair{size(cd, "countersink d"), angle * std::numbers::pi / 180.0};
        }
        const std::string scope = ScopeArg(id, "Hole");
        std::vector<Shape3d> tools;
        for (size_t k = 0; k < centers.size(); ++k)
            tools.push_back(h.Tool(body.Shape(), Vector3{centers[k][0], centers[k][1], centers[k][2]}, size(diameters[k], "d"), k));
        return CutFrom(body, std::move(tools), scope, "Hole(sketch): the holes remove the whole target; give smaller holes",
                       "Hole(sketch): the holes remove nothing from the target; check the sketch's place, dir and reverse");
    }, py::arg("target"), py::arg("centers"), py::arg("diameters"), py::arg("normal"), py::arg("dir"), py::arg("reverse"), py::arg("length"),
          py::arg("until"), py::arg("offset"), py::arg("point_angle"), py::arg("counterbore"), py::arg("countersink"), py::arg("id"));
    m.def("_Revolve", [](const py::object &profile, const py::object &point, const py::object &dir, double angle, double angle2, const py::object &id) {
        CheckRevolution(angle, angle2, "Revolve");
        const std::vector<Face> faces = ProfileFaces(profile, "Revolve");
        Shape3d all;
        for (Shape3d &s : Revolved(faces, point, dir, angle, angle2, "Revolve"))
            all.Add(std::move(s));
        return Part3d(std::move(all), ScopeArg(id, "Revolve"));
    }, py::arg("profile"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));
    // a flat face or chain of curves of a part or of netgen's as a planex Face or Wire on its plane, anything else as it is
    m.def("_Profile", [](const py::object &profile, const std::string &call) -> py::object {
        const py::object given = Given(profile);
        if (IsChain(given))
            return py::cast(PlanarWireOf(given, {}, call));
        const bool isPart = py::isinstance<Part3d>(given), isFlat = isPart && given.cast<const Part3d &>().Count(Kind3d::Solid) == 0;
        if (isFlat && given.cast<const Part3d &>().Count(Kind3d::Face) == 0)
            return py::cast(PlanarWireOf(AllViews<Kind3d::Edge>(given), {}, call));
        if (!isFlat && !py::isinstance<PartView<Kind3d::Face>>(given))
            return given;
        const std::vector<Face> faces = ProfileFaces(given, call);
        return faces.size() == 1 ? py::cast(faces[0]) : given;
    }, py::arg("profile"), py::arg("call"));
    // the profile as planex wires (a Wire, or a Sketch's or QuickSketch's Wires()), not px3occ's OCC wires
    m.def("_RevolvedSurface", [](const py::object &profile, const py::object &point, const py::object &dir, double angle, double angle2, const py::object &id) {
        CheckRevolution(angle, angle2, "Revolve");
        Shape3d all;
        if (const Shape3d *chain = SpatialChainOf(profile, XYZArg(dir, "Revolve(axis)"))) {
            const Axis axis{Pnt3(point.cast<std::array<double, 3>>()), Vec3(dir.cast<std::array<double, 3>>())};
            if (!(Norm(axis.direction) > 0.0))
                throw py::value_error("Revolve(axis): the axis's direction is (0, 0, 0)");
            py::gil_scoped_release release;
            Shape3d start = *chain;
            start.Rotate(Axis{axis.origin, Normalized(axis.direction)}, -angle2);
            all = RevolvedChain(start, axis, angle + angle2, "Revolve");
            return Part3d(std::move(all), ScopeArg(id, "Revolve"));
        }
        const std::vector<Wire> wires = ProfileWires(profile, "Revolve");
        for (const Wire &w : wires) {
            const RevolveAxis axis = AxisOf(w.Axes(), point, dir, "Revolve");
            const AxisSystem start = TurnStart(w.Axes(), axis, angle2);
            py::gil_scoped_release release;
            all.Add(axis.inPlane ? RevolvedSurface(w, start, axis.inPlane->first, axis.inPlane->second, angle + angle2, "Revolve")
                                 : RevolvedSurface(w, start, axis.axis, angle + angle2, "Revolve"));
        }
        return Part3d(std::move(all), ScopeArg(id, "Revolve"));
    }, py::arg("profile"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));
    // px3.Sweep on the own kernel, px3 on OCC's arguments: a solid per profile face
    m.def("_Sweep", [](const py::object &profile, const py::object &spine, const py::object &direction, const py::object &surface, bool fixed,
                       const py::object &angle, bool moveToPath, const py::object &guides, const py::object &corners, const py::object &id) {
        const SweepSpine w = SweepSpineArg(spine, direction, surface, fixed, angle, moveToPath, guides, corners, "Sweep");
        const std::vector<Face> faces = ProfileFaces(profile, "Sweep");
        Shape3d all;
        {
            py::gil_scoped_release release;
            for (const Face &f : faces)
                all.Add(SweptOf(f, w, "Sweep"));
        }
        return Part3d(std::move(all), ScopeArg(id, "Sweep"));
    }, py::arg("profile"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"), py::arg("move_to_path"),
          py::arg("guides"), py::arg("corners"), py::arg("id"));
    // the profile as planex wires (a Wire, or a Sketch's or QuickSketch's Wires()), not px3occ's OCC wires
    m.def("_SweptSurface", [](const py::object &profile, const py::object &spine, const py::object &direction, const py::object &surface, bool fixed,
                              const py::object &angle, bool moveToPath, const py::object &guides, const py::object &corners, const py::object &id) {
        const SweepSpine w = SweepSpineArg(spine, direction, surface, fixed, angle, moveToPath, guides, corners, "Sweep");
        if (const Shape3d *chain = SpatialChainOf(profile))
            return Part3d(SweptChain(*chain, w.spine ? JoinedCurveOf(*w.spine) : *w.curve, w.spine, w.turn, "Sweep"), ScopeArg(id, "Sweep"));
        if (!w.spine)
            NotOwnYet("px3.Sweep(solid=False) along a part curve in no plane");
        const std::vector<Wire> wires = ProfileWires(profile, "Sweep");
        Shape3d all;
        {
            py::gil_scoped_release release;
            for (const Wire &x : wires)
                all.Add(SweptSurface(x, *w.spine, w.turn, "Sweep"));
        }
        return Part3d(std::move(all), ScopeArg(id, "Sweep"));
    }, py::arg("wires"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"), py::arg("move_to_path"),
          py::arg("guides"), py::arg("corners"), py::arg("id"));
    m.def("_SweptCut", [](const py::object &target, const py::object &profile, const py::object &spine, const py::object &direction, const py::object &surface,
                          bool fixed, const py::object &angle, bool moveToPath, const py::object &guides, const py::object &corners, const py::object &id) {
        const Part3d &body = TargetArg(target, "SweptCut");
        const SweepSpine w = SweepSpineArg(spine, direction, surface, fixed, angle, moveToPath, guides, corners, "SweptCut");
        std::vector<Shape3d> tools;
        for (const Face &f : ProfileFaces(profile, "SweptCut"))
            tools.push_back(SweptOf(f, w, "SweptCut"));
        return CutFrom(body, std::move(tools), ScopeArg(id, "SweptCut"), "SweptCut(profile): the sweep removes the whole target; use a smaller profile",
                       "SweptCut(profile): the sweep removes nothing from the target; check the profile's place and the spine");
    }, py::arg("target"), py::arg("profile"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"),
          py::arg("move_to_path"), py::arg("guides"), py::arg("corners"), py::arg("id"));
    // test hook: px3.Sweep along a 3D NURBS spine (degree, knots, poles, weights) with the rotation-minimising frame, or with
    // direction= its binormal; a solid per profile face
    m.def("_SweepCurve", [](const py::object &profile, size_t degree, const std::vector<double> &knots, const std::vector<std::array<double, 3>> &poles,
                            const std::vector<double> &weights, const py::object &direction, const py::object &id) {
        Curve<double, Vector3> spine;
        spine.degree = degree;
        spine.knots = knots;
        spine.weights = weights;
        for (const std::array<double, 3> &p : poles)
            spine.poles.push_back({p[0], p[1], p[2]});
        SweepTurn turn;
        if (!direction.is_none())
            turn.binormal = XYZArg(direction, "Sweep(direction=)");
        const std::vector<Face> faces = ProfileFaces(profile, "Sweep");
        Shape3d all;
        {
            py::gil_scoped_release release;
            for (const Face &f : faces)
                all.Add(SweptAlong(f, spine, std::nullopt, turn, "Sweep"));
        }
        return Part3d(std::move(all), ScopeArg(id, "Sweep"));
    }, py::arg("profile"), py::arg("degree"), py::arg("knots"), py::arg("poles"), py::arg("weights"), py::arg("direction"), py::arg("id"));
    // px3.MultiSections on the own kernel through planex Faces (without holes; a solid) or Wires (a surface) and points
    // (x, y, z) first or last, ruled or smooth, a spine and guides as planex Wires; px3occ's arguments, the rest not on
    // the own kernel yet; starts= re-seams a closed section at a point, reverse= runs it the other way (both exact)
    m.def("_MultiSections", [](const py::list &sections, const py::list &starts, const py::list &reverse, bool ruled, const std::string &kind,
                               const py::object &spineGiven, const py::object &guidesGiven, const py::object &id, bool solid) {
        const py::object spine = Given(spineGiven), guides = Given(guidesGiven);
        if (!spine.is_none() && !IsChain(spine) && !IsA<Wire>(spine))
            NotOwnYet("px3.MultiSections with a spine other than a planex Wire or a part curve");
        std::vector<Curve<double, Vector3>> curves;
        if (!guides.is_none()) {
            if (!py::isinstance<py::list>(guides) && !py::isinstance<py::tuple>(guides))
                NotOwnYet("px3.MultiSections with guides other than a list of planex Wires");
            for (const py::handle &g : guides)
                if (!IsChain(g) && !IsCutChain(g) && !IsA<Wire>(g))
                    NotOwnYet("px3.MultiSections with guides other than a list of planex Wires or part curves");
        }
        bool isSolid = solid;
        std::vector<LoftSection> given = LoftSectionsArg(sections, isSolid);
        std::vector<bool> isStarted(given.size(), false);
        for (size_t i = 0; i < given.size(); ++i) {
            const std::string named = "section " + std::to_string(i + 1);
            isStarted[i] = !starts[i].is_none();
            Wire *w = std::get_if<Wire>(&given[i]);
            if (!w && (!starts[i].is_none() || (!reverse.empty() && reverse[i].cast<bool>())))
                throw py::value_error("MultiSections(starts=, reverse=): " + named + " is a point; a start and a direction are for a curve");
            if (!starts[i].is_none())
                *w = StartedAt(*w, *XYZArg(starts[i], "MultiSections(starts=)"), named, "MultiSections");
            if (!reverse.empty() && reverse[i].cast<bool>())
                w->Reverse();
        }
        // guides say themselves which points of the sections belong together, a spine by its frame along it
        if (guides.is_none() && spine.is_none())
            AlignSections(given, isStarted, !reverse.empty(), LoftCouplingArg(kind), "MultiSections");
        if (!guides.is_none())
            for (const py::handle &g : guides)
                curves.push_back(OnSectionVertices(IsA<Wire>(g) ? JoinedCurveOf(g.cast<Wire>()) : GuideCurve(g, given), given));
        const std::optional<Wire> path = spine.is_none() ? std::nullopt : std::optional<Wire>(IsChain(spine) ? PlanarWireOf(spine, {}, "MultiSections") : spine.cast<Wire>());
        Shape3d shape;
        {
            py::gil_scoped_release release;
            shape = Loft(given, isSolid, LoftCouplingArg(kind), ruled, {}, curves, path, "MultiSections");
        }
        return Part3d(std::move(shape), ScopeArg(id, "MultiSections"));
    }, py::arg("sections"), py::arg("starts"), py::arg("reverse"), py::arg("ruled"), py::arg("kind"), py::arg("spine"), py::arg("guides"), py::arg("id"), py::arg("solid") = false);
    // px3.Blend on the own kernel between two planex Wires on their planes, each a piece (wire, face, continuity); the surface
    // exact on its data (a loft with the 2D Connect's speeds); trim= cuts the support along the curve; borders= not built yet
    m.def("_Blend", [](const py::tuple &firstGiven, const py::tuple &secondGiven, const py::object &tensions, const py::object &trim, const py::object &borders,
                       const std::string &kind, const py::object &starts, const py::object &reverse, OptDouble tol, const py::object &id, OptDouble miss) {
        const py::tuple first = PieceGiven(firstGiven, "Blend(first)"), second = PieceGiven(secondGiven, "Blend(second)");
        std::array<BlendCurve, 2> sides{BlendCurveArg(first, "Blend(first)"), BlendCurveArg(second, "Blend(second)")};
        const std::array<py::object, 2> t = PerSide(tensions, IsNumber(tensions), "Blend(tensions=)");
        const std::array<py::object, 2> cut = PerSide(trim, py::isinstance<py::bool_>(trim), "Blend(trim=)");
        const std::array<py::object, 2> b = PerSide(borders, py::isinstance<py::bool_>(borders), "Blend(borders=)");
        for (size_t k = 0; k < 2; ++k) {
            sides[k].end.law = TensionLawArg(t[k], "Blend(tensions=)");
            if (miss)
                sides[k].end.miss = *miss;
            if (!py::isinstance<py::bool_>(cut[k]))
                throw py::type_error("Blend(trim=): True or False per curve");
            if (cut[k].cast<bool>())
                sides[k].trimmed = TrimSupportArg(k == 0 ? first : second, "Blend");
            const std::array<py::object, 2> ends = PerSide(b[k], py::isinstance<py::bool_>(b[k]), "Blend(borders=)");
            for (size_t e = 0; e < 2; ++e) {
                if (!py::isinstance<py::bool_>(ends[e]))
                    throw py::type_error("Blend(borders=): True or False per curve, or a pair (start, end) of them");
                sides[k].end.borders[e] = ends[e].cast<bool>();
            }
        }
        if (!starts.is_none()) {
            const std::array<py::object, 2> s = PerSide(starts, false, "Blend(starts=)");
            for (size_t k = 0; k < 2; ++k)
                if (!s[k].is_none())
                    sides[k].start = XYZArg(s[k], "Blend(starts=)");
        }
        if (!reverse.is_none()) {
            const std::array<py::object, 2> r = PerSide(reverse, py::isinstance<py::bool_>(reverse), "Blend(reverse=)");
            for (size_t k = 0; k < 2; ++k) {
                if (!py::isinstance<py::bool_>(r[k]))
                    throw py::type_error("Blend(reverse=): True or False for both curves, or a pair (first, second) of them");
                sides[k].reverse = r[k].cast<bool>();
            }
        }
        if (tol)
            SizeArg(*tol, "tol", "Blend");
        const std::string scope = ScopeArg(id, "Blend");
        Shape3d shape;
        {
            py::gil_scoped_release release;
            shape = Blended(sides, LoftCouplingArg(kind), "Blend");
        }
        return Part3d(std::move(shape), scope);
    }, py::arg("first"), py::arg("second"), py::arg("tensions"), py::arg("trim"), py::arg("borders"), py::arg("coupling"), py::arg("starts"),
          py::arg("reverse"), py::arg("tol"), py::arg("id") = py::none(), py::arg("miss") = py::none());
    m.def("_Face", [](const py::list &boundary, const py::object &surface, const py::list &points, const py::list &curves, OptDouble tol, const py::object &id) {
        return Part3d(FillOf(boundary, surface, points, curves, tol), ScopeArg(id, "Face"));
    }, py::arg("boundary"), py::arg("surface") = py::none(), py::arg("points") = py::list(), py::arg("curves") = py::list(), py::arg("tol") = py::none(),
          py::arg("id") = py::none());
    m.def("_FillShape", &FillOf, py::arg("boundary"), py::arg("surface") = py::none(), py::arg("points") = py::list(), py::arg("curves") = py::list(),
          py::arg("tol") = py::none(), "_FillShape(...) -> _Shape3d\n\ntest hook: px3.Face's own shape, for _SolidOut");
    m.def("_Loft", [](const py::list &sections, const std::string &kind, bool ruled, const py::list &ends, const py::list &guides, size_t across) {
        bool isSolid = false;
        const std::vector<LoftSection> given = LoftSectionsArg(sections, isSolid);
        std::array<LoftEnd, 2> conditions;
        for (size_t e = 0; e < 2 && e < py::len(ends); ++e) {
            if (ends[e].is_none())
                continue;
            const py::tuple t = ends[e].cast<py::tuple>();
            const Shape3d support = t[0].cast<Shape3d>();
            const size_t face = t[1].cast<size_t>();
            const Face3d &f = support.Faces().at(face);
            conditions[e] = {t[2].cast<size_t>(), f.Map(), t[3].cast<double>(), "face " + std::to_string(face), f.Tolerance()};
        }
        std::vector<Curve<double, Vector3>> curves;
        for (const py::handle &g : guides) {
            const py::tuple t = g.cast<py::tuple>();
            Curve<double, Vector3> c;
            c.degree = t[0].cast<size_t>();
            c.knots = t[1].cast<std::vector<double>>();
            for (const std::array<double, 3> &p : t[2].cast<std::vector<std::array<double, 3>>>())
                c.poles.push_back({p[0], p[1], p[2]});
            c.weights = t[3].cast<std::vector<double>>();
            curves.push_back(std::move(c));
        }
        Shape3d shape;
        {
            py::gil_scoped_release release;
            shape = Loft(given, isSolid, LoftCouplingArg(kind), ruled, conditions, curves, std::nullopt, "Loft", across);
        }
        return Part3d(std::move(shape), "Loft");
    }, py::arg("sections"), py::arg("kind"), py::arg("ruled"), py::arg("ends"), py::arg("guides"), py::arg("across") = 3,
          "_Loft(sections: list, kind: str, ruled: bool, ends: list, guides: list, across: int = 3) -> _Part\n\n"
          "test hook: the own loft; ends: two of None or (shape, face index, order 1 or 2, tension); guides: (degree, knots, poles, weights); "
          "across: the smooth loft's degree across the sections, 3, or 5 (the trial)");
    m.def("_RevolvedCut", [](const py::object &target, const py::object &profile, const py::object &point, const py::object &dir, double angle, double angle2,
                             const py::object &id) {
        const Part3d &body = TargetArg(target, "RevolvedCut");
        const std::string scope = ScopeArg(id, "RevolvedCut");
        CheckRevolution(angle, angle2, "RevolvedCut");
        return CutFrom(body, Revolved(ProfileFaces(profile, "RevolvedCut"), point, dir, angle, angle2, "RevolvedCut"), scope,
                       "RevolvedCut(profile): the revolved profile removes the whole target; use a smaller profile or angle",
                       "RevolvedCut(profile): the revolved profile removes nothing from the target; check the profile's place and the axis");
    }, py::arg("target"), py::arg("profile"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));
    m.def("_Shell", [](const Part3d &part, const py::object &faces, double t, double outside, const py::object &others, const py::object &corners,
                       const py::object &id) {
        SizeArg(t, "t", "Shell");
        if (!(outside >= 0.0) || !std::isfinite(outside))
            throw py::value_error("Shell(outside=): " + NumberText(outside) + ", the outside thickness is at least 0");
        const std::vector<uint32_t> opened = FacesOf(part, faces, "Shell");
        std::vector<std::pair<uint32_t, double>> walls;
        if (!others.is_none())
            for (const py::handle &pair : py::iter(others)) {
                if (!py::isinstance<py::sequence>(pair) || py::len(pair) != 2)
                    throw py::type_error("Shell(others=): (face, thickness) pairs, e.g. [(part.faces.Min(px.z), 4)]");
                walls.push_back({FaceOfPart(part, pair[py::int_(0)], "Shell(others=)"), SizeArg(pair[py::int_(1)].cast<double>(), "thickness", "Shell(others=)")});
            }
        const OffsetCorner form = Px3CornersArg(corners, "Shell");
        const std::string scope = ScopeArg(id, "Shell");
        std::vector<uint32_t> inner;
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = Shell(part.Shape(), t, outside, opened, form, walls, &inner);
        }
        return part.Featured(std::move(out), inner, scope, false);
    }, py::arg("part"), py::arg("faces"), py::arg("t"), py::arg("outside"), py::arg("others"), py::arg("corners"), py::arg("id"));
    m.def("_Thickness", [](const Part3d &part, const py::object &faces, double t, const py::object &corners, const py::object &id) {
        if (!(t != 0.0) || !std::isfinite(t))
            throw py::value_error("Thickness: t = " + NumberText(t) + ", a thickness is finite and not 0 (negative removes material)");
        const std::vector<uint32_t> moved = FacesOf(part, faces, "Thickness");
        const OffsetCorner form = Px3CornersArg(corners, "Thickness");
        const std::string scope = ScopeArg(id, "Thickness");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = Thickness(part.Shape(), moved, t, form);
        }
        return part.Featured(std::move(out), {}, scope, false);
    }, py::arg("part"), py::arg("faces"), py::arg("t"), py::arg("corners"), py::arg("id"));
    m.def("_OffsetFaces", [](const Part3d &part, const py::object &faces, double d, const py::object &corners, const py::object &id) {
        if (!(d != 0.0) || !std::isfinite(d))
            throw py::value_error("Offset: d = " + NumberText(d) + ", a distance is finite and not 0 (negative moves against the normals)");
        const std::vector<uint32_t> moved = FacesOf(part, faces, "Offset");
        const OffsetCorner form = Px3CornersArg(corners, "Offset");
        const std::string scope = ScopeArg(id, "Offset");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = OffsetFaces(part.Shape(), moved, d, form);
        }
        return part.Featured(std::move(out), {}, scope, true);
    }, py::arg("part"), py::arg("faces"), py::arg("d"), py::arg("corners"), py::arg("id"));
    m.def("_ThickSurface", [](const Part3d &surface, double t, double t2, const py::object &corners, const py::object &id) {
        if (!(t >= 0.0) || !(t2 >= 0.0) || !std::isfinite(t + t2) || t + t2 == 0.0)
            throw py::value_error("ThickSurface: t = " + NumberText(t) + ", t2 = " + NumberText(t2) + "; each is at least 0, not both 0 (swap "
                                  "them to thicken the other side)");
        const OffsetCorner form = Px3CornersArg(corners, "ThickSurface");
        if (surface.Count(Kind3d::Solid) > 0)
            throw py::value_error("ThickSurface: the part is a solid; thicken a surface (px3.Shell and px3.Thickness work on solids)");
        if (surface.Count(Kind3d::Face) == 0)
            throw py::value_error("ThickSurface: the part has no faces");
        const std::string scope = ScopeArg(id, "ThickSurface");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = ThickSurface(surface.Shape(), t, t2, form);
        }
        return surface.Featured(std::move(out), {}, scope, true);
    }, py::arg("surface"), py::arg("t"), py::arg("t2"), py::arg("corners"), py::arg("id"));
    // groups: lists of the part's faces; None, every set on one surface
    m.def("_MergeFaces", [](const Part3d &part, const py::object &groups, const py::object &id) {
        std::vector<std::vector<uint32_t>> faces;
        if (!groups.is_none())
            for (const py::handle &g : py::iter(groups))
                faces.push_back(FacesOf(part, g, "MergeFaces"));
        const std::string scope = ScopeArg(id, "MergeFaces");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = groups.is_none() ? FacesMerged(part.Shape()) : FacesMerged(part.Shape(), faces);
        }
        return part.Featured(std::move(out), {}, scope, true);
    }, py::arg("part"), py::arg("groups"), py::arg("id"));
    // px3.Projection of planex wires onto an own face; no direction: the wires' plane's normal
    m.def("_Projection", [](const std::vector<Wire> &wires, const PartView<Kind3d::Face> &face, const std::optional<std::array<double, 3>> &direction,
                            bool nearest, const py::object &id) {
        std::vector<Curve<double, Vector3>> cs;
        std::vector<Properties> props;
        for (const Wire &w : wires) {
            for (Curve<double, Vector3> &c : PiecesOf(w))
                cs.push_back(std::move(c));
            for (const Edge &e : w.Edges())
                props.push_back(Carried(PropsOf(e)));
        }
        if (cs.empty())
            throw py::value_error("Projection: the object has no edge to project");
        const Vector3 d = direction ? Normalized(Pnt3(*direction)) : wires.front().Axes().Normal();
        const std::string scope = ScopeArg(id, "Projection");
        return Part3d(ProjectedCurves(cs, props, face, d, nearest), scope);
    }, py::arg("wires"), py::arg("face"), py::arg("direction"), py::arg("nearest"), py::arg("id"));
    // px3.Develop of planex wires onto a cylinder or cone face of an own part, exactly
    m.def("_Develop", [](const std::vector<Wire> &wires, const PartView<Kind3d::Face> &face, const std::optional<std::array<double, 3>> &origin,
                         const py::object &id) {
        if (wires.empty())
            throw py::value_error("Develop: the object has no edges to develop");
        const Face3d &on = face.Body().Shape().Faces()[face.i];
        const std::optional<Vector3> at = origin ? std::optional<Vector3>(Pnt3(*origin)) : std::nullopt;
        const std::string scope = ScopeArg(id, "Develop");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = Developed(wires, on, at, "Develop");
        }
        return Part3d(std::move(out), scope);
    }, py::arg("wires"), py::arg("face"), py::arg("origin"), py::arg("id"));
    // the answer to "is this face a fillet?": its numbers in the part, or why it is none
    m.def("_RoundingOf", [](const PartView<Kind3d::Face> &v) -> py::object {
        const Shape3d &s = v.Body().Shape();
        std::string why;
        const std::optional<Rounding3d> r = RoundingOf(v.Body(), v.i, why);
        if (!r)
            return py::str(why);
        const Vector3 p = s.Edges()[r->contacts[0]].PointAtFraction(0.5);
        py::dict out;
        out["face"] = r->face;
        out["sides"] = py::make_tuple(r->sides[0], r->sides[1]);
        out["contacts"] = py::make_tuple(r->contacts[0], r->contacts[1]);
        out["ends"] = r->ends;
        out["radius"] = r->radius;
        out["outer"] = Dot(v.Body().OutwardNormal(v.i, p), p - BallCentreNear(s.Faces()[v.i].Map(), p)) > 0.0;
        return out;
    }, py::arg("face"));
    m.def("_BallCentreNear", [](const PartView<Kind3d::Face> &v, const std::array<double, 3> &p) { return Tuple3(BallCentreNear(v.Body().Shape().Faces()[v.i].Map(), Pnt3(p))); },
          py::arg("face"), py::arg("point"));
    // the part without the faces, each a rounding; per face the number of the edge its sides meet in; per face of the part its number now
    m.def("_Unrounded", [](const Part3d &part, const py::object &faces, const py::object &id) {
        std::vector<Rounding3d> roundings;
        for (uint32_t f : FacesOf(part, faces, "Unrounded")) {
            std::string why;
            const std::optional<Rounding3d> r = RoundingOf(part, f, why);
            if (!r)
                throw py::value_error("Unrounded: " + part.IdAt(Kind3d::Face, f) + " is no rounding: " + why);
            roundings.push_back(*r);
        }
        const std::string scope = ScopeArg(id, "Unrounded");
        Unrounded3d out;
        {
            py::gil_scoped_release release;
            out = Unrounded(part.Shape(), roundings, "Unrounded");
        }
        return py::make_tuple(part.Featured(std::move(out.shape), {}, scope, true), out.edges, out.faces);
    }, py::arg("part"), py::arg("faces"), py::arg("id"));
    m.def("_RemoveFaces", [](const Part3d &part, const py::object &faces, const py::object &keep, const py::object &id) {
        if (part.Count(Kind3d::Solid) == 0)
            throw py::value_error("RemoveFaces: the part has no solid; removing faces heals a solid");
        const std::vector<uint32_t> removed = FacesOf(part, faces, "RemoveFaces"), kept = FacesOf(part, keep, "RemoveFaces(keep=)");
        for (uint32_t k : kept)
            if (std::find(removed.begin(), removed.end(), k) != removed.end())
                throw py::value_error("RemoveFaces: " + part.IdAt(Kind3d::Face, k) + " is both to remove and to keep");
        const std::string scope = ScopeArg(id, "RemoveFaces");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = FacesRemoved(part.Shape(), removed, kept, "RemoveFaces");
        }
        return part.Featured(std::move(out), {}, scope, true);
    }, py::arg("part"), py::arg("faces"), py::arg("keep"), py::arg("id"));
    m.def("_CloseSurface", [](const Part3d &surface, const py::object &id) {
        if (surface.Count(Kind3d::Solid) > 0)
            throw py::value_error("CloseSurface: the part is a solid already; close a surface");
        if (surface.Count(Kind3d::Face) == 0)
            throw py::value_error("CloseSurface: the part has no faces; close a surface");
        const std::string scope = ScopeArg(id, "CloseSurface");
        Shape3d out;
        {
            py::gil_scoped_release release;
            out = ClosedSurface(surface.Shape(), "CloseSurface");
        }
        return surface.Featured(std::move(out), {}, scope, true);
    }, py::arg("surface"), py::arg("id"));
    for (const auto &[op, how, call] : {std::tuple{"__add__", Combination::Unify, "Unify"}, std::tuple{"__sub__", Combination::Subtract, "Subtract"},
                                        std::tuple{"__mul__", Combination::Intersect, "Intersect"}})
        part.def(op, [how, call](const py::object &a, const py::object &b) { return CombinedArg(how, py::make_tuple(a, b), py::none(), "", call); });
    part.def_property("id", [](Part3d &s) { return s.Id(); }, [](Part3d &s, const std::string &id) {
        CheckUserId(id);
        s.SetId(id);
    }, "id: str\n\nThe part's id: Shape and a number, or set; the full ids of its elements follow it (Shape.1.Box.1.Face.6).")
        .def_property_readonly("kind", &Part3d::Kind, "kind: str\n\n'solid', 'shell', 'face' or 'compound'.")
        .def_property_readonly("_solids", [](const py::object &self) { return AllViews<Kind3d::Solid>(self); })
        .def_property_readonly("_faces", [](const py::object &self) { return AllViews<Kind3d::Face>(self); })
        .def_property_readonly("_edges", [](const py::object &self) { return AllViews<Kind3d::Edge>(self); })
        .def_property_readonly("_vertices", [](const py::object &self) { return AllViews<Kind3d::Vertex>(self); })
        .def("ToOCCShape", [](const py::object &self) { return Exported(self, -1, 0, "ToOCCShape"); },
             "ToOCCShape() -> TopoDS_Shape\n\nThe part as netgen's OCC shape, with the names, maxh and colors of its parts in "
             "netgen's table, in the order of its lists.")
        .def_property_readonly("mass", [](const Part3d &s) {
            const Measured3d m = s.Measure();
            return m.solids ? m.volume : m.faces ? m.area : m.length;
        }, "mass: float\n\nThe volume of its solids; without solids the area of its faces, without faces the length of its edges.")
        .def_property_readonly("_changes", &Part3d::Changes)
        .def_property_readonly("center", [](const Part3d &s) { return Tuple3(s.Measure().center); },
                               "center: tuple[float, float, float]\n\nThe center of mass, as mass measures it.")
        .def_property_readonly("bounding_box", [](const Part3d &s) { return BoxTuple3(s.Measure().box); },
                               "bounding_box: tuple[tuple[float, float, float], tuple[float, float, float]]\n\nThe lowest and the "
                               "highest corner.")
        .def("_RenameScope", &Part3d::RenameScope, py::arg("scope"), py::arg("to"))
        .def("_SetOwnId", [](Part3d &s, const std::string &id) { s.SetId(id); }, py::arg("id"))
        .def("_TranslatedInstance", [](const Part3d &s, const std::string &place, const py::object &d) {
            Part3d instance = s.Prefixed(place);
            instance.Translate(Point3Arg(d, "LinearPattern"));
            return instance;
        }, py::arg("place"), py::arg("d"))
        .def("_RotatedInstance", [](const Part3d &s, const std::string &place, const py::object &point, const py::object &dir, double angle) {
            Part3d instance = s.Prefixed(place);
            instance.Rotate(Axis{Point3Arg(point, "CircularPattern"), Point3Arg(dir, "CircularPattern")}, angle);
            return instance;
        }, py::arg("place"), py::arg("point"), py::arg("dir"), py::arg("angle"))
        .def("_SetId", [](Part3d &s, const std::string &id) {
            CheckUserId(id);
            s.Rename(id);
        }, py::arg("id"))
        .def("Copy", [](const Part3d &s, const py::object &id) { return NamedCopy(s, id); }, py::kw_only(), py::arg("id") = py::none(),
             "Copy(*, id: str | None = None) -> px3.Shape\n\nAn independent copy, a part of its own with the same ids in it "
             "(Shape.2.Box.1.Face.6): a name set on it is not the original's; id= names the new part.")
        .def("__copy__", [](const Part3d &s) { return Part3d(s); })
        .def("__deepcopy__", [](const Part3d &s, const py::dict &) { return Part3d(s); }, py::arg("memo"))
        .def("_Propagated", [](const Part3d &s, const std::string &kind, const std::vector<uint32_t> &seeds, const py::object &propagate,
                               const std::vector<uint32_t> &among) {
            const std::optional<Continuity> c = PropagationOf(propagate, "selection");
            if (!c)
                return seeds;
            py::gil_scoped_release release;
            return s.Propagated(kind == "face" ? Kind3d::Face : Kind3d::Edge, seeds, *c, among);
        })
        .def("__repr__", [](const Part3d &s) {
            return "px3.Shape(" + s.Kind() + ", " + std::to_string(s.Count(Kind3d::Face)) + " faces, " + std::to_string(s.Count(Kind3d::Edge)) +
                   " edges)";
        });
    part.def("Fillet", [](const py::object &self, const py::object &edges, const py::object &r, const py::object &id, bool curvature) {
        Part3d &s = self.cast<Part3d &>();
        const std::string scope = ScopeArg(id, "Fillet"), own = s.Id();
        s = FilletedPart(s, edges, r, scope, curvature);
        s.SetId(own);
        return self;
    }, py::arg("edges"), py::arg("r"), py::pos_only(), py::kw_only(), py::arg("id") = py::none(), py::arg("curvature") = false,
             "px3's Fillet on the own kernel: see px3.Shape.Fillet; curvature=True: the section takes up the faces' normal curvature (G2) between the circular fillet's contact lines");
    part.def("Filleted", [](const Part3d &s, const py::object &edges, const py::object &r, const py::object &id, bool curvature) {
        return FilletedPart(s, edges, r, ScopeArg(id, "Fillet"), curvature);
    }, py::arg("edges"), py::arg("r"), py::pos_only(), py::kw_only(), py::arg("id") = py::none(), py::arg("curvature") = false,
             "px3's Filleted on the own kernel: see px3.Shape.Filleted; curvature as Fillet's");
    part.def("Chamfer", [](const py::object &self, const py::object &edges, double d, const std::optional<double> &d2, const std::optional<double> &angle,
                           bool reverse, const py::object &id) {
        Part3d &s = self.cast<Part3d &>();
        const std::string scope = ScopeArg(id, "Chamfer"), own = s.Id();
        s = ChamferedPart(s, edges, d, d2, angle, reverse, scope);
        s.SetId(own);
        return self;
    }, py::arg("edges"), py::arg("d"), py::pos_only(), py::arg("d2") = py::none(), py::arg("angle") = py::none(), py::arg("reverse") = false, py::kw_only(),
             py::arg("id") = py::none(), "px3's Chamfer on the own kernel: see px3.Shape.Chamfer");
    part.def("Chamfered", [](const Part3d &s, const py::object &edges, double d, const std::optional<double> &d2, const std::optional<double> &angle, bool reverse,
                             const py::object &id) { return ChamferedPart(s, edges, d, d2, angle, reverse, ScopeArg(id, "Chamfer")); },
             py::arg("edges"), py::arg("d"), py::pos_only(), py::arg("d2") = py::none(), py::arg("angle") = py::none(), py::arg("reverse") = false, py::kw_only(),
             py::arg("id") = py::none(), "px3's Chamfered on the own kernel: see px3.Shape.Chamfered");
    BindTransform(part, "Translate", "Translated", [](Part3d &p, const py::args &a) {
        if (a.size() == 3)
            p.Translate({a[0].cast<double>(), a[1].cast<double>(), a[2].cast<double>()});
        else if (a.size() == 1)
            p.Translate(Point3Arg(a[0], "Translate"));
        else
            throw py::type_error("Translate: (dx, dy, dz) or dx, dy, dz");
    }, "Translate(d: tuple[float, float, float]) -> px3.Shape\nTranslate(dx: float, dy: float, dz: float) -> px3.Shape\n\n"
       "Moves the part in place by d; Translated returns a moved copy. Views taken before stay valid.\n\n"
       "Examples:\n"
       "    part.Translate((0, 0, 5))");
    BindTransform(part, "Rotate", "Rotated", [](Part3d &p, const py::args &a) {
        if (a.size() != 3)
            throw py::type_error("Rotate: point, dir, angle");
        const Vector3 point = Point3Arg(a[0], "Rotate(point)"), dir = Point3Arg(a[1], "Rotate(dir)");
        if (dir.x == 0.0 && dir.y == 0.0 && dir.z == 0.0)
            throw py::value_error("Rotate(dir): the direction is (0, 0, 0)");
        p.Rotate(Axis{point, dir}, a[2].cast<double>());
    }, "Rotate(point: tuple[float, float, float], dir: tuple[float, float, float], angle: float) -> px3.Shape\n\n"
       "Turns the part in place about the axis through point along dir by angle degrees; Rotated returns a turned copy.\n\n"
       "Examples:\n"
       "    part.Rotate((0, 0, 0), (0, 0, 1), 90)");
    BindTransform(part, "Mirror", "Mirrored", [](Part3d &p, const py::args &a) {
        if (a.size() == 2) {
            const Vector3 point = Point3Arg(a[0], "Mirror(point)"), normal = Point3Arg(a[1], "Mirror(normal)");
            if (normal.x == 0.0 && normal.y == 0.0 && normal.z == 0.0)
                throw py::value_error("Mirror(normal): the direction is (0, 0, 0)");
            p.Mirror(AxesAlong(point, normal));
            return;
        }
        if (a.size() != 1)
            throw py::type_error("Mirror: a plane (px.Plane, px.XY, a flat face of a part) or point, normal");
        if (py::isinstance<PartView<Kind3d::Face>>(a[0])) {
            const auto &face = a[0].cast<const PartView<Kind3d::Face> &>();
            const PlaneMap *flat = std::get_if<PlaneMap>(&face.Body().Shape().Faces()[face.i].Map());
            if (!flat)
                throw py::value_error("Mirror(plane): the face is not flat; give a plane or a flat face");
            p.Mirror(flat->frame);
            return;
        }
        p.Mirror(AxesArg(a[0], "Mirror(plane)"));
    }, "Mirror(plane: Plane | FaceView) -> px3.Shape\nMirror(point: tuple[float, float, float], normal: tuple[float, float, float]) -> px3.Shape\n\n"
       "Mirrors the part in place in a plane (a px.Plane, px.XY, ..., a flat face of a part, or the plane through point with "
       "this normal); Mirrored returns the mirrored copy alone.\n\n"
       "The part and its mirror image as one part (a mirror feature) is px3.Unify([part, part.Mirrored(plane)]).\n\n"
       "Examples:\n"
       "    part.Mirrored((0, 0, 0), (1, 0, 0))\n"
       "    whole = px3.Unify([half, half.Mirrored(px.YZ)])");
    const auto factorOf = [](double factor) {
        if (!(factor > 0.0) || !std::isfinite(factor))
            throw py::value_error("Scale: factor = " + NumberText(factor) + ", a factor is positive and finite");
        return factor;
    };
    part.def("Scale", [factorOf](const py::object &self, const py::object &point, double factor, bool maxh, bool minh) {
        self.cast<Part3d &>().Scale(Point3Arg(point, "Scale(point)"), factorOf(factor), maxh, minh);
        return self;
    }, py::arg("point"), py::pos_only(), py::arg("factor"), py::arg("scale_maxh") = false, py::arg("scale_minh") = false,
             Doc("Scale(point: tuple[float, float, float], /, factor: float, scale_maxh: bool = False, scale_minh: bool = False) -> px3.Shape\n\n"
                 "Scales the part in place about point. Views taken before stay valid.\n\n"
                 "Args:\n"
                 "    point: the fixed point.\n"
                 "    factor: the scale, positive.\n"
                 "    scale_maxh: True also scales the maxh of its solids, faces, edges and vertices.\n"
                 "    scale_minh: True also scales their minh.\n\n"
                 "Examples:\n"
                 "    part.Scale((0, 0, 0), 0.001)\n"
                 "    part.Scale((0, 0, 0), 0.001, scale_maxh=True)"));
    part.def("Scaled", [factorOf](const Part3d &s, const py::object &point, double factor, bool maxh, bool minh, const py::object &id) {
        Part3d out = NamedCopy(s, id);
        out.Scale(Point3Arg(point, "Scale(point)"), factorOf(factor), maxh, minh);
        return out;
    }, py::arg("point"), py::pos_only(), py::arg("factor"), py::arg("scale_maxh") = false, py::arg("scale_minh") = false,
             py::kw_only(), py::arg("id") = py::none(),
             Doc("Scaled(point: tuple[float, float, float], /, factor: float, scale_maxh: bool = False, scale_minh: bool = False, *, "
                 "id: str | None = None) -> px3.Shape\n\n"
                 "A copy scaled about point; the part stays as it is.\n\n"
                 "Args:\n"
                 "    point: the fixed point.\n"
                 "    factor: the scale, positive.\n"
                 "    scale_maxh: True also scales the maxh of its solids, faces, edges and vertices.\n"
                 "    scale_minh: True also scales their minh.\n"
                 "    id: the new part's id (part.id); default Shape and the next number.\n\n"
                 "Examples:\n"
                 "    part.Scaled((0, 0, 0), 2)"));
    part.def_property_readonly("_shape", [](const Part3d &s) { return s.Shape(); });
    SharedFields([&](const char *field, auto get, auto set) {
        using T = SetterValueOf<decltype(set)>;
        part.def_property(field, [get](const Part3d &s) -> py::object {
            if (s.Count(Kind3d::Solid) == 0)
                return py::none();
            const auto first = get(PropsOrDefault(s.Props(Kind3d::Solid, 0)));
            for (uint32_t i = 1; i < s.Count(Kind3d::Solid); ++i)
                if (get(PropsOrDefault(s.Props(Kind3d::Solid, i))) != first)
                    return py::none();
            return py::cast(first);
        }, [set, field](Part3d &s, const T &x) {
            if (s.Count(Kind3d::Solid) == 0)
                throw py::value_error(std::string(field) + ": the part has no solid; set it on its faces (part.faces." + field + " = ...)");
            for (uint32_t i = 0; i < s.Count(Kind3d::Solid); ++i)
                s.SetProps(Kind3d::Solid, i, ChangedProperties(s.Props(Kind3d::Solid, i), [&](ShapeProperties &q) { set(q, x); }));
        }, FieldDoc(field, " of its solids (netgen's material for a name), None if they differ or it has none; set on all."));
    });

    py::class_<SolidView> solid = BindView<Kind3d::Solid>(own, "SolidView", [](auto bind) { SharedFields(bind); },
                                                          "A solid of a part on planex's own kernel: its properties are the part's.");
    solid.def_property_readonly("_faces", [](const SolidView &v) { return ViewsOf<Kind3d::Face>(BodyOf(v), v.Body().Within(Kind3d::Face, Kind3d::Solid, v.i)); })
        .def_property_readonly("_edges", [](const SolidView &v) { return ViewsOf<Kind3d::Edge>(BodyOf(v), v.Body().Within(Kind3d::Edge, Kind3d::Solid, v.i)); })
        .def_property_readonly("_vertices",
                               [](const SolidView &v) { return ViewsOf<Kind3d::Vertex>(BodyOf(v), v.Body().Within(Kind3d::Vertex, Kind3d::Solid, v.i)); });
    py::class_<FaceView> face = BindView<Kind3d::Face>(own, "FaceView", [](auto bind) { FaceFields(bind); },
                                                       "A face of a part on planex's own kernel: its properties are the part's.");
    face.def_property_readonly("_edges", [](const FaceView &v) { return ViewsOf<Kind3d::Edge>(BodyOf(v), v.Body().Within(Kind3d::Edge, Kind3d::Face, v.i)); })
        .def_property_readonly("_outer_edges", [](const FaceView &v) { return ViewsOf<Kind3d::Edge>(BodyOf(v), v.Body().OuterEdges(v.i)); })
        .def_property_readonly("_vertices",
                               [](const FaceView &v) { return ViewsOf<Kind3d::Vertex>(BodyOf(v), v.Body().Within(Kind3d::Vertex, Kind3d::Face, v.i)); })
        .def("ToOCCFace", [](const FaceView &v) { return Exported(BodyOf(v), (int)Kind3d::Face, v.i, "ToOCCFace"); },
             "ToOCCFace() -> TopoDS_Shape\n\nThe face as netgen's OCC face, its properties in netgen's table.");
    py::class_<EdgeView> edge = BindView<Kind3d::Edge>(own, "EdgeView", [](auto bind) { SharedFields(bind); },
                                                       "An edge of a part on planex's own kernel: its properties are the part's.");
    const auto edgeOf = [](const EdgeView &v) -> const Edge3d & { return v.Body().Shape().Edges()[v.i]; };
    edge.def_property_readonly("start", [](const EdgeView &v) {
            const Part3d &p = v.Body();
            return Tuple3(p.Shape().Vertices()[p.Shape().Edges()[v.i].start].point);
        }, "start: tuple[float, float, float]\n\nThe edge's first point.")
        .def_property_readonly("end", [](const EdgeView &v) {
            const Part3d &p = v.Body();
            return Tuple3(p.Shape().Vertices()[p.Shape().Edges()[v.i].end].point);
        }, "end: tuple[float, float, float]\n\nThe edge's last point.")
        .def_property_readonly("midpoint", [edgeOf](const EdgeView &v) { return Tuple3(edgeOf(v).Midpoint()); },
                               "midpoint: tuple[float, float, float]\n\nThe point halfway along the edge.")
        .def_property_readonly("radius", [edgeOf](const EdgeView &v) {
            const std::optional<Round3d> r = edgeOf(v).Round();
            if (!r)
                throw py::value_error(std::string("radius: a ") + edgeOf(v).Kind() + " edge has no radius; arcs and circles have one");
            return r->radius;
        }, "radius: float\n\nThe radius of an arc or circle; another edge raises ValueError.")
        .def_property_readonly("_faces", [](const EdgeView &v) { return ViewsOf<Kind3d::Face>(BodyOf(v), v.Body().Around(Kind3d::Edge, v.i)); })
        .def_property_readonly("_vertices",
                               [](const EdgeView &v) { return ViewsOf<Kind3d::Vertex>(BodyOf(v), v.Body().Within(Kind3d::Vertex, Kind3d::Edge, v.i)); });
    py::class_<VertexView> vertex = BindView<Kind3d::Vertex>(own, "VertexView", [](auto bind) { VertexFields(bind); },
                                                             "A vertex of a part on planex's own kernel: its properties are the part's.");
    const auto point = [](const VertexView &v) { return v.Body().Shape().Vertices()[v.i].point; };
    vertex.def_property_readonly("x", [point](const VertexView &v) { return point(v).x; }, "x: float")
        .def_property_readonly("y", [point](const VertexView &v) { return point(v).y; }, "y: float")
        .def_property_readonly("z", [point](const VertexView &v) { return point(v).z; }, "z: float")
        .def_property_readonly("p", [point](const VertexView &v) { return Tuple3(point(v)); }, "p: tuple[float, float, float]\n\nThe point.")
        .def("__len__", [](const VertexView &) { return 3; })
        .def("__getitem__", [point](const VertexView &v, int k) {
            if (k < -3 || k > 2)
                throw py::index_error("a vertex has 3 coordinates");
            const Vector3 p = point(v);
            const int j = k < 0 ? k + 3 : k;
            return j == 0 ? p.x : j == 1 ? p.y : p.z;
        })
        .def_property_readonly("_edges", [](const VertexView &v) { return ViewsOf<Kind3d::Edge>(BodyOf(v), v.Body().Around(Kind3d::Vertex, v.i)); });

    m.def("_Split", [](const Part3d &part, const py::object &cutter, const py::object &id) {
        const std::optional<Shape3d> curves = CurvesArg(cutter);
        const Shape3d c = curves ? Shape3d() : CutterArg(part, cutter, "Split");
        const std::string scope = ScopeArg(id, "Split");
        const CurveImprint imprint = curves ? ImprintArg(part, *curves, "Split") : CurveImprint{};
        std::vector<SplitPiece> pieces;
        {
            py::gil_scoped_release release;
            pieces = curves ? PiecesAlong(imprint, "Split") : CutPieces(part.Shape(), c, "Split");
        }
        if (!Separates(pieces) && imprint.made.empty()) {
            Warning() << "Split: the cutter separates nothing; the part comes back as it is";
            return std::vector<Part3d>{part.Featured(part.Shape(), {}, scope, true)};
        }
        std::vector<Part3d> made;
        std::vector<std::pair<Vector3, size_t>> ordered;
        double size = 0.0;
        const auto [numbered, boxes] = NumberedPieces(part, pieces);
        for (size_t k = 0; k < numbered.size(); ++k) {
            made.push_back(part.Featured(numbered[k].Shape(), {}, scope, true));
            const BBox3 box = made.back().OrderBox(&boxes[k]);
            const Vector3 centre = (box.lo + box.hi) * 0.5;
            size = std::max({size, std::abs(centre.x), std::abs(centre.y), std::abs(centre.z)});
            ordered.emplace_back(centre, made.size() - 1);
        }
        SortByCentres<size_t>(ordered, 0, Tol(size));
        std::vector<Part3d> out;
        for (const auto &[centre, k] : ordered)
            out.push_back(made[k]);
        return out;
    }, py::arg("part"), py::arg("cutter"), py::arg("id"));
    m.def("_Trim", [](const Part3d &part, const py::object &cutter, const py::object &kc, const py::object &rc, bool kl, bool ks, bool kleft,
                      bool kright, const py::object &id) {
        const TrimRule3d rule = TrimRuleArg(kc, rc, kl, ks, kleft, kright);
        const std::optional<Shape3d> curves = CurvesArg(cutter);
        if (curves && (kleft || kright))
            throw py::value_error("Trim: keep_left and keep_right need a cutter with faces; its normal tells the sides");
        const Shape3d c = curves ? Shape3d() : CutterArg(part, cutter, "Trim");
        const std::string scope = ScopeArg(id, "Trim");
        const CurveImprint imprint = curves ? ImprintArg(part, *curves, "Trim") : CurveImprint{};
        std::vector<SplitPiece> pieces;
        {
            py::gil_scoped_release release;
            pieces = curves ? PiecesAlong(imprint, "Trim") : CutPieces(part.Shape(), c, "Trim");
        }
        if (!Separates(pieces)) {
            Warning() << "Trim: the cutter separates nothing; the part comes back as it is";
            return part.Featured(part.Shape(), {}, scope, true);
        }
        Shape3d kept;
        {
            py::gil_scoped_release release;
            static const Timer numbering("planex trim numbering"), keeping("planex trim keep rule");
            std::optional<Region> timed(std::in_place, numbering);
            const auto [numbered, boxes] = NumberedPieces(part, pieces);
            timed.emplace(keeping);
            std::map<uint32_t, std::vector<size_t>> bodies;
            for (size_t k = 0; k < pieces.size(); ++k)
                bodies[pieces[k].body].push_back(k);
            for (const auto &[body, of] : bodies) {
                static const Timer measuring("planex trim keep rule measure"), adding("planex trim keep rule add");
                std::optional<Region> phase(std::in_place, measuring);
                std::vector<TrimPiece> measured;
                for (size_t k : of)
                    measured.push_back(numbered[k].TrimPieceOf(rule, pieces[k].side, &boxes[k]));
                phase.emplace(adding);
                std::vector<bool> isDropped(of.size(), false);
                if (of.size() > 1)
                    for (size_t k : Dropped(measured, rule))
                        isDropped[k] = true;
                for (size_t k = 0; k < of.size(); ++k)
                    if (!isDropped[k])
                        kept.Add(numbered[of[k]].Shape());
            }
        }
        return part.Featured(std::move(kept), {}, scope, true);
    }, py::arg("part"), py::arg("cutter"), py::arg("keep_closest_to"), py::arg("remove_closest_to"), py::arg("keep_largest"),
          py::arg("keep_smallest"), py::arg("keep_left"), py::arg("keep_right"), py::arg("id"));
    m.def("_Imprint", [](const Part3d &part, const py::object &curves, const py::object &id) {
        const py::object given = Given(curves);
        if (py::isinstance<Part3d>(given) && given.cast<const Part3d &>().Count(Kind3d::Face) > 0)
            throw py::value_error("Imprint: the curves are edges or wires; a shape with faces cuts as Split's cutter");
        const std::optional<Shape3d> c = CurvesArg(curves);
        if (!c)
            throw py::type_error("Imprint: " + py::repr(curves).cast<std::string>() + " is no curve; give a part of curves, its edges or a planex wire");
        const std::string scope = ScopeArg(id, "Imprint");
        CurveImprint imprint = ImprintArg(part, *c, "Imprint");
        if (imprint.made.empty())
            Warning() << "Imprint: the curves split no face of the part; it comes back as it is";
        return part.Featured(std::move(imprint.shape), {}, scope, true);
    }, py::arg("part"), py::arg("curves"), py::arg("id"));
    m.def("_Mesh", [](const py::object &what, double tolerance, bool relative, double angle) {
        if (!(tolerance > 0.0) || !(angle > 0.0))
            throw py::value_error("Mesh: tolerance and angle are positive");
        const MeshFineness fineness{tolerance, relative, std::min(angle, 120.0)};
        std::optional<Shape3d> shape;
        std::vector<Face> flat;
        if (py::isinstance<Part3d>(what))
            shape = what.cast<const Part3d &>().Shape();
        else if (IsA<Wire>(what))
            shape = CurvesInPlane(what.cast<const Wire &>());
        else {
            ShapeList shapes;
            AddShapes(what, shapes);
            for (const Shape &s : shapes)
                for (const Face &f : s.Faces())
                    flat.push_back(f);
        }
        std::optional<ShapeMesh> mesh;
        {
            py::gil_scoped_release release;
            if (shape)
                mesh.emplace(*shape, fineness);
            else
                mesh.emplace(flat, fineness);
        }
        const py::ssize_t n = (py::ssize_t)mesh->Points().size(), m = (py::ssize_t)mesh->Triangles().size();
        py::array_t<double> points({n, (py::ssize_t)3}), uv({m, (py::ssize_t)3, (py::ssize_t)2}), normals({m, (py::ssize_t)3, (py::ssize_t)3});
        py::array_t<uint32_t> triangles({m, (py::ssize_t)3}), faces(m);
        auto x = points.mutable_unchecked<2>();
        auto q = uv.mutable_unchecked<3>(), w = normals.mutable_unchecked<3>();
        auto t = triangles.mutable_unchecked<2>();
        auto f = faces.mutable_unchecked<1>();
        for (py::ssize_t k = 0; k < n; ++k) {
            const Vector3 &p = mesh->Points()[(size_t)k];
            x(k, 0) = p.x;
            x(k, 1) = p.y;
            x(k, 2) = p.z;
        }
        for (py::ssize_t k = 0; k < m; ++k) {
            const ShapeMesh::Triangle &c = mesh->Triangles()[(size_t)k];
            f(k) = c.face;
            for (py::ssize_t j = 0; j < 3; ++j) {
                t(k, j) = c.points[(size_t)j];
                q(k, j, 0) = c.uv[(size_t)j].x;
                q(k, j, 1) = c.uv[(size_t)j].y;
                w(k, j, 0) = c.normals[(size_t)j].x;
                w(k, j, 1) = c.normals[(size_t)j].y;
                w(k, j, 2) = c.normals[(size_t)j].z;
            }
        }
        py::dict out;
        out["points"] = points;
        out["triangles"] = triangles;
        out["faces"] = faces;
        out["uv"] = uv;
        out["normals"] = normals;
        out["edges"] = mesh->EdgePoints();
        out["left_out"] = mesh->LeftOut();
        out["volume"] = mesh->Volume();
        out["worst"] = mesh->Worst();
        return out;
    }, py::arg("what"), py::arg("tolerance") = 0.01, py::arg("relative") = true, py::arg("angle") = 28.65,
          "_Mesh(what: Shape | Face | Wire, tolerance: float = 0.01, relative: bool = True, angle: float = 28.65) -> dict\n\n"
          "a part, or a planex face, shape or wire (edges only), in triangles for a view: {points: (n, 3), triangles: (m, 3) into the points, faces: per triangle its face's place in the part, uv: (m, 3, 2) each corner in "
          "the face's own (u, v), normals: (m, 3, 3), edges: per edge its points in order, left_out: the faces without triangles, volume: inside the triangles, worst: 1 where every triangle is within the tolerance and the angle, else by how much one is over}\n\n"
          "tolerance: the most a triangle lies off its surface, a length, or relative=True a fraction of the edge's or face's own box; angle: the most a segment turns, in degrees");
    m.def("_Measure", [](const py::object &what, const py::object &to) -> py::dict {
        if (!to.is_none())
            NotOwnYet("Measure(to=): a distance between shapes");
        if (py::isinstance<Part3d>(what))
            return MeasuredDict(what.cast<const Part3d &>().Measure());
        if (py::isinstance<SolidView>(what))
            return MeasuredDict(what.cast<const SolidView &>().Body().MeasureAt(Kind3d::Solid, what.cast<const SolidView &>().i));
        if (py::isinstance<FaceView>(what))
            return FaceMeasuredDict(what.cast<const FaceView &>().Body(), what.cast<const FaceView &>().i);
        if (py::isinstance<EdgeView>(what))
            return MeasuredDict(what.cast<const EdgeView &>().Body().MeasureAt(Kind3d::Edge, what.cast<const EdgeView &>().i));
        if (py::isinstance<VertexView>(what))
            return MeasuredDict(what.cast<const VertexView &>().Body().MeasureAt(Kind3d::Vertex, what.cast<const VertexView &>().i));
        if (py::isinstance<py::list>(what) && py::len(what) == 0)
            throw py::value_error("Measure: the name chooses nothing; give an id, a glob or a name of the part's elements");
        if (!py::isinstance<py::list>(what))
            throw py::type_error("Measure: " + py::repr(what).cast<std::string>() + " is no px3 part, solid, face, edge or vertex, or a list of them");
        return MeasuredDict(MeasuredTogether(what));
    }, py::arg("what"), py::arg("to") = py::none());
    BindCurves(own);
}
