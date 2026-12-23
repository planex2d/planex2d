// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/removefaces3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <stdexcept>
#include <utility>
#include <variant>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/evenfaces.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/wholeface.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    namespace {

        // what a face was before the call: its properties and the solids it bounds. While the gaps are closed a face's id is its
        // place in the list of these
        struct Origin {
            Properties props;
            std::vector<FaceSource> sources;
            std::string name;
        };

        Properties Numbered(int k) {
            ShapeProperties p;
            p.id = std::to_string(k);
            return std::make_shared<const ShapeProperties>(std::move(p));
        }
        int NumberOf(const Shape3d &s, uint32_t face) { return std::stoi(*s.Faces()[face].Domain().Props()->id); }

        std::vector<std::vector<uint32_t>> UsesOf(const Shape3d &s) {
            std::vector<std::vector<uint32_t>> uses(s.Edges().size());
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                for (const Edge &e : s.Faces()[f].Domain().Edges().Edges())
                    if (const Properties &p = PropsOf(e); p && p->edge3d)
                        uses[*p->edge3d].push_back(f);
            return uses;
        }

        std::vector<bool> ReversedFaces(const Shape3d &s) {
            std::vector<bool> out(s.Faces().size(), false);
            for (const Shell3d &shell : s.Shells())
                for (const OrientedFace &o : shell.faces)
                    out[o.face] = o.isReversed;
            return out;
        }

        Vector3 PointIn(const Shape3d &s, uint32_t face, const std::string &call) {
            const Face3d &f = s.Faces()[face];
            const std::optional<Vertex> uv = f.Domain().Edges().InteriorPoint();
            if (!uv)
                throw std::invalid_argument(call + ": a piece of a face is too thin to find a point inside it, near " + PointText(f.PointAt(StartOf(f.Domain().Edges().Edges().front()))));
            return f.PointAt(*uv);
        }

        Shape3d Bare(const Shape3d &s, const SurfaceMap *map) {
            Shape3d out;
            std::vector<std::optional<uint32_t>> vertexOf(s.Vertices().size());
            const auto vertex = [&](uint32_t v) {
                if (!vertexOf[v]) {
                    vertexOf[v] = out.AddVertex(s.Vertices()[v].point);
                    out.SetVertexProps(*vertexOf[v], s.Vertices()[v].props);
                    out.SetVertexTolerance(*vertexOf[v], s.Vertices()[v].tolerance);
                }
                return *vertexOf[v];
            };
            const std::vector<std::vector<uint32_t>> uses = UsesOf(s);
            std::vector<uint32_t> edgeOf(uses.size(), 0);
            for (uint32_t e = 0; e < (uint32_t)uses.size(); ++e)
                if (const Edge3d &edge = s.Edges()[e]; !uses[e].empty())
                    edgeOf[e] = out.Add(Edge3d{edge.curve, vertex(edge.start), vertex(edge.end), {}, edge.props, edge.tolerance});
            for (const Face3d &f : s.Faces()) {
                Wire w;
                for (Edge e : f.Domain().Edges().Edges()) {
                    if (const Properties p = PropsOf(e); p && p->edge3d)
                        SetProps(e, ChangedProperties(p, [&](ShapeProperties &q) { q.edge3d = edgeOf[*p->edge3d]; }));
                    w.Add(std::move(e));
                }
                const uint32_t made = out.AddFace(Face3d(map ? *map : f.Map(), Face(std::move(w))));
                out.SetFaceProps(made, f.Domain().Props());
                out.SetFaceTolerance(made, f.Tolerance());
            }
            for (const Shell3d &shell : s.Shells())
                out.AddShell(shell);
            return out;
        }

        std::string ListText(const std::vector<std::string> &names) {
            std::string out;
            for (size_t k = 0; k < names.size(); ++k)
                out += (k == 0 ? "" : k + 1 == names.size() ? " and " : ", ") + names[k];
            return out;
        }

        std::string GapText(const std::string &first, size_t faces) { return first + (faces > 1 ? " and the " + std::to_string(faces - 1) + " joined to it" : ""); }

        // s without solids, its shells facing out of the material
        class GapClosing {
            private:
                enum class Kind { Removed, Kept, Old, Gained };

                const Shape3d &s;
                const std::vector<uint32_t> &removed;
                std::vector<Origin> &origins;
                BBox3 reach;
                std::string call;
                std::vector<bool> isRemoved, isReversed;
                // per surface the faces beside the gap on it
                std::vector<std::vector<uint32_t>> beside;

                std::string NameOf(uint32_t face) const { return origins[(size_t)NumberOf(s, face)].name; }
                [[noreturn]] void Refuse(const std::string &why) const;
                void FindBeside();
                SurfaceMap LongerSurface(size_t k) const;
                Shape3d ClippedSheet(size_t k, const SurfaceMap &map) const;
                Shape3d SheetWithFaces(size_t k) const;
                Shape3d CutSheets() const;
                Shape3d WithRest(const Shape3d &sheets) const;
                std::optional<size_t> SurfaceOf(int number) const;
                Kind KindOf(int number) const;
                std::vector<bool> Dropped(const Shape3d &all) const;
                void RefuseOpen(const Shape3d &all, const std::vector<std::vector<uint32_t>> &uses, const std::vector<uint32_t> &open) const;
                void RefuseUndecided(const Shape3d &all, const EvenFaces::Undecided &u) const;
                void RefuseCrossings(const Shape3d &closed) const;
                std::vector<OrientedFace> Facing(const Shape3d &closed) const;
                Shape3d Merged(Shape3d closed, const std::vector<OrientedFace> &facing) const;

            public:
                GapClosing(const Shape3d &s, const std::vector<uint32_t> &removed, std::vector<Origin> &origins, const BBox3 &reach, const std::string &call)
                    : s(s), removed(removed), origins(origins), reach(reach), call(call), isRemoved(s.Faces().size(), false), isReversed(ReversedFaces(s)) {
                    for (const uint32_t f : removed)
                        isRemoved[f] = true;
                    FindBeside();
                }
                Shape3d Closed() const;
        };

        void GapClosing::Refuse(const std::string &why) const {
            throw std::invalid_argument(call + ": " + GapText(NameOf(removed.front()), removed.size()) + " cannot go: " + why);
        }

        void GapClosing::FindBeside() {
            std::vector<bool> isBeside(s.Faces().size(), false);
            for (const Edge3d &e : s.Edges())
                if (std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return isRemoved[f]; }))
                    for (const uint32_t f : e.faces)
                        isBeside[f] = !isRemoved[f];
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                if (!isBeside[f])
                    continue;
                const auto same = std::find_if(beside.begin(), beside.end(), [&](const std::vector<uint32_t> &on) { return ssi::IsOnOneSurface(s.Faces()[f], s.Faces()[on.front()]); });
                if (same == beside.end())
                    beside.push_back({f});
                else
                    same->push_back(f);
            }
            // a surface with ends of its own cuts last: the cuts of the others with it end inside them
            std::ranges::stable_sort(beside, {}, [&](const std::vector<uint32_t> &on) { return ssi::IsParametric(s.Faces()[on.front()].Map()); });
        }

        // on past the borders of its own that an edge at the gap reaches only: a longer one bends away
        SurfaceMap GapClosing::LongerSurface(size_t k) const {
            const SurfaceMap &map = s.Faces()[beside[k].front()].Map();
            const BSplineMap *m = std::get_if<BSplineMap>(&map);
            if (!m)
                return map;
            BBox3 gap;
            for (const uint32_t f : removed)
                gap.Grow(s.Faces()[f].Box());
            const std::array<double, 4> borders{m->vScale * m->vKnots[m->vDegree], m->vScale * m->vKnots[m->VCount()], m->uScale * m->uKnots[m->uDegree], m->uScale * m->uKnots[m->UCount()]};
            std::array<double, 4> by{0.0, 0.0, 0.0, 0.0};
            for (const uint32_t f : beside[k])
                for (const Edge &e : s.Faces()[f].Domain().Edges().Edges()) {
                    const Properties &p = PropsOf(e);
                    if (!p || !p->edge3d || std::ranges::none_of(s.Edges()[*p->edge3d].faces, [&](uint32_t g) { return isRemoved[g]; }))
                        continue;
                    for (const Vertex &at : {StartOf(e), EndOf(e)})
                        for (size_t side = 0; side < 4; ++side) {
                            const bool isAlongU = side < 2;
                            if ((isAlongU ? m->isVClosed : m->isUClosed) || std::abs((isAlongU ? at.y : at.x) - borders[side]) > ssi::PointRounding(std::abs(borders[side])))
                                continue;
                            const SurfacePartials d = m->Partials(at);
                            by[side] = std::max(by[side], Norm(gap.hi - gap.lo) / Norm(isAlongU ? d.v : d.u));
                        }
                }
            BSplineMap longer = *m;
            for (size_t side = 0; side < 4; ++side)
                if (by[side] > 0.0)
                    longer = longer.Extended(side, by[side]);
            return longer;
        }

        Shape3d GapClosing::ClippedSheet(size_t k, const SurfaceMap &map) const {
            const uint32_t first = beside[k].front();
            std::optional<Shape3d> sheet = WholeFace(Face3d(map, s.Faces()[first].Domain()), isReversed[first], reach);
            if (!sheet)
                Refuse(NameOf(first) + " beside it is a fillet's, an offset's or a thickened sheet's side, which is not run on yet");
            sheet->SetFaceProps(0, Numbered(-1 - (int)k));
            const double rounding = ssi::PointRounding(Norm(reach.lo) + Norm(reach.hi));
            const BBox3 room{reach.lo - Vector3{rounding, rounding, rounding}, reach.hi + Vector3{rounding, rounding, rounding}};
            if (std::holds_alternative<PlaneMap>(sheet->Faces()[0].Map()) || room.Holds(sheet->Faces()[0].Box()))
                return *sheet;
            const Vector3 size = reach.hi - reach.lo;
            Shape3d block = BoxSolid(AxisSystem(reach.lo, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}), size.x, size.y, size.z);
            Imprinted(block, *sheet, call);
            std::vector<bool> isPast;
            for (uint32_t f = 0; f < (uint32_t)sheet->Faces().size(); ++f)
                isPast.push_back(!reach.Holds(PointIn(*sheet, f, call)));
            return Shape3dBuilder(*sheet, call, isPast).Build();
        }

        Shape3d GapClosing::SheetWithFaces(size_t k) const {
            std::vector<bool> isOther(s.Faces().size(), true);
            for (const uint32_t f : beside[k])
                isOther[f] = false;
            const SurfaceMap map = LongerSurface(k);
            Shape3d old = Shape3dBuilder(s, call, isOther).Build(), sheet = ClippedSheet(k, map);
            if (std::holds_alternative<BSplineMap>(map))
                old = Bare(old, &map);
            static Timer timing("planex brep remove faces outlines");
            Region timed(timing);
            Imprinted(old, sheet, call);
            std::vector<bool> isInside;
            for (uint32_t f = 0; f < (uint32_t)sheet.Faces().size(); ++f) {
                const Vector3 p = PointIn(sheet, f, call);
                isInside.push_back(std::any_of(old.Faces().begin(), old.Faces().end(), [&](const Face3d &g) { return g.Locate(p) != Where::Outside; }));
            }
            Shape3dBuilder builder(old, call);
            builder.Join(sheet, isInside, false);
            return builder.Build();
        }

        Shape3d GapClosing::CutSheets() const {
            static Timer timing("planex brep remove faces sheets");
            Region timed(timing);
            // a fillet that stays runs on tangent to the face beside it: the line they touch along is drawn too (a B-spline surface's
            // is not traced); two planes never touch so
            const bool isTouching = std::ranges::any_of(beside, [&](const std::vector<uint32_t> &on) { return !std::holds_alternative<PlaneMap>(s.Faces()[on.front()].Map()); });
            Shape3d sheets = SheetWithFaces(0);
            for (size_t k = 1; k < beside.size(); ++k) {
                Shape3d next = SheetWithFaces(k);
                Imprinted(sheets, next, call, isTouching && !ssi::IsParametric(s.Faces()[beside[k].front()].Map()) ? ssi::Contacts::every : ssi::Contacts::leftOut);
                // what separates nothing: a cut that ends at another sheet's own end, a point two sheets touch in
                for (Shape3d *cut : {&sheets, &next})
                    if (std::ranges::any_of(cut->Faces(), &Face3d::HasInner))
                        *cut = Bare(*cut, nullptr);
                Shape3dBuilder builder(sheets, call);
                builder.Join(next, std::vector<bool>(next.Faces().size(), false), false);
                sheets = builder.Build();
            }
            return sheets;
        }

        Shape3d GapClosing::WithRest(const Shape3d &sheets) const {
            std::vector<bool> isOnSheet(s.Faces().size(), false);
            for (const std::vector<uint32_t> &on : beside)
                for (const uint32_t f : on)
                    isOnSheet[f] = true;
            Shape3dBuilder rest(s, call, isOnSheet), all(sheets, call);
            rest.SplitAt(sheets.VertexPoints());
            const Shape3d others = rest.Build();
            all.Join(others, std::vector<bool>(others.Faces().size(), false), false);
            return all.Build();
        }

        std::optional<size_t> GapClosing::SurfaceOf(int number) const {
            if (number < 0)
                return (size_t)(-1 - number);
            for (size_t k = 0; k < beside.size(); ++k)
                for (const uint32_t f : beside[k])
                    if (NumberOf(s, f) == number)
                        return k;
            return std::nullopt;
        }

        GapClosing::Kind GapClosing::KindOf(int number) const {
            if (number < 0)
                return Kind::Gained;
            if (std::any_of(removed.begin(), removed.end(), [&](uint32_t f) { return NumberOf(s, f) == number; }))
                return Kind::Removed;
            return SurfaceOf(number) ? Kind::Old : Kind::Kept;
        }

        // known: a gained piece at its sheet's end (an edge nothing else uses) goes; an own piece no edge joins to the gap stays, and so does a
        // face no other sheet cuts
        std::vector<bool> GapClosing::Dropped(const Shape3d &all) const {
            static Timer timing("planex brep remove faces choice");
            Region timed(timing);
            const uint32_t n = (uint32_t)all.Faces().size();
            const std::vector<std::vector<uint32_t>> uses = UsesOf(all);
            std::vector<Kind> kinds;
            std::map<int, int> pieces;
            for (uint32_t f = 0; f < n; ++f) {
                kinds.push_back(KindOf(NumberOf(all, f)));
                ++pieces[NumberOf(all, f)];
            }
            std::vector<bool> isAtEnd(n, false), isAtGap(n, false);
            for (const std::vector<uint32_t> &on : uses) {
                if (on.size() == 1)
                    isAtEnd[on.front()] = true;
                if (std::any_of(on.begin(), on.end(), [&](uint32_t f) { return kinds[f] == Kind::Removed; }))
                    for (const uint32_t f : on)
                        isAtGap[f] = true;
            }
            EvenFaces choice(n);
            for (uint32_t f = 0; f < n; ++f)
                if (kinds[f] == Kind::Removed || (kinds[f] == Kind::Gained && isAtEnd[f]))
                    choice.Fix(f, false);
                else if (kinds[f] == Kind::Kept || (kinds[f] == Kind::Old && (!isAtGap[f] || pieces[NumberOf(all, f)] == 1)))
                    choice.Fix(f, true);
            for (const std::vector<uint32_t> &on : uses)
                choice.AddEdge(on);
            if (!choice.Solve())
                RefuseOpen(all, uses, choice.OpenEdges());
            std::vector<double> lost(n, 0.0), gained(n, 0.0);
            for (uint32_t f = 0; f < n; ++f)
                if (choice.IsOpen(f))
                    (kinds[f] == Kind::Old ? lost : gained)[f] = all.Faces()[f].Area();
            if (const std::optional<EvenFaces::Undecided> u = choice.Choose(lost, gained))
                RefuseUndecided(all, *u);
            std::vector<bool> out;
            for (uint32_t f = 0; f < n; ++f)
                out.push_back(!choice.IsTaken(f));
            return out;
        }

        void GapClosing::RefuseOpen(const Shape3d &all, const std::vector<std::vector<uint32_t>> &uses, const std::vector<uint32_t> &open) const {
            std::vector<bool> isNamed(beside.size(), false);
            for (const uint32_t e : open)
                for (const uint32_t f : uses[e])
                    if (const std::optional<size_t> k = SurfaceOf(NumberOf(all, f)))
                        isNamed[*k] = true;
            std::vector<std::string> names;
            for (size_t k = 0; k < beside.size(); ++k)
                if (isNamed[k])
                    names.push_back(NameOf(beside[k].front()));
            Refuse(names.size() == 1 ? names.front() + ", extended, does not close the gap" : ListText(names) + " do not meet when extended");
        }

        void GapClosing::RefuseUndecided(const Shape3d &all, const EvenFaces::Undecided &u) const {
            std::vector<std::string> names;
            for (const uint32_t f : u.faces)
                if (const std::optional<size_t> k = SurfaceOf(NumberOf(all, f)); k && std::find(names.begin(), names.end(), NameOf(beside[*k].front())) == names.end())
                    names.push_back(NameOf(beside[*k].front()));
            Refuse(ListText(names) + (u.isTooMany ? ", extended, close the gap in too many ways" : ", extended, close the gap in two ways alike"));
        }

        void GapClosing::RefuseCrossings(const Shape3d &closed) const {
            const auto alone = [&](uint32_t f) {
                std::vector<bool> isOther(closed.Faces().size(), true);
                isOther[f] = false;
                return Shape3dBuilder(closed, call, isOther).Build();
            };
            for (uint32_t f = 0; f < (uint32_t)closed.Faces().size(); ++f) {
                if (NumberOf(closed, f) >= 0)
                    continue;
                for (uint32_t g = 0; g < (uint32_t)closed.Faces().size(); ++g) {
                    const Face3d &a = closed.Faces()[f], &b = closed.Faces()[g];
                    if (KindOf(NumberOf(closed, g)) != Kind::Kept || !a.Box().Overlaps(b.Box(), ssi::fitTolerance))
                        continue;
                    // two B-spline faces along an edge they share are not cut with each other
                    if (closed.AreJoined(f, g) && ssi::IsParametric(a.Map()) && ssi::IsParametric(b.Map()))
                        continue;
                    const ssi::CutEdges cuts = ssi::Intersection(alone(f), alone(g));
                    const bool isCovered = !cuts.onOneSurface.empty() && (a.Locate(PointIn(closed, g, call)) == Where::Inside || b.Locate(PointIn(closed, f, call)) == Where::Inside);
                    if (cuts.refused || !cuts.edges.empty() || isCovered)
                        Refuse(NameOf(beside[*SurfaceOf(NumberOf(closed, f))].front()) + ", extended, runs into " + origins[(size_t)NumberOf(closed, g)].name);
                }
            }
        }

        // a gained piece faces out of the material as a taken one beside it does: two faces sharing an edge run it opposite ways.
        // Not across an edge more than two faces use, where two bodies touch
        std::vector<OrientedFace> GapClosing::Facing(const Shape3d &closed) const {
            const std::vector<bool> given = ReversedFaces(closed);
            Shell3d all;
            std::vector<std::optional<bool>> isTurned;
            for (uint32_t f = 0; f < (uint32_t)closed.Faces().size(); ++f) {
                const bool isGained = NumberOf(closed, f) < 0;
                all.faces.push_back({f, !isGained && given[f]});
                isTurned.push_back(isGained ? std::nullopt : std::optional(false));
            }
            const std::map<uint32_t, std::vector<std::pair<uint32_t, bool>>> uses = closed.EdgeUses(all);
            for (bool isGrowing = true; isGrowing;) {
                isGrowing = false;
                for (const auto &[e, u] : uses) {
                    if (u.size() != 2 || isTurned[u[0].first].has_value() == isTurned[u[1].first].has_value())
                        continue;
                    const auto &[known, open] = isTurned[u[0].first] ? std::pair{u[0], u[1]} : std::pair{u[1], u[0]};
                    isTurned[open.first] = open.second == (known.second != *isTurned[known.first]);
                    isGrowing = true;
                }
            }
            for (OrientedFace &o : all.faces) {
                if (!isTurned[o.face])
                    Refuse("which side of " + NameOf(beside[*SurfaceOf(NumberOf(closed, o.face))].front()) + ", extended, the material lies on cannot be told");
                o.isReversed = o.isReversed != *isTurned[o.face];
            }
            return all.faces;
        }

        Shape3d GapClosing::Merged(Shape3d closed, const std::vector<OrientedFace> &facing) const {
            const uint32_t n = (uint32_t)closed.Faces().size();
            std::vector<std::optional<size_t>> surfaces;
            for (uint32_t f = 0; f < n; ++f)
                surfaces.push_back(SurfaceOf(NumberOf(closed, f)));
            DisjointSets sets(n);
            for (const std::vector<uint32_t> &on : UsesOf(closed))
                for (const uint32_t f : on)
                    for (const uint32_t g : on)
                        if (surfaces[f] && surfaces[f] == surfaces[g] && facing[f].isReversed == facing[g].isReversed)
                            sets.Join(f, g);
            std::vector<std::vector<uint32_t>> pieces(n), groups;
            for (uint32_t f = 0; f < n; ++f)
                if (surfaces[f])
                    pieces[sets.Find(f)].push_back(f);
            for (const std::vector<uint32_t> &set : pieces) {
                if (set.empty())
                    continue;
                Origin whole;
                std::vector<int> from;
                for (const uint32_t f : set)
                    if (const int k = NumberOf(closed, f); k >= 0 && std::find(from.begin(), from.end(), k) == from.end())
                        from.push_back(k);
                std::sort(from.begin(), from.end());
                for (const int k : from) {
                    const Origin &o = origins[(size_t)k];
                    whole.props = MergedProperties(whole.props, o.props);
                    whole.sources.insert(whole.sources.end(), o.sources.begin(), o.sources.end());
                }
                whole.name = from.empty() ? "a face closing a gap" : origins[(size_t)from.front()].name;
                for (const uint32_t f : set)
                    closed.SetFaceProps(f, Numbered((int)origins.size()));
                origins.push_back(std::move(whole));
                if (set.size() > 1)
                    groups.push_back(set);
            }
            return FacesMerged(closed, groups);
        }

        Shape3d GapClosing::Closed() const {
            const Shape3d all = WithRest(CutSheets());
            Shape3d closed = Shape3dBuilder(all, call, Dropped(all)).Build();
            RefuseCrossings(closed);
            const std::vector<OrientedFace> facing = Facing(closed);
            closed.Assemble({facing});
            closed.Disassemble();
            closed = Separated(closed, call);
            closed.Assemble();
            if (const std::vector<std::string> problems = closed.Check(); !problems.empty())
                Refuse("the faces beside it, extended, do not bound a solid (" + problems.front() + ")");
            for (const Shell3d &shell : closed.Shells())
                if (shell.IsClosed(closed) && !shell.IsFacingOut(closed))
                    Refuse("the faces beside it, extended, close the gap with the material on the wrong side");
            return Merged(std::move(closed), facing);
        }

        // per face: it bounds a cavity
        std::vector<bool> CavityFaces(const Shape3d &s) {
            std::vector<bool> out(s.Faces().size(), false);
            for (const Solid3d &solid : s.Solids())
                for (const OrientedShell &l : solid.shells)
                    for (const OrientedFace &o : s.Shells()[l.shell].faces)
                        out[o.face] = l.isReversed;
            return out;
        }

        std::vector<uint32_t> FacesUpTo(const Shape3d &s, const std::vector<uint32_t> &seeds, const std::vector<bool> &isStop) {
            std::vector<bool> isTaken(s.Faces().size(), false);
            std::vector<uint32_t> out;
            for (const uint32_t f : seeds)
                if (!isTaken[f]) {
                    isTaken[f] = true;
                    out.push_back(f);
                }
            for (size_t n = 0; n < out.size(); ++n)
                for (const uint32_t e : s.Faces()[out[n]].Edges3d())
                    for (const uint32_t f : s.Edges()[e].faces)
                        if (!isTaken[f] && !isStop[f]) {
                            isTaken[f] = true;
                            out.push_back(f);
                        }
            std::sort(out.begin(), out.end());
            return out;
        }

    }

    Shape3d FacesRemoved(const Shape3d &s, const std::vector<uint32_t> &faces, const std::vector<uint32_t> &keep, const std::string &call) {
        static Timer timing("planex brep remove faces");
        Region timed(timing);
        s.RefuseInner(call);
        if (faces.empty())
            throw std::invalid_argument(call + ": no faces to remove");
        std::vector<bool> isStop(s.Faces().size(), keep.empty());
        for (const uint32_t f : keep)
            isStop[f] = true;
        const std::vector<uint32_t> removed = FacesUpTo(s, faces, isStop);
        if (removed.size() + keep.size() == s.Faces().size())
            throw std::invalid_argument(call + ": the faces to remove reach every face not kept; keep= does not close a feature off");
        std::vector<Origin> origins;
        const FaceSources sources = s.Sources(0);
        Shape3d out = s;
        out.Disassemble();
        BBox3 box;
        for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
            const Properties &p = s.Faces()[f].Domain().Props();
            origins.push_back({p, sources[f], p && p->id ? *p->id : "Face." + std::to_string(f + 1)});
            out.SetFaceProps(f, Numbered((int)f));
            box.Grow(s.Faces()[f].TightBox());
        }
        const double diagonal = Norm(box.hi - box.lo);
        const BBox3 reach{box.lo - Vector3{diagonal, diagonal, diagonal}, box.hi + Vector3{diagonal, diagonal, diagonal}};
        const std::vector<bool> isOnCavity = CavityFaces(s);
        std::vector<bool> isRemoved(s.Faces().size(), false);
        for (const uint32_t f : removed)
            isRemoved[f] = true;
        for (;;) {
            const auto isToGo = [&](uint32_t f) { return NumberOf(out, f) < (int)isRemoved.size() && isRemoved[(size_t)NumberOf(out, f)]; };
            std::vector<bool> isKept;
            for (uint32_t f = 0; f < (uint32_t)out.Faces().size(); ++f)
                isKept.push_back(!isToGo(f));
            const auto first = std::find(isKept.begin(), isKept.end(), false);
            if (first == isKept.end())
                break;
            const std::vector<uint32_t> gap = FacesUpTo(out, {(uint32_t)(first - isKept.begin())}, isKept);
            const bool isWholeShell = std::ranges::all_of(gap, [&](uint32_t f) {
                return std::ranges::all_of(out.Faces()[f].Edges3d(), [&](uint32_t e) { return std::ranges::all_of(out.Edges()[e].faces, isToGo); });
            });
            if (!isWholeShell) {
                out = GapClosing(out, gap, origins, reach, call).Closed();
                out.Disassemble();
                continue;
            }
            const uint32_t seed = (uint32_t)NumberOf(out, gap.front());
            if (!isOnCavity[seed])
                throw std::invalid_argument(call + ": " + GapText(origins[seed].name, gap.size()) + " cannot go: together they are a solid's whole outer shell, no face beside them stays to close the gap");
            std::vector<bool> isGone(isKept.size(), false);
            for (const uint32_t f : gap)
                isGone[f] = true;
            out = Shape3dBuilder(out, call, isGone).Build();
        }
        out.Assemble();
        FaceSources made;
        for (uint32_t f = 0; f < (uint32_t)out.Faces().size(); ++f) {
            const Origin &o = origins[(size_t)NumberOf(out, f)];
            made.push_back(o.sources);
            out.SetFaceProps(f, o.props);
        }
        out.TakeSolidProps(made);
        return out;
    }

}
