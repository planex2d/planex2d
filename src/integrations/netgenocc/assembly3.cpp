// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/assembly3.hpp"

#include <algorithm>
#include <stdexcept>

#include <BRepBuilderAPI_Transform.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <STEPCAFControl_Writer.hxx>
#include <STEPConstruct.hxx>
#include <STEPControl_StepModelType.hxx>
#include <STEPControl_Writer.hxx>
#include <StepRepr_RepresentationItem.hxx>
#include <TCollection_ExtendedString.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TDataStd_Name.hxx>
#include <TDF_Label.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <Transfer_FinderProcess.hxx>
#include <XSControl_TransferWriter.hxx>
#include <XSControl_WorkSession.hxx>
#include <gp_Mat.hxx>
#include <gp_Quaternion.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <XCAFApp_Application.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>

#include "planex/core/disjointsets.hpp"
#include "planex/integrations/netgenocc/assemblyreference.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    namespace {

        using assembly::Kind, assembly::Pose;

        constexpr const char *kindNames[] = {"Concentric", "Coincident", "Contact", "Distance", "Angle", "Parallel", "Perpendicular", "Fix", "FixX", "FixY", "FixZ"};

        Pose PoseOf(const AxisSystem &a) {
            const gp_Quaternion q(gp_Mat(ToOCC(a.XDirection()), ToOCC(a.YDirection()), ToOCC(a.Normal())));
            return {a.Origin(), q.W(), {q.X(), q.Y(), q.Z()}};
        }

        gp_Trsf TrsfOf(const Pose &p) {
            gp_Trsf t;
            t.SetTransformation(gp_Quaternion(p.v.x, p.v.y, p.v.z, p.w), gp_Vec(ToOCC(p.t)));
            return t;
        }

        void Name(const TDF_Label &label, const std::string &name) { TDataStd_Name::Set(label, TCollection_ExtendedString(name.c_str())); }

        // the part's shape scaled, a label of its own; its named solids and faces, scaled, into names
        TDF_Label PartLabel(const Handle(XCAFDoc_ShapeTool) &tool, const Shape3 &part, double scale, const std::string &name,
                            std::vector<std::pair<TopoDS_Shape, std::string>> &names) {
            gp_Trsf t;
            t.SetScale(gp_Pnt(0.0, 0.0, 0.0), scale);
            BRepBuilderAPI_Transform scaled(part.Exported(), t, true);
            const TDF_Label label = tool->AddShape(scaled.Shape(), false);
            Name(label, name);
            for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE})
                for (int i = 0; i < part.Count(kind); ++i)
                    if (const Properties &p = part.Props(kind, i); p && p->name)
                        names.emplace_back(scaled.ModifiedShape(part.SubShape(kind, i)), *p->name);
            return label;
        }

        TopTools_IndexedMapOfShape SolidsOf(const TopoDS_Shape &s) {
            TopTools_IndexedMapOfShape all;
            TopExp::MapShapes(s, TopAbs_SOLID, all);
            return all;
        }

    }

    size_t Assembly3::InstanceAt(const std::string &instance) const {
        for (size_t i = 0; i < instances.size(); ++i)
            if (instances[i].id == instance)
                return i;
        throw std::invalid_argument("no instance '" + instance + "' in this assembly");
    }

    std::vector<std::string> Assembly3::Redundant() {
        const ConstraintAnalysis a = placements.Analyze();
        std::vector<std::string> out;
        for (size_t c = 0; c < constraintIds.size(); ++c)
            if (a.redundant[c])
                out.push_back(constraintIds[c]);
        return out;
    }

    // the instance: the longest instance id in front of the reference and a dot (instance ids may hold dots: Part.1,
    // pin.2); the rest the element's id in its part
    std::pair<size_t, TopoDS_Shape> Assembly3::ElementAt(const std::string &reference) const {
        size_t found = instances.size(), length = 0;
        for (size_t i = 0; i < instances.size(); ++i) {
            const std::string &id = instances[i].id;
            if (id.size() > length && reference.size() > id.size() + 1 && reference.starts_with(id) && reference[id.size()] == '.') {
                found = i;
                length = id.size();
            }
        }
        if (found == instances.size())
            throw std::invalid_argument("'" + reference + "' names no instance's element: the instance's id, a dot, then the element's id in "
                                        "its part (pin1.Pad.1.Face.2)");
        const std::string local = reference.substr(length + 1);
        const Shape3 &part = instances[found].part;
        for (TopAbs_ShapeEnum k : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
            for (int j = 0; j < part.Count(k); ++j)
                if (part.IdAt(k, j) == local)
                    return {found, part.SubShape(k, j)};
        throw std::invalid_argument("'" + reference + "': the part of " + instances[found].id + " has no face, edge or vertex '" + local + "'");
    }

    std::vector<assembly::Constraint> Assembly3::Resolved() const {
        std::vector<assembly::Constraint> out = written;
        for (size_t c = 0; c < out.size(); ++c)
            if (!out[c].IsFix())
                for (size_t k = 0; k < 2; ++k) {
                    const auto [i, element] = ElementAt(references[c][k]);
                    out[c].instances[k] = i;
                    out[c].refs[k] = ReferenceOf(element);
                }
        return out;
    }

    // the solve's size: as far as a placed part reaches from the origin
    void Assembly3::Resize() {
        double size = 0.0;
        for (size_t i = 0; i < instances.size(); ++i) {
            const std::array<Vector3, 2> box = BoundsOf(instances[i].part.OCC());
            size = std::max(size, Norm(placements.PoseOf(i).t) + Norm(box[1] - box[0]) + std::max(Norm(box[0]), Norm(box[1])));
        }
        placements.system.size = size > 0.0 ? size : 1.0;
    }

    std::string Assembly3::NextConstraintId(Kind kind) const {
        for (size_t n = 1;; ++n) {
            const std::string id = std::string(kindNames[(int)kind]) + "." + std::to_string(n);
            if (std::find(constraintIds.begin(), constraintIds.end(), id) == constraintIds.end())
                return id;
        }
    }

    void Assembly3::Add(const std::string &instance, const Shape3 &part, const Assembly3 *sub, const AxisSystem &at) {
        for (const Instance &i : instances)
            if (i.id == instance)
                throw std::invalid_argument("an instance '" + instance + "' is in this assembly already: give it another id=");
        instances.push_back({instance, part, {}});
        if (sub)
            instances.back().sub.push_back(*sub);
        placements.Add(PoseOf(at));
        Resize();
    }

    // an Angle's value in degrees; a fix names its instance, a Fix along a unit direction holds its coordinates along it;
    // a constraint without a solution with the others changes nothing
    void Assembly3::Constrain(const std::string &a, const std::string &b, Kind kind, double value, assembly::Orientation orientation,
                              const std::string &constraint, const std::optional<Vector3> &along) {
        const std::string id = constraint.empty() ? NextConstraintId(kind) : constraint;
        if (std::find(constraintIds.begin(), constraintIds.end(), id) != constraintIds.end())
            throw std::invalid_argument("a constraint '" + id + "' is in this assembly already");
        assembly::Constraint c{kind, {}, {}, kind == Kind::Angle ? Radians(value) : value, orientation, along.value_or(Vector3{})};
        std::array<std::string, 2> refs{a, b};
        if (c.IsFix()) {
            c.instances = {InstanceAt(a), InstanceAt(a)};
            refs = {a, a};
        } else {
            for (size_t k = 0; k < 2; ++k) {
                const auto [i, element] = ElementAt(refs[k]);
                c.instances[k] = i;
                c.refs[k] = ReferenceOf(element);
            }
            if (c.instances[0] == c.instances[1])
                throw std::invalid_argument(std::string(kindNames[(int)kind]) + ": both elements belong to " + instances[c.instances[0]].id +
                                            "; a constraint joins two instances");
        }
        const std::vector<double> before = placements.values;
        placements.Constrain(c);
        written.push_back(c);
        references.push_back(refs);
        constraintIds.push_back(id);
        if (placements.Solve().solved)
            return;
        written.pop_back();
        references.pop_back();
        constraintIds.pop_back();
        placements.values = before;
        placements.SetConstraints(written);
        throw std::invalid_argument(std::string(kindNames[(int)kind]) + " '" + id + "': no placement satisfies it with the other constraints; nothing changed");
    }

    // every instance's part read anew and every reference looked up in it by its id, then a walk to the values given (an
    // Angle's in degrees); a reference gone or no solution raises and changes nothing
    void Assembly3::Update(const std::vector<Shape3> &parts, const std::vector<const Assembly3 *> &subs,
                           const std::vector<std::pair<std::string, double>> &values, size_t steps) {
        const std::vector<Instance> partsBefore = instances;
        const std::vector<assembly::Constraint> writtenBefore = written;
        const std::vector<double> at = placements.values;
        const auto restore = [&] {
            instances = partsBefore;
            written = writtenBefore;
            placements.values = at;
            placements.SetConstraints(written);
            Resize();
        };
        std::vector<std::vector<Assembly3>> read(instances.size());
        for (size_t i = 0; i < instances.size(); ++i)
            if (subs[i])
                read[i].push_back(*subs[i]);
        for (size_t i = 0; i < instances.size(); ++i) {
            instances[i].part = parts[i];
            instances[i].sub = std::move(read[i]);
        }
        std::vector<std::pair<size_t, double>> change;
        try {
            written = Resolved();
            for (const auto &[id, v] : values) {
                const auto it = std::find(constraintIds.begin(), constraintIds.end(), id);
                if (it == constraintIds.end())
                    throw std::invalid_argument("Update: no constraint '" + id + "' in this assembly");
                const size_t c = (size_t)(it - constraintIds.begin());
                if (written[c].kind != Kind::Distance && written[c].kind != Kind::Angle)
                    throw std::invalid_argument("Update: '" + id + "' is a " + kindNames[(int)written[c].kind] + ", it has no value");
                change.push_back({c, written[c].kind == Kind::Angle ? Radians(v) : v});
            }
            placements.SetConstraints(written);
        } catch (...) {
            restore();
            throw;
        }
        Resize();
        std::vector<std::string> turnedRound;
        if (!placements.WalkTo(change, steps, turnedRound)) {
            restore();
            throw std::invalid_argument("Update: no placement satisfies the constraints; nothing changed");
        }
        for (const auto &[c, v] : change)
            written[c].value = v;
        for (const std::string &what : turnedRound)
            Warning() << "Update: " << what;
    }

    void Assembly3::Replace(const std::vector<size_t> &replaced, const Shape3 &part, const Assembly3 *sub) {
        std::vector<Shape3> parts;
        std::vector<const Assembly3 *> subs;
        for (const Instance &i : instances) {
            parts.push_back(i.part);
            subs.push_back(i.sub.empty() ? nullptr : &i.sub[0]);
        }
        for (size_t i : replaced) {
            parts[i] = part;
            subs[i] = sub;
        }
        try {
            Update(parts, subs, {}, 1);
        } catch (const std::invalid_argument &e) {
            throw std::invalid_argument(std::string("Replace: ") + e.what());
        }
    }

    // respecting the constraints: as near to the places as they let the instances go, nothing moved without a solution;
    // without: exactly there, and the next solve keeps them there if it can
    void Assembly3::Place(const std::vector<size_t> &moved, const std::vector<AxisSystem> &at, bool respectConstraints) {
        std::vector<Pose> to;
        for (const AxisSystem &a : at)
            to.push_back(PoseOf(a));
        if (respectConstraints) {
            placements.Drag(moved, to);
            return;
        }
        for (size_t k = 0; k < moved.size(); ++k)
            placements.PlaceFreely(moved[k], to[k]);
        placements.Hold();
    }

    void Assembly3::Translate(const std::vector<size_t> &moved, const Vector3 &d, bool respectConstraints) {
        std::vector<AxisSystem> at;
        for (size_t i : moved)
            at.push_back(PlacementOf(i).Translate(d));
        Place(moved, at, respectConstraints);
    }

    void Assembly3::Rotate(const std::vector<size_t> &moved, const Axis &axis, double degrees, bool respectConstraints) {
        std::vector<AxisSystem> at;
        for (size_t i : moved)
            at.push_back(PlacementOf(i).Rotate(axis, degrees));
        Place(moved, at, respectConstraints);
    }

    AxisSystem Assembly3::PlacementOf(size_t i) const {
        const Pose p = placements.PoseOf(i);
        return AxisSystem(p.t, p.Rotated({0.0, 0.0, 1.0}), p.Rotated({1.0, 0.0, 0.0}));
    }

    Shape3 Assembly3::Placed(size_t i) const { return instances[i].part.Transformed(TrsfOf(placements.PoseOf(i))).Prefixed(instances[i].id); }

    std::vector<Product3> Assembly3::Products() const {
        std::vector<Product3> out;
        AddProducts(out);
        return out;
    }

    size_t Assembly3::AddProducts(std::vector<Product3> &products) const {
        Product3 own{id.id.empty() ? std::string("Assembly") : id.id, std::nullopt, {}};
        for (size_t i = 0; i < instances.size(); ++i) {
            size_t of = products.size();
            if (instances[i].sub.empty()) {
                for (size_t j = 0; j < products.size() && of == products.size(); ++j)
                    if (products[j].part && products[j].part->OCC().IsSame(instances[i].part.OCC()))
                        of = j;
                if (of == products.size())
                    products.push_back({instances[i].id, instances[i].part, {}});
            } else {
                size_t j = 0;
                while (j < i && (instances[j].sub.empty() || !instances[j].part.OCC().IsSame(instances[i].part.OCC())))
                    ++j;
                of = j < i ? own.components[j].product : instances[i].sub[0].AddProducts(products);
            }
            own.components.push_back({of, instances[i].id, PlacementOf(i)});
        }
        products.push_back(std::move(own));
        return products.size() - 1;
    }

    // one label of OCC's XCAF per product, one component per instance at its placement named by its id; OCC's XCAF writes the names of products only, so the named solids and faces are
    // named in the file's items after the transfer; OCC's writer binds some located faces without their location (a
    // circle padded up), so the search repeats without it
    void WriteProducts(const std::vector<Product3> &products, const std::string &path, double scale) {
        Handle(TDocStd_Document) doc;
        XCAFApp_Application::GetApplication()->NewDocument("MDTV-XCAF", doc);
        const Handle(XCAFDoc_ShapeTool) tool = XCAFDoc_DocumentTool::ShapeTool(doc->Main());
        std::vector<std::pair<TopoDS_Shape, std::string>> names;
        std::vector<TDF_Label> labels;
        for (const Product3 &p : products) {
            if (p.part) {
                labels.push_back(PartLabel(tool, *p.part, scale, p.name, names));
                continue;
            }
            const TDF_Label top = tool->NewShape();
            Name(top, p.name);
            for (const Product3::Component &c : p.components) {
                Pose at = PoseOf(c.at);
                at.t = at.t * scale;
                Name(tool->AddComponent(top, labels[c.product], TopLoc_Location(TrsfOf(at))), c.name);
            }
            labels.push_back(top);
        }
        tool->UpdateAssemblies();
        STEPCAFControl_Writer writer;
        writer.SetNameMode(true);
        if (!writer.Transfer(doc, STEPControl_AsIs))
            throw std::runtime_error("WriteStep: OCC could not write " + path);
        const Handle(Transfer_FinderProcess) finder = writer.ChangeWriter().WS()->TransferWriter()->FinderProcess();
        for (const auto &[shape, name] : names) {
            TopLoc_Location found;
            const Handle(StepRepr_RepresentationItem) item = STEPConstruct::FindEntity(finder, shape, found);
            if (item.IsNull())
                Warning() << "WriteStep: OCC's writer kept no entity of '" << name << "', so its name is not in the file";
            else
                item->SetName(new TCollection_HAsciiString(name.c_str()));
        }
        if (writer.Write(path.c_str()) != IFSelect_RetDone)
            throw std::runtime_error("WriteStep: OCC could not write " + path);
    }

    // each group (groups sharing an instance as one) glued, the other instances beside them; glued instances that overlap
    // raise: the glue would make their overlap a solid of its own
    Shape3 Assembly3::Exported(const std::vector<std::vector<size_t>> &groups) const {
        DisjointSets sets(instances.size());
        std::vector<char> glued(instances.size(), 0);
        for (const std::vector<size_t> &g : groups)
            for (size_t i : g) {
                sets.Join(i, g[0]);
                glued[i] = 1;
            }
        std::vector<TopoDS_Shape> out;
        for (size_t root = 0; root < instances.size(); ++root) {
            if (!glued[root] || sets.Find(root) != root) {
                if (!glued[root])
                    out.push_back(Placed(root).Exported());
                continue;
            }
            std::vector<TopoDS_Shape> members;
            std::vector<size_t> ids;
            int solids = 0;
            for (size_t i = 0; i < instances.size(); ++i)
                if (glued[i] && sets.Find(i) == root) {
                    members.push_back(Placed(i).Exported());
                    ids.push_back(i);
                    solids += SolidsOf(members.back()).Extent();
                }
            const TopoDS_Shape joined = Glue(members, true);
            if (SolidsOf(joined).Extent() > solids)
                for (size_t k = 0; k < members.size(); ++k)
                    for (size_t l = k + 1; l < members.size(); ++l)
                        if (const double v = MassOf(Intersect({members[k], members[l]}, false)).mass; v > 0.0)
                            throw std::invalid_argument("ToOCCShape: the glued instances " + instances[ids[k]].id + " and " + instances[ids[l]].id +
                                                        " overlap (by a volume of " + NumberText(v) + "); glued instances may only touch");
            out.push_back(joined);
        }
        return Shape3(CompoundOf(out));
    }

}
