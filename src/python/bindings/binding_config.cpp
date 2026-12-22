// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding.hpp"
#include "bindingargs.hpp"
#include <tuple>
#include <pybind11/eval.h>

template <class Fit>
static py::dict FitDict(const Fit &fit) {
    return py::dict(py::arg("enabled") = fit.enabled, py::arg("tol") = fit.tol, py::arg("max_edge_length") = fit.max_edge_length,
                    py::arg("max_edge_angle") = fit.max_edge_angle, py::arg("ignore_edges_smaller") = fit.ignore_edges_smaller);
}

template <class Fit>
static Fit FitSet(const py::object &v, const Fit &fit, const std::string &key) {
    if (v.is_none())
        throw py::type_error(key + " = None: it is True, False or a dict of the fit's options");
    if (!py::isinstance<py::dict>(v))
        return FitOf(v, fit, key);
    py::dict options = v.attr("copy")();
    const py::object enabled = options.attr("pop")("enabled", true);
    Fit f = FitOf(options, fit, key);
    f.enabled = enabled.cast<bool>();
    return f;
}

template <class Fit>
static void ConfigFit(py::class_<Config> &cls, const char *name, Fit &fit) {
    const std::string key = std::string("config.") + name;
    cls.def_property_static(name, [&fit](py::object) { return FitDict(fit); },
                            [&fit, key](py::object, const py::object &v) { fit = FitSet(v, fit, key); },
                            Doc(std::string(name) + ": dict\n\nThe export default of " + std::string(name) + "=, read as a dict (enabled, tol, "
                                "max_edge_length, max_edge_angle, ignore_edges_smaller), set as True, False or such a dict, which changes only "
                                "the options it names."));
}

static void SetTessellation(const py::object &v) {
    if (!py::isinstance<py::dict>(v))
        throw py::type_error("config.tessellation: a dict of deflection and angle, not " + py::repr(v).cast<std::string>());
    Tessellation t = config::state->tessellation;
    for (auto [name, value] : py::cast<py::dict>(v)) {
        const std::string key = py::cast<std::string>(name);
        double *field = key == "deflection" ? &t.deflection : key == "angle" ? &t.angle : nullptr;
        if (!field)
            throw py::value_error("config.tessellation: unknown option '" + key + "'; the options are deflection and angle");
        const double x = py::cast<double>(value);
        if (!(x > 0.0) || !std::isfinite(x))
            throw py::value_error("config.tessellation['" + key + "'] = " + NumberText(x) + ": it is positive and finite");
        *field = x;
    }
    config::state->tessellation = t;
}

inline constexpr std::pair<const char *, double Cleanup::*> pcbSizes[] = {
    {"remove_edges_smaller", &Cleanup::remove_edges_smaller}, {"close_gaps_smaller", &Cleanup::close_gaps_smaller},
    {"merge_collinear_closer", &Cleanup::merge_collinear_closer}, {"remove_faces_smaller", &Cleanup::remove_faces_smaller},
    {"remove_holes_smaller", &Cleanup::remove_holes_smaller}, {"merge_slivers_thinner", &Cleanup::merge_slivers_thinner}};
inline constexpr std::pair<const char *, bool Cleanup::*> pcbSwitches[] = {
    {"remove_free_edges", &Cleanup::remove_free_edges}, {"merge_small_faces_instead", &Cleanup::merge_small_faces_instead}};

static py::dict PcbOptions() {
    const Cleanup &c = config::state->pcb_cleanup;
    return py::dict(py::arg("fit_splines") = FitDict(config::state->pcb_spline_fit), py::arg("remove_edges_smaller") = c.remove_edges_smaller,
                    py::arg("close_gaps_smaller") = c.close_gaps_smaller, py::arg("remove_free_edges") = c.remove_free_edges,
                    py::arg("merge_collinear_closer") = c.merge_collinear_closer, py::arg("remove_faces_smaller") = c.remove_faces_smaller,
                    py::arg("merge_small_faces_instead") = c.merge_small_faces_instead, py::arg("fit_arcs") = FitDict(config::state->pcb_arc_fit),
                    py::arg("remove_holes_smaller") = c.remove_holes_smaller, py::arg("merge_slivers_thinner") = c.merge_slivers_thinner);
}

static bool SetCleanupOption(Cleanup &c, const std::string &name, const py::object &x, const std::string &key) {
    for (const auto &[size, member] : pcbSizes)
        if (name == size) {
            c.*member = x.cast<double>();
            return true;
        }
    for (const auto &[on, member] : pcbSwitches)
        if (name == on) {
            if (!py::isinstance<py::bool_>(x))
                throw py::type_error(key + ": '" + name + "' is True or False, not " + py::repr(x).cast<std::string>());
            c.*member = x.cast<bool>();
            return true;
        }
    return false;
}

static py::dict PreSplitOptions() {
    const Cleanup &c = config::state->occ_fuse_pre_split_cleanup;
    py::dict out;
    for (const auto &[size, member] : pcbSizes)
        out[size] = c.*member;
    for (const auto &[on, member] : pcbSwitches)
        out[on] = c.*member;
    return out;
}

static void SetPreSplitOptions(const py::object &v) {
    const std::string key = "config.occ_fuse_pre_split_cleanup";
    if (!py::isinstance<py::dict>(v))
        throw py::type_error(key + ": a dict of Simplify's cleanup options, not " + py::repr(v).cast<std::string>());
    Cleanup c = config::state->occ_fuse_pre_split_cleanup;
    for (const auto &[k, item] : v.cast<py::dict>()) {
        const std::string name = py::str(k);
        if (!SetCleanupOption(c, name, py::reinterpret_borrow<py::object>(item), key))
            throw py::type_error(key + ": no option '" + name + "' (" + py::str(", ").attr("join")(PreSplitOptions()).cast<std::string>() + ")");
    }
    config::state->occ_fuse_pre_split_cleanup = c;
}

static void SetPcbOptions(const py::object &v) {
    const std::string key = "config.pcb_simplify_options";
    if (!py::isinstance<py::dict>(v))
        throw py::type_error(key + ": a dict of Simplify's options, not " + py::repr(v).cast<std::string>());
    Cleanup c = config::state->pcb_cleanup;
    ArcFit arcs = config::state->pcb_arc_fit;
    SplineFit fit = config::state->pcb_spline_fit;
    for (const auto &[k, item] : v.cast<py::dict>()) {
        const std::string name = py::str(k);
        const py::object x = py::reinterpret_borrow<py::object>(item);
        if (name == "fit_arcs") {
            arcs = FitSet(x, arcs, key + "[\"fit_arcs\"]");
            continue;
        }
        if (name == "fit_splines") {
            fit = FitSet(x, fit, key + "[\"fit_splines\"]");
            continue;
        }
        if (!SetCleanupOption(c, name, x, key))
            throw py::type_error(key + ": no option '" + name + "' (" + py::str(", ").attr("join")(PcbOptions()).cast<std::string>() + ")");
    }
    config::state->pcb_cleanup = c;
    config::state->pcb_arc_fit = arcs;
    config::state->pcb_spline_fit = fit;
}

void BindConfig(py::module_ &m) {
    py::options options;
    options.disable_function_signatures();
    // a typo (config.max_preview_edge = ...) raises instead of adding an attribute that does nothing
    py::dict scope;
    scope["__builtins__"] = py::module_::import("builtins");
    scope["base"] = py::handle((PyObject *)py::detail::get_internals().default_metaclass);
    py::exec(R"(
class ConfigMeta(base):
    def __setattr__(cls, name, value):
        if getattr(cls, "_closed", False) and not name.startswith("_") and name not in dir(cls):
            settings = ", ".join(n for n in dir(cls) if not n.startswith("_"))
            raise AttributeError("config." + name + ": no such setting; the settings are " + settings)
        base.__setattr__(cls, name, value)
)", scope);
    py::class_<AutoValue>(m, "AutoType",
                          "The type of px.Auto, the value that is worked out automatically: a default computed from the situation, or "
                          "among a drawing call's flags its auto constraints.")
        .def("__call__", [](const AutoValue &, const py::dict &relations) {
            AutoConstraintOptions(relations, AutoConstraint{}, "px.Auto({...})");
            AutoValue a;
            for (const auto &[k, v] : relations)
                a.switched.push_back({py::str(k), v.cast<bool>()});
            return a;
        }, py::arg("relations"),
             "__call__(relations: dict) -> AutoType\n\n"
             "The px.Auto that switches these auto-constraint relations over px.config.auto_constraint_options, a drawing "
             "call's flag.\n\n"
             "Args:\n"
             "    relations: True or False per relation (coincident, tangent, concentric, point_on_curve, horizontal, "
             "vertical, perpendicular, parallel, equal_radius, equal_length, collinear, midpoint, symmetric, pitch_circle, named_helpers).\n\n"
             "Raises:\n"
             "    TypeError: an unknown relation, or a value other than True or False.\n\n"
             "Examples:\n"
             "    sk.Line(10, px.Auto({\"horizontal\": True}))")
        .def_property_readonly("relations", [](const AutoValue &a) {
            py::dict out;
            for (const auto &[k, v] : a.switched)
                out[py::str(k)] = v;
            return out;
        }, "relations: dict\n\nThe relations px.Auto({...}) switches; empty for px.Auto.")
        .def("__repr__", [](const AutoValue &a) {
            if (a.switched.empty())
                return std::string("px.Auto");
            std::string text = "px.Auto({";
            for (size_t k = 0; k < a.switched.size(); ++k)
                text += (k ? ", '" : "'") + a.switched[k].first + "': " + (a.switched[k].second ? "True" : "False");
            return text + "})";
        })
        .def("__eq__", [](const AutoValue &a, const py::object &b) {
            return IsAuto(b) && b.cast<const AutoValue &>().switched == a.switched;
        })
        .def("__hash__", [](const AutoValue &a) { return py::hash(py::str(std::to_string(a.switched.size()))); })
        .def("__bool__", [](const AutoValue &) -> bool {
            throw py::type_error("px.Auto has no truth value: it stands for a value worked out automatically");
        });
    m.attr("Auto") = AutoValue{};
    py::class_<MinimalValue>(m, "MinimalType",
                             "The type of px.Minimal, a selection's propagate= that takes what it names alone, without "
                             "propagating across the ends.")
        .def("__repr__", [](const MinimalValue &) { return std::string("px.Minimal"); })
        .def("__eq__", [](const MinimalValue &, const py::object &b) { return IsA<MinimalValue>(b); })
        .def("__hash__", [](const MinimalValue &) { return py::hash(py::str("px.Minimal")); });
    m.attr("Minimal") = MinimalValue{};
    auto cfg = py::class_<Config>(m, "config", py::metaclass(scope["ConfigMeta"]),
                                  "The defaults of planex: the absolute tolerance k * eps * S (S the largest coordinate "
                                  "magnitude involved), and the fit and cleanup values the OCC exports take by default.");
    for (auto [name, value, doc] : {std::tuple{"eps", &config::state->eps, "eps: float\n\nThe relative rounding eps of the tolerance k * eps * "
                                                                            "S, positive and finite."},
                                    std::tuple{"k", &config::state->k, "k: float\n\nThe factor k of the tolerance k * eps * S, positive and finite."}})
        cfg.def_property_static(name, [value](py::object) { return *value; }, [name, value](py::object, double v) {
            if (!(v > 0.0) || !std::isfinite(v))
                throw py::value_error(std::string("config.") + name + " = " + std::to_string(v) + ": it is positive and finite");
            *value = v;
        }, doc);
    ConfigValue(cfg, "spline_tol", config::state->spline_tol,
                "spline_tol: float\n\nThe largest deviation of a spline's arc approximation, relative to the diagonal of its points' bounding box.");
    cfg.def_property_static("spline_style", [](py::object) { return std::string(StyleName(config::state->spline_style)); },
                            [](py::object, const py::object &v) {
                                if (v.is_none())
                                    throw py::value_error("config.spline_style = None: it is 'quintic', 'averaged' or 'clamped'");
                                config::state->spline_style = StyleArg(v, "config.spline_style");
                            },
                            "spline_style: str\n\nThe style of a spline drawn without style=: 'quintic' (the least change of curvature, the "
                            "default), 'averaged' (planex's cubic) or 'clamped' (netgen's splines).");
    cfg.def_property_static("default_sketch_type", [m](py::object) { return m.attr(quickSketchDefault ? "QuickSketch" : "Sketch"); },
                            [m](py::object, const py::object &v) {
                                if (v.is(m.attr("QuickSketch")))
                                    quickSketchDefault = true;
                                else if (py::hasattr(m, "Sketch") && v.is(m.attr("Sketch")))
                                    quickSketchDefault = false;
                                else if (py::hasattr(m, "Sketch"))
                                    throw py::value_error("config.default_sketch_type is px.QuickSketch or px.Sketch");
                                else
                                    throw py::value_error("config.default_sketch_type is px.QuickSketch: this planex is built "
                                                          "without px.Sketch (PLANEX_CONSTRAINTS=OFF)");
                            },
                            "default_sketch_type: type\n\nWhat px.Move makes: px.QuickSketch (the default, without constraints) or px.Sketch.");
    cfg.def_property_static("drawing_standard", [](py::object) { return drawingStandard; },
                            [](py::object, const py::object &v) {
                                const std::string s = py::isinstance<py::str>(v) ? v.cast<std::string>() : "";
                                if (s != "DIN" && s != "ASME")
                                    throw py::value_error("config.drawing_standard = " + py::repr(v).cast<std::string>() +
                                                          ": it is 'DIN' or 'ASME'");
                                drawingStandard = s;
                            },
                            "drawing_standard: str\n\nThe standard of px.Sheet and px.Drawing without standard=: 'DIN' (the "
                            "default: first-angle projection, a decimal comma) or 'ASME' (third-angle projection and its symbol, a "
                            "decimal point; the dimension text along the line, A4 to A0 sheets, the title block and millimeters "
                            "stay as DIN's in this version).");
    cfg.def_property_static("export_curves", [](py::object) { return exportCurves; }, [](py::object, bool v) { exportCurves = v; },
                            "export_curves: bool\n\nWhether a px3.Part's exports (ToOCCShape, WriteStep, WriteBrep, WriteIges, an "
                            "assembly's) hold its curves and points next to its body; False (the default) exports the body alone.");
    ConfigValue(cfg, "non_destructive", config::state->non_destructive,
                "non_destructive: bool\n\nWhether px3's operations leave the parts they are given as they were: OpenCASCADE's "
                "Boolean operations (unions, differences, common parts, Glue, Split, Trim, sections, Pad and Pocket up to a face, "
                "Shell) work on a copy of the parts, in OpenCASCADE's normal mode (its own safe mode loses faces where the parts "
                "share edges). True (the default); False lets OpenCASCADE work on the parts themselves, which may raise the "
                "tolerances of their edges and add curves to them, for batch work that never uses a part again.");
    ConfigValue(cfg, "max_preview_edges", config::state->max_preview_edges,
                "max_preview_edges: int\n\nThe most edges a notebook picture of an object draws; above it the object shows its text repr.");
    ConfigValue(cfg, "max_preview_edges_3d", config::state->max_preview_edges_3d,
                "max_preview_edges_3d: int\n\nThe most edges a notebook picture of a px3.Shape draws (an isometric drawing, about 7 ms "
                "an edge); above it the part shows its text repr.");
    cfg.def_property_static("tessellation", [](py::object) {
                                const Tessellation &t = config::state->tessellation;
                                return py::dict(py::arg("deflection") = t.deflection, py::arg("angle") = t.angle);
                            },
                            [](py::object, const py::object &v) { SetTessellation(v); },
                            "tessellation: dict\n\nThe tessellation of planex's 3D views (plot3d), netgen's two values: deflection, "
                            "the chord error, relative as netgen takes it, and angle, the most an edge segment turns, in degrees (at "
                            "most 360/angle segments per full circle). Read as a dict, set as a dict, which changes only the values it "
                            "names; netgen's defaults 0.01 and 28.65. Coarser values draw large models faster.");
    ConfigFit(cfg, "fit_splines", config::state->spline_fit);
    ConfigFit(cfg, "fit_arcs", config::state->arc_fit);
    cfg.def_property_static("pcb_simplify_options", [](py::object) { return PcbOptions(); },
                            [](py::object, const py::object &v) { SetPcbOptions(v); },
                            "pcb_simplify_options: dict\n\nThe defaults of the board readers (px.FromKiCad): Simplify's options as a dict "
                            "(fit_splines, remove_edges_smaller, close_gaps_smaller, remove_free_edges, merge_collinear_closer, "
                            "remove_faces_smaller, merge_small_faces_instead, fit_arcs, remove_holes_smaller, merge_slivers_thinner; the fits "
                            "as px.config.fit_arcs reads them). Sizes no board is made with: 10 um (1e-5 m) for edges, gaps, collinear "
                            "points and slivers, 5e-8 m^2 for faces (merged), 2e-9 m^2 for holes, arcs fitted within 10 um (max_edge_angle "
                            "60), no splines. Set as a dict, which changes only the options it names (a fit as px.config.fit_arcs).");
    ConfigValue(cfg, "occ_fuse_pre_split", config::state->occ_fuse_pre_split,
                "occ_fuse_pre_split: bool\n\nWhether px3's Boolean operations (unions, differences, common parts, Glue, Split, Trim, "
                "Pocket) first split the faces of the parts that lie on one plane, cylinder, cone, sphere, torus or free-form "
                "surface (one definition, also with u or v reversed, shifted or scaled) against each other in planex, "
                "so that OpenCASCADE has almost nothing left to intersect there (a board with both copper layers glued onto it: "
                "5.2 s with OpenCASCADE alone, 1.3 s). True (the default); False leaves all of it to OpenCASCADE, to compare times "
                "or results. px.config.occ_fuse_pre_split_cleanup sets the cleanup of the split.");
    ConfigValue(cfg, "occ_fuse_skip_edge_contacts", config::state->occ_fuse_skip_edge_contacts,
                "occ_fuse_skip_edge_contacts: bool\n\nWhether px3's Boolean operations (unions, differences, common parts, Glue, Split, "
                "Trim, Pocket) leave out of OpenCASCADE's intersections the pairs of faces that can meet only along edges: a face on "
                "a plane against a face that lies on one side of that plane and crosses it where it meets it (a plane at an angle to "
                "it, a cylinder whose axis is not parallel to it), whose meeting OpenCASCADE finds from the edges; and, on a plane "
                "they split in planex first, two pieces that meet only along their shared edges (900 pads united with their plate: "
                "1.4 s, more than ten times as long intersecting every pair). The results are the same. True (the default); False "
                "intersects every pair, to compare times or results.");
    ConfigValue(cfg, "occ_fuse_merge_faces", config::state->occ_fuse_merge_faces,
                "occ_fuse_merge_faces: bool\n\nWhether px3's unions, differences and common parts, and the pieces of Split and Trim, "
                "merge the faces of their result that lie on one surface and touch into one face, in planex (two boxes side by "
                "side unite into 6 faces, not 10). True (the default); False keeps the faces as OpenCASCADE makes them. Glue keeps "
                "its faces either way; px3.MergeFaces merges on request.");
    ConfigValue(cfg, "merge_faces_on_import", config::state->merge_faces_on_import,
                "merge_faces_on_import: bool\n\nWhether px3.FromStep, px3.FromBrep, FromIges and FromOCC merge the faces of what "
                "they read through OpenCASCADE that lie on one surface and touch into one face, as px3.MergeFaces does (other CAD "
                "often writes a face in pieces); their merge_faces= decides for one call. False (the default) keeps the faces as "
                "read; px.FromStep and px.FromBrep follow it for the files they read through OpenCASCADE.");
    ConfigValue(cfg, "check_on_3d_booleans", config::state->check_on_3d_booleans,
                "check_on_3d_booleans: bool\n\nWhether the own 3D Boolean operations (unions, differences, common parts, Glue) "
                "check their result in full (every face, edge and vertex, each face's curves against its edges) and refuse with "
                "the first problem found, so that no result the check rejects comes back. True (the default); False skips the "
                "check, to compare times.");
    ConfigValue(cfg, "occ_recognize_analytic_faces", config::state->occ_recognize_analytic_faces,
                "occ_recognize_analytic_faces: bool\n\nWhether a free-form face (a B-spline or other surface) that lies as a whole on "
                "the plane, cylinder, cone, sphere or torus of a face it meets counts as lying on that surface, within planex's "
                "tolerance: px3.MergeFaces and the merge after px3's Booleans merge it with that face (a loft's flat side beside a "
                "box's side), and the pre-split splits it on that surface. True (the default); False takes only faces of one "
                "description as one surface.");
    ConfigValue(cfg, "occ_refuse_nearly_coincident_faces", config::state->occ_refuse_nearly_coincident_faces,
                "occ_refuse_nearly_coincident_faces: bool\n\nWhether px3's Boolean operations (unions, differences, common parts, "
                "Glue) raise where two parts' faces lie almost on one another over most of their area: closer than 1e-4 of their "
                "size, yet too far apart to be one surface (two spheres of radius 100, 1e-3 apart), where OpenCASCADE's "
                "intersection fails without an error (the cut empty, the common the whole sphere). True (the default); False "
                "leaves such parts to OpenCASCADE as they are.");
    ConfigValue(cfg, "occ_planex_intersects_analytic_faces", config::state->occ_planex_intersects_analytic_faces,
                "occ_planex_intersects_analytic_faces: bool\n\nA prototype: whether two solids that "
                "occ_refuse_nearly_coincident_faces refuses go through planex's own intersection of their faces instead (each "
                "face's cut with the other traced in its (u, v), the faces split there, the pieces kept by the operation), where "
                "every pair of their faces is a plane, cylinder, cone, sphere or torus against a plane, cylinder, cone or sphere. "
                "False (the default) refuses them; it falls back to the refusal where it does not take a pair.");
    cfg.def_property_static("occ_fuse_pre_split_cleanup", [](py::object) { return PreSplitOptions(); },
                            [](py::object, const py::object &v) { SetPreSplitOptions(v); },
                            "occ_fuse_pre_split_cleanup: dict\n\nThe cleanup px3's Booleans, Glue and Split give the edges of their parts "
                            "that no other face holds (a sheet's edges, edges between two faces of one plane), where they split the faces on "
                            "one plane in planex first: Simplify's cleanup options as a dict (remove_edges_smaller, close_gaps_smaller, "
                            "merge_collinear_closer, remove_faces_smaller, remove_holes_smaller, merge_slivers_thinner, remove_free_edges, "
                            "merge_small_faces_instead). Edges a face off the plane holds too stay as they are. OCC's 1e-7 for edges, gaps "
                            "and collinear points by default, the rest off. Set as a dict, which changes only the options it names.");
    ConfigValue(cfg, "remove_edges_smaller", config::state->cleanup.remove_edges_smaller,
                "remove_edges_smaller: float\n\nThe export default of remove_edges_smaller=: lines and arcs no longer than this are removed.");
    ConfigValue(cfg, "close_gaps_smaller", config::state->cleanup.close_gaps_smaller,
                "close_gaps_smaller: float\n\nThe export default of close_gaps_smaller=: gaps between ends up to this are closed.");
    ConfigValue(cfg, "remove_free_edges", config::state->cleanup.remove_free_edges,
                "remove_free_edges: bool\n\nThe export default of remove_free_edges=: True removes the edges that touch no other edge at either end.");
    ConfigValue(cfg, "merge_collinear_closer", config::state->cleanup.merge_collinear_closer,
                "merge_collinear_closer: float\n\nThe export default of merge_collinear_closer=: two lines whose common vertex is this close to the line "
                "through their far ends become one.");
    ConfigValue(cfg, "remove_faces_smaller", config::state->cleanup.remove_faces_smaller,
                "remove_faces_smaller: float\n\nThe export default of remove_faces_smaller=: faces of less area than this are removed (0: none).");
    ConfigValue(cfg, "merge_small_faces_instead", config::state->cleanup.merge_small_faces_instead,
                "merge_small_faces_instead: bool\n\nThe export default of merge_small_faces_instead=: True unites such a face with the face it shares the "
                "longest boundary with instead.");
    ConfigValue(cfg, "remove_holes_smaller", config::state->cleanup.remove_holes_smaller,
                "remove_holes_smaller: float\n\nThe export default of remove_holes_smaller=: holes of less area than this are filled, a hole with a "
                "face in it stays (0: none).");
    ConfigValue(cfg, "merge_slivers_thinner", config::state->cleanup.merge_slivers_thinner,
                "merge_slivers_thinner: float\n\nThe export default of merge_slivers_thinner=: parts of a face no wider than this go to the face beside "
                "them, gaps that narrow inside a face are filled (0: none).");
    ConfigValue(cfg, "sensitivity_warning", config::state->sensitivity_warning,
                "sensitivity_warning: float\n\nA constraint sketch warns when a small change of its dimensions can move its geometry more than this many "
                "times as much.");
    ConfigValue(cfg, "auto_constraint", config::state->auto_constraint,
                "auto_constraint: bool\n\nThe auto_constraint= of a new px.Sketch (and px.Move making one) when it is not given, True by default: "
                "True finds the relations of auto_constraint_options.");
    cfg.def_property_static("auto_constraint_options", [](py::object) { return AutoConstraintDict(config::state->auto_constraint_options); },
                            [](py::object, const py::object &v) {
                                if (!py::isinstance<py::dict>(v))
                                    throw py::type_error("config.auto_constraint_options: a dict of relations, True or False each, not " +
                                                         py::repr(v).cast<std::string>());
                                config::state->auto_constraint_options =
                                    AutoConstraintOptions(v.cast<py::dict>(), config::state->auto_constraint_options, "config.auto_constraint_options");
                            },
                            "auto_constraint_options: dict\n\nThe relations auto_constraint=True finds where they hold to rounding, each True or False: "
                            "coincident, tangent, concentric, point_on_curve (on by default), horizontal, vertical, perpendicular, parallel, "
                            "equal_radius, equal_length, collinear, midpoint (a point at a line's middle), symmetric (sk.AutoConstrain and "
                            "sk.SuggestConstraints only: about the axes that mirror at least two connected edges onto edges), pitch_circle "
                            "(sk.AutoConstrain only: three or more equal circles equally spaced about a center on a construction circle; "
                            "off), and "
                            "named_helpers (on: the helpers a call names become their "
                            "constraints). Set as a dict, which changes only the relations it names.");
    ConfigValue(cfg, "branch_check_min_length", config::state->branch_check_min_length,
                "branch_check_min_length: float\n\nA line of a constraint sketch shorter than this times the sketch's size has no direction for the branch "
                "check (the check that no line or arc turns round in a solve).");

    py::enum_<CutResult>(m, "CutResult", "How two edges meet in LineEdge.Cut and ArcEdge.Cut.")
        .value("Untouched", CutResult::Untouched, "They have no common point.")
        .value("Crossing", CutResult::Crossing, "They cross or touch at single points.")
        .value("Overlap", CutResult::Overlap, "They share a stretch.")
        .value("Congruent", CutResult::Congruent, "They are the same edge.");

    m.def("Timers", [] {
        py::list timers;
        for (const auto &[name, total] : Profiler::Get().Totals())
            timers.append(py::dict(py::arg("name") = name, py::arg("time") = total.time, py::arg("counts") = total.counts));
        return timers;
    },
          "Timers() -> list[dict]\n\n"
          "The planex timers summed over all threads, each a dict of name, time (s) and counts.\n\n"
          "Examples:\n"
          "    px._planex.Timers()");
    m.def("ResetTimers", [] { Profiler::Get().Reset(); },
          "ResetTimers() -> None\n\n"
          "Sets every planex timer back to zero.\n\n"
          "Examples:\n"
          "    px._planex.ResetTimers()");
    m.def("StartTrace", [] { Profiler::Get().StartTrace(); },
          "StartTrace() -> None\n\n"
          "Records the planex timers of all threads until StopTrace.\n\n"
          "Examples:\n"
          "    px._planex.StartTrace()");
    m.def("StopTrace", [](const std::string &filename) { Profiler::Get().StopTrace(filename); }, py::arg("filename"),
          "StopTrace(filename: str) -> None\n\n"
          "Writes the recorded trace as Chrome trace JSON (ui.perfetto.dev or chrome://tracing).\n\n"
          "Args:\n"
          "    filename: the path of the JSON file.\n\n"
          "Examples:\n"
          "    px._planex.StopTrace(\"trace.json\")");
    cfg.attr("_closed") = true;
}
