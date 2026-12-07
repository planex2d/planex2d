// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/featureorder.hpp"

#include <algorithm>
#include <utility>

#include <BRep_Builder.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>

#include "planex/integrations/netgenocc/compound.hpp"

namespace planex2d {

    namespace {

        // #0 and its pieces first, then the sides by their numbers, then #E and the faces later steps made
        std::vector<int> OrderKey(const std::string &tag) {
            if (tag.size() < 2 || tag[0] != '#' || tag[1] == 'E')
                return {2};
            std::vector<int> key;
            for (size_t at = 1; at < tag.size();) {
                const size_t dot = std::min(tag.find('.', at), tag.size());
                key.push_back(std::stoi(tag.substr(at, dot - at)));
                at = dot + 1;
            }
            key.insert(key.begin(), key[0] == 0 ? 0 : 1);
            return key;
        }

        TopoDS_Shape FacesInOrder(const TopoDS_Shape &s) {
            const std::vector<TopoDS_Face> order = SweptOrder(s);
            ClearIdsOf(s);
            if (s.ShapeType() == TopAbs_FACE)
                return s;
            BRep_Builder b;
            TopoDS_Shape out;
            if (s.ShapeType() == TopAbs_SHELL) {
                TopoDS_Shell shell;
                b.MakeShell(shell);
                shell.Closed(s.Closed());
                out = shell;
            } else {
                TopoDS_Compound compound;
                b.MakeCompound(compound);
                out = compound;
            }
            for (const TopoDS_Face &f : order)
                b.Add(out, f);
            return out;
        }

    }

    void SwapCapTags(const TopoDS_Shape &s) {
        for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next()) {
            const std::string tag = IdOf(f.Current());
            if (tag == "#0")
                SetIdOf(f.Current(), "#E");
            else if (tag == "#E")
                SetIdOf(f.Current(), "#0");
        }
    }

    // the faces keep their orientation in the shell
    TopoDS_Solid InFaceOrder(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &order) {
        BRep_Builder b;
        TopoDS_Shell shell;
        b.MakeShell(shell);
        for (const TopoDS_Face &f : order)
            for (TopExp_Explorer x(solid, TopAbs_FACE); x.More(); x.Next())
                if (x.Current().IsSame(f)) {
                    b.Add(shell, x.Current());
                    break;
                }
        shell.Closed(true);
        TopoDS_Solid out;
        b.MakeSolid(out);
        b.Add(out, shell);
        if (netgen::OCCGeometry::HaveProperties(solid)) {
            const netgen::ShapeProperties p = netgen::OCCGeometry::GetProperties(solid);
            netgen::OCCGeometry::GetProperties(out) = p;
        }
        return out;
    }

    std::vector<TopoDS_Face> SweptOrder(const TopoDS_Shape &solid) {
        std::vector<std::pair<std::vector<int>, TopoDS_Face>> faces;
        for (TopExp_Explorer f(solid, TopAbs_FACE); f.More(); f.Next())
            faces.emplace_back(OrderKey(IdOf(f.Current())), TopoDS::Face(f.Current()));
        std::ranges::stable_sort(faces, {}, [](const auto &f) { return f.first; });
        std::vector<TopoDS_Face> out;
        for (const auto &f : faces)
            out.push_back(f.second);
        return out;
    }

    // a feature's own part: its faces in its order, every tag and id of its pieces cleared for the numbering under its scope
    TopoDS_Shape InSweptOrder(const TopoDS_Shape &shape) {
        std::vector<TopoDS_Solid> solids;
        for (TopExp_Explorer s(shape, TopAbs_SOLID); s.More(); s.Next()) {
            const std::vector<TopoDS_Face> order = SweptOrder(s.Current());
            ClearIdsOf(s.Current());
            solids.push_back(InFaceOrder(s.Current(), order));
        }
        if (!solids.empty())
            return OneOrCompound(solids);
        if (shape.ShapeType() != TopAbs_COMPOUND)
            return FacesInOrder(shape);
        BRep_Builder b;
        TopoDS_Compound out;
        b.MakeCompound(out);
        for (TopoDS_Iterator i(shape); i.More(); i.Next())
            b.Add(out, FacesInOrder(i.Value()));
        return out;
    }

    // a cut feature's tools: their faces numbered under its scope before the cut carries them into the result
    void NumberFaces(const std::vector<TopoDS_Solid> &solids, const std::string &scope) {
        int n = 0;
        for (const TopoDS_Solid &s : solids) {
            const std::vector<TopoDS_Face> order = SweptOrder(s);
            ClearIdsOf(s);
            for (const TopoDS_Face &f : order)
                SetIdOf(f, scope + ".Face." + std::to_string(++n));
        }
    }

}
