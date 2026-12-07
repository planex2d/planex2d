// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include <TopAbs_ShapeEnum.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Trsf.hxx>

#include "planex/core/objectid.hpp"
#include "planex/core/properties.hpp"
#include "planex/wire/propagation.hpp"

namespace planex2d {

    // OCC's Booleans wrap their result in a compound, also a single solid: a compound of one shape is that shape
    inline TopoDS_Shape Unwrapped(TopoDS_Shape s) {
        while (s.ShapeType() == TopAbs_COMPOUND && s.NbChildren() == 1)
            s = TopoDS_Iterator(s).Value();
        return s;
    }

    class Shape3 {
        public:
            explicit Shape3(const TopoDS_Shape &shape);
            Shape3(const TopoDS_Shape &shape, const std::string &scope);

            const TopoDS_Shape &OCC() const { return shape; }
            TopAbs_ShapeEnum Kind() const { return Unwrapped(shape).ShapeType(); }
            const std::string &Id() { return id.Get(); }
            void SetId(std::string s) { id.id = std::move(s); }
            uint64_t Changes() const { return changes; }
            int Count(TopAbs_ShapeEnum kind) const { return maps[Slot(kind)].Extent(); }
            const TopoDS_Shape &SubShape(TopAbs_ShapeEnum kind, int i) const { return maps[Slot(kind)](i + 1); }
            int IndexOf(const TopoDS_Shape &s) const { return maps[Slot(s.ShapeType())].FindIndex(s) - 1; }
            const Properties &Props(TopAbs_ShapeEnum kind, int i) const { return props[Slot(kind)][(size_t)i]; }
            void SetProps(TopAbs_ShapeEnum kind, int i, Properties p) { props[Slot(kind)][(size_t)i] = std::move(p); }
            std::string IdAt(TopAbs_ShapeEnum kind, int i) const;
            void SetIdAt(TopAbs_ShapeEnum kind, int i, const std::string &id);
            void ScaleSizes(double s, bool scaleMaxh, bool scaleMinh) {
                for (std::vector<Properties> &all : props)
                    for (Properties &p : all)
                        if (p)
                            p = ScaledSizes(p, s, scaleMaxh, scaleMinh);
            }

            void Replace(const TopoDS_Shape &s);
            TopoDS_Shape Exported() const;
            Shape3 Fused(const TopoDS_Shape &other, const std::string &scope) const;
            Shape3 Subtracted(const TopoDS_Shape &other, const std::string &scope) const;
            Shape3 Intersected(const TopoDS_Shape &other, const std::string &scope) const;
            void Transform(const gp_Trsf &t);
            Shape3 Transformed(const gp_Trsf &t) const;
            Shape3 Prefixed(const std::string &place) const;
            void Rename(const std::string &to);
            void RenameScope(const std::string &from, const std::string &to);
            std::vector<int> IndicesWithin(TopAbs_ShapeEnum kind, const TopoDS_Shape &sub) const;
            std::vector<int> IndicesAround(TopAbs_ShapeEnum kind, const TopoDS_Shape &sub) const;
            std::vector<int> Propagated(TopAbs_ShapeEnum kind, const std::vector<int> &seeds, Continuity c, const std::vector<int> &among) const;
            void Number(const std::string &scope);

        private:
            TopoDS_Shape shape;
            std::array<TopTools_IndexedMapOfShape, 4> maps;
            std::array<std::vector<Properties>, 4> props;
            ObjectId id{"Shape"};
            std::string scope;
            uint64_t changes = 0;

            // the slots of solids, faces, edges and vertices, by TopAbs_ShapeEnum's order
            static size_t Slot(TopAbs_ShapeEnum kind) {
                constexpr size_t slot[] = {0, 0, 0, 0, 1, 0, 2, 3};
                return slot[kind];
            }
            void Map();
            void Index();
    };

}
