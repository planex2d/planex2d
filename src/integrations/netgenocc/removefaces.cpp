// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/removefaces.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include <BRepAlgoAPI_Defeaturing.hxx>
#include <TopExp_Explorer.hxx>

#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    namespace {

        std::vector<int> FacesUpTo(const Shape3 &part, const std::vector<int> &seeds, const std::vector<int> &keep) {
            std::vector<bool> taken((size_t)part.Count(TopAbs_FACE), false), stop(taken);
            for (int k : keep)
                stop[(size_t)k] = true;
            std::vector<int> out;
            for (int s : seeds)
                if (!taken[(size_t)s]) {
                    taken[(size_t)s] = true;
                    out.push_back(s);
                }
            for (size_t n = 0; n < out.size(); ++n)
                for (TopExp_Explorer x(part.SubShape(TopAbs_FACE, out[n]), TopAbs_EDGE); x.More(); x.Next())
                    for (int f : part.IndicesAround(TopAbs_FACE, x.Current()))
                        if (!taken[(size_t)f] && !stop[(size_t)f]) {
                            taken[(size_t)f] = true;
                            out.push_back(f);
                        }
            return out;
        }

    }

    // OCC's defeaturing removes a face or not by the order the faces are given in (a housing's twelve rounds: eleven in
    // one order, all twelve reversed), so an order it refuses is tried once more reversed; the message names the faces
    // the given order left
    TopoDS_Shape FacesRemoved(const Shape3 &part, const std::vector<int> &faces, const std::vector<int> &keep) {
        std::vector<int> removed = keep.empty() ? faces : FacesUpTo(part, faces, keep);
        if (removed.size() + keep.size() == (size_t)part.Count(TopAbs_FACE))
            throw std::invalid_argument("RemoveFaces: the faces to remove reach every face not kept; keep= does not close a feature off");
        const TopoDS_Shape solid = part.Exported();
        std::string failed;
        for (int round = 0; round < 2; ++round) {
            BRepAlgoAPI_Defeaturing defeat;
            defeat.SetShape(solid);
            for (int f : removed)
                defeat.AddFaceToRemove(part.SubShape(TopAbs_FACE, f));
            defeat.SetRunParallel(true);
            defeat.Build();
            std::string left;
            for (int f : removed)
                if (!defeat.IsDone() || !defeat.IsDeleted(part.SubShape(TopAbs_FACE, f)))
                    left += (left.empty() ? "Face." : ", Face.") + std::to_string(f + 1);
            if (left.empty()) {
                PropagateProperties(defeat, solid);
                return defeat.Shape();
            }
            if (round == 0)
                failed = left;
            std::reverse(removed.begin(), removed.end());
        }
        throw std::invalid_argument("RemoveFaces: OCC cannot remove " + failed + "; their neighbours do not meet when extended");
    }

}
