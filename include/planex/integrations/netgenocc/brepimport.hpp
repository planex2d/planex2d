// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <TopoDS_Shape.hxx>

#include "planex/brep/shape3d.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    // px3's own B-rep of the shape's solids: vertices, edges and faces in OCC's map order (degenerated edges none of their
    // own), each edge made by its preferred face (plane, cylinder, sphere, torus, cone; ties by OCC's order). Refuses faces
    // on other surfaces, tori whose tube is not thinner than their radius, faces and edges outside a solid, pcurves ending
    // farther from their vertex than its tolerance, and shells that do not close
    // withPictures false: the edges' pictures (pcurves) are not read, as from a file without them
    Shape3d Shape3dOf(const TopoDS_Shape &shape, bool withPictures = true);
    // each face and solid with its subshape's properties; each vertex and edge too where the import kept OCC's vertices
    // and edges as they are (a degenerated edge has no own edge to hold them)
    Shape3d Shape3dOf(const Shape3 &shape);

}
