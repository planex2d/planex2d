// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/rollingballmap.hpp"

#include <stdexcept>

#include "planex/brep/ssi/rollingball.hpp"

namespace planex2d {

    // the surface a ball sweeps rolling on two faces, between its two contact lines (`ssi::RollingBallSurface`): u along
    // the centre line, v across from the contact line on the first face to the one on the second; the normal is along the
    // partials' cross product (`ssi::RollingBallSurface::IsAway`: away from the ball's centre or towards it)
    Vector3 RollingBallMap::ToXYZ(const Vertex &uv) const { return surface->PointAt(uv); }

    Vertex RollingBallMap::ToUV(const Vector3 &p) const { return surface->UVOf(p); }

    Vector3 RollingBallMap::Normal(const Vertex &uv) const { return surface->NormalAt(uv); }

    SurfacePartials RollingBallMap::Partials(const Vertex &uv) const { return surface->AllPartialsAt(uv); }

    double RollingBallMap::AreaElement(const Vertex &uv) const {
        const SurfacePartials p = surface->PartialsAt(uv);
        return Norm(Cross(p.u, p.v));
    }

    // a closed centre line: one turn along u
    std::vector<Affine2> RollingBallMap::Seams() const {
        if (!surface->IsClosed())
            return {};
        return {Affine2::Translation({surface->Length(), 0.0})};
    }

    BBox3 RollingBallMap::Box() const { return surface->Box(); }

    RollingBallMap &RollingBallMap::Translate(const Vector3 &v) {
        ssi::RollingBallSurface moved = *surface;
        moved.Translate(v);
        surface = std::make_shared<const ssi::RollingBallSurface>(std::move(moved));
        return *this;
    }

    RollingBallMap &RollingBallMap::Move(const RigidMotion &g) {
        ssi::RollingBallSurface moved = *surface;
        moved.Move(g);
        surface = std::make_shared<const ssi::RollingBallSurface>(std::move(moved));
        return *this;
    }

    // v turns (the ball's two faces swapped): the pictures mirror in v = across / 2
    std::array<Vertex, 2> RollingBallMap::Mirror(const AxisSystem &plane) {
        ssi::RollingBallSurface mirrored = *surface;
        mirrored.Mirror(plane);
        surface = std::make_shared<const ssi::RollingBallSurface>(std::move(mirrored));
        return {Vertex{0.0, 0.5 * surface->Across()}, Vertex{1.0, 0.0}};
    }

    RollingBallMap &RollingBallMap::Scale(const Vector3 &p, double s) {
        ssi::RollingBallSurface scaled = *surface;
        scaled.Scale(p, s);
        surface = std::make_shared<const ssi::RollingBallSurface>(std::move(scaled));
        return *this;
    }

}
