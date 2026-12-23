// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "planex/brep/shape3d.hpp"

namespace planex2d {

    // the shape without the faces, each gap closed by the surfaces of the faces around it running on until they meet; keep: the
    // faces to remove grow across edges up to these, empty for none
    Shape3d FacesRemoved(const Shape3d &s, const std::vector<uint32_t> &faces, const std::vector<uint32_t> &keep, const std::string &call);

}
