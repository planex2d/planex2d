# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The OCC-based px3, kept beside px3 while px3 moves to planex's own kernel; it goes when the move is done.

The same calls as px3 on OpenCASCADE (planex2d-occ), to compare a result of the own kernel with OCC's.

Examples:
    from planex import px3occ
    box = px3occ.Box((0, 0, 0), 10, 20, 5)
"""
from .px3 import *  # noqa: F401,F403
from .px3 import __all__  # noqa: F401
