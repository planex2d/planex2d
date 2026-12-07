# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.measurements: measurements of 3D parts and their elements for part.Measure(f) and part.Measure(f, id=...)."""
from __future__ import annotations

from typing import Any, Callable

__all__ = ["PrincipalMoments"]


def PrincipalMoments() -> Callable:
    """A measurement: the principal moments of inertia about the center and their axes.

    The moments of the volume, without solids of the area, without faces of the length, as Measure()["inertia"] holds
    them.

    Returns:
        the measurement f(obj), for obj.Measure(f) and obj.Measure(f, id=...): a dict of I1 >= I2 >= I3 and axes, the
        unit vector of each, in that order.

    Examples:
        part.Measure(px3.measurements.PrincipalMoments())["I1"]
        part.Measure(px3.measurements.PrincipalMoments(), id="principal")
    """

    def measure(obj: Any, **_: Any) -> dict:
        import numpy as np

        values, vectors = np.linalg.eigh(np.asarray(obj.Measure()["inertia"], float))
        order = np.argsort(values)[::-1]
        return {"I1": float(values[order[0]]), "I2": float(values[order[1]]), "I3": float(values[order[2]]),
                "axes": tuple(tuple(float(c) for c in vectors[:, k]) for k in order)}

    return measure
