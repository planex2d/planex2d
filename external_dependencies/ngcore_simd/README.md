# ngcore SIMD headers

The SIMD headers of netgen's core library ngcore (`libsrc/core` of netgen, by Joachim Schoeberl and Matthias
Hochsteger), copied unchanged on 2026-12-04 from netgen 6.2.2607-173-g5bb3cbc2. Licence: LGPL-2.1, see `LICENSE`;
netgen's authors: `AUTHORS`.

Two files here are planex2d's own and not netgen's: `ngcore_api.hpp` and `array.hpp` (added 2026-12-14) stand in for
ngcore's headers of those names with only what the SIMD headers use, so that the seven copied files compile without the
rest of ngcore. The copied files are unchanged.

Compiled into planex2d's core since 2026-12-14 (`src/curves/septicpieces.cpp`), under the namespace `planex2d_simd`
(the including source renames `ngcore` while it includes them: the OCC module links netgen's own ngcore). Included in
sources only, never beside netgen's own headers: the two share their include guards.
