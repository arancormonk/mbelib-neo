<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Upstream attribution: DSD (not the project license)

Project contributions use GPL-2.0-or-later. These interleave tables are the same, number for number, as
those of DSD ([szechyjs/dsd](https://github.com/szechyjs/dsd)) and keep its ISC license. The files that hold
them name it at their top and are the `dsd-origins` component of `legal/components.json`; see
`legal/status.md` for component scope.

| Tables here | In DSD |
| --- | --- |
| `dstar_dW` and `dstar_dX` in `src/ambe/dstar_frame.c`, part of the library | `dW` and `dX` in `include/dstar_const.h` |
| `p25_row_high`, `p25_col_high`, `p25_row_low` and `p25_col_low` in `tools/quality/mbe_quality_dvsi.c`, a measurement tool | `iW`, `iX`, `iY` and `iZ` in `include/p25p1_const.h` |
| `dmr_row_high`, `dmr_col_high`, `dmr_row_low` and `dmr_col_low` in the same file | `rW`, `rX`, `rY` and `rZ` in `include/dmr_const.h` |

By DSD's history they are the work of DSD's author, who published it without a name and whose code
Jared Szechy has kept at szechyjs/dsd since 2011, and, for D-STAR's, of balr0g.

DSD's notice, as in its `COPYRIGHT` file and at the top of these three files:

Copyright (C) 2010 DSD Author
GPG Key ID: 0x3F1D7FD0 (74EF 430D F7F2 0A48 FCE6  F630 FAA2 635D 3F1D 7FD0)

Permission to use, copy, modify, and/or distribute this software for any
purpose with or without fee is hereby granted, provided that the above
copyright notice and this permission notice appear in all copies.

THE SOFTWARE IS PROVIDED "AS IS" AND ISC DISCLAIMS ALL WARRANTIES WITH
REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY
AND FITNESS.  IN NO EVENT SHALL ISC BE LIABLE FOR ANY SPECIAL, DIRECT,
INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM
LOSS OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE
OR OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION WITH THE USE OR
PERFORMANCE OF THIS SOFTWARE.
