<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Upstream attribution: mbelib (not the project license)

mbelib-neo began as a fork of [lwvmobile/mbelib](https://github.com/lwvmobile/mbelib), which is a fork of
[szechyjs/mbelib](https://github.com/szechyjs/mbelib). Project contributions use GPL-2.0-or-later; what comes from
mbelib keeps its ISC license. The files that hold code, tables or declarations of mbelib name it at
their top and are the `isc-origins` component of `legal/components.json`; see `legal/status.md` for
component scope.

By mbelib's history, what remains of it here is the work of:

- mbelib's author, who published it in 2010 without a name and signed it with the key in `mbelib_Author.pgp`;
- Jared Szechy, who has kept it at szechyjs/mbelib since 2011;
- balr0g: the D-STAR (AMBE 3600x2400) decoder and its tables, and the CMake build with its uninstall script;
- lwvmobile: the tone frames of AMBE+2 and D-STAR (the public tone functions and where the decoders call
  them), the option that leaves tones out, and debug output on stderr;
- Jalakas: the complete Golay correction table and the corrected bit conversion of IMBE 7100x4400;
- rainbow: the link settings for Windows.

mbelib's notice, as in its `COPYRIGHT` file and at the top of its sources:

Copyright (C) 2010 mbelib Author
GPG Key ID: 0xEA5EFE2C (9E7A 5527 9CDC EBF7 BF1B  D772 4F98 E863 EA5E FE2C)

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
