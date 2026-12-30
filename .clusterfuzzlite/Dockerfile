# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
FROM gcr.io/oss-fuzz-base/base-builder@sha256:1f9cf74bc3d7029b528494542f9d9851b256dceed38d3f420989434dc5ae0760

COPY . $SRC/mbelib-neo
WORKDIR $SRC/mbelib-neo
RUN . tools/ci-dependency-pins.env && \
    tools/fetch-pinned-git.sh https://github.com/arancormonk/pffft-neo.git "$PFFFT_SHA" "$SRC/pffft-neo"
COPY .clusterfuzzlite/build.sh $SRC/
