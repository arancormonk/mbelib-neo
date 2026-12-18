// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
 */

/*
 * A D-STAR prediction history held apart from the repeated model, as releases
 * 2.6.3 to 2.6.15 committed one after a voice frame with an uncorrectable C0
 * word (#155): the frame played as a lost frame, a repeat of
 * the model before it, and its own decode (its log2Ml against the history
 * before it, and its harmonic count in the word, MBE_AMBE2400_HISTORY_HELD)
 * became the history the next frame predicted from. The library no longer
 * writes one (an untrusted frame commits nothing, #253), but a state such a
 * release saved may hold one, and every reader of it stays: the tests seed it
 * with seed_held_history(), as those releases left it.
 */
#ifndef MBELIB_TESTS_AMBE2400_HELD_HISTORY_H
#define MBELIB_TESTS_AMBE2400_HELD_HISTORY_H

#include <assert.h>
#include <string.h>

#include "ambe3600x2400_internal.h"
#include "mbelib-neo/mbelib.h"

/*
 * After a lost frame (b0 125, or any frame the decoders did not trust) has
 * played from the states `cur_before` and `prev_before`, give the states what
 * such a release left for the voice frame `d` in its place:
 *  - its decode against the history before it (a held one resolved), with the
 *    states as the release decoded it (with one state as cur_mp and
 *    prev_mp_enhanced, cur_mp first took a held history's log2Ml);
 *  - prev_mp and cur_mp hold that decode's log2Ml, and the word its harmonic
 *    count in place of any history bits (the rest of the word, a held tone or
 *    the error level's mute, as the lost frame left it);
 *  - the last synthesized frame takes the word where the frame left its model
 *    there (a repeat short of the repeat limit, not one that goes on with a
 *    held tone), and the log2Ml it played: prev_mp's, which the decode had
 *    extended above prev_mp's harmonic count, unless a history was held
 *    before. With one state as cur_mp and prev_mp_enhanced that state is the
 *    last synthesized frame throughout and keeps the log2Ml it played.
 * The edge values that release's decode wrote into prev_mp's Ml and log2Ml
 * (slot 0, and the slots above prev_mp's harmonic count), which the repeat
 * then carried into the other states, are not reproduced: those slots are no
 * part of a model. With 2.6.15's library, streams seeded so played sample for
 * sample as the streams that wrote the history, and their states differed
 * only in those slots.
 * Returns the decode's harmonic count.
 */
static inline int
seed_held_history(const char d[49], const mbe_parms* cur_before, const mbe_parms* prev_before, mbe_parms* cur,
                  mbe_parms* prev, mbe_parms* enh) {
    mbe_parms decoded = *cur_before, history = *prev_before;
    const int held_before = mbe_ambe2400_history_held(prev_before);
    if (cur == enh && held_before) {
        memcpy(decoded.log2Ml, prev_before->log2Ml, sizeof(decoded.log2Ml));
    }
    const int rc = mbe_decodeAmbe2400Parms(d, &decoded, &history);
    assert(rc == 0);
    (void)rc;
    const int word = MBE_AMBE2400_HISTORY_HELD | (decoded.L << MBE_AMBE2400_HISTORY_L_SHIFT);
    const int voice_path = (prev->Vl[0] & MBE_AMBE2400_TONE_HELD) == 0 && cur->repeatCount < MBE_MAX_FRAME_REPEATS;
    memcpy(prev->log2Ml, decoded.log2Ml, sizeof(prev->log2Ml));
    prev->Vl[0] = (prev->Vl[0] & ~MBE_AMBE2400_HISTORY_BITS) | word;
    cur->Vl[0] = (cur->Vl[0] & ~MBE_AMBE2400_HISTORY_BITS) | word;
    if (cur == enh) {
        if (!held_before) {
            memcpy(cur->log2Ml, history.log2Ml, sizeof(cur->log2Ml));
        }
        return decoded.L;
    }
    memcpy(cur->log2Ml, decoded.log2Ml, sizeof(cur->log2Ml));
    if (voice_path) {
        enh->Vl[0] = (enh->Vl[0] & ~MBE_AMBE2400_HISTORY_BITS) | word;
        if (!held_before) {
            memcpy(enh->log2Ml, history.log2Ml, sizeof(enh->log2Ml));
        }
    }
    return decoded.L;
}

#endif /* MBELIB_TESTS_AMBE2400_HELD_HISTORY_H */
