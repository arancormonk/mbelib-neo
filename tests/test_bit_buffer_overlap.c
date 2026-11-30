// SPDX-License-Identifier: GPL-2.0-or-later
/**
 * @file
 * @brief Parameter bits that share storage with the caller's state.
 *
 * The parameter-bit entry points take a bit buffer and the caller's state.
 * They validate the bits (every byte 0 or 1) and then decode them while
 * writing the state, and nothing in their signatures says that the two are
 * apart. A decoder that read the buffer again after its first write would
 * read bytes it had not validated, which need not be bits: the D-STAR decoder
 * formed its gain index from such bytes (a shift of a negative value, an
 * index outside its table), and all three decoded other bits than the caller
 * gave. Each entry point now takes the bits once, on entry: with the buffer
 * anywhere inside the storage of the three states, a call returns the status,
 * the samples and the result, and leaves the states, of the same call with
 * the same bits in storage of their own.
 */
#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "mbelib-neo/mbelib.h"

/* Room before and after the states for a buffer that only partly overlaps them. */
#define PAD 96

struct block {
    char before[PAD];
    mbe_parms st[3];
    char after[PAD];
};

enum entry {
    DSTAR_PARMS,
    DSTAR_DATAF,
    DSTAR_DATA,
    R33_PARMS,
    R33_DATAF,
    R33_DATA,
    P25_PARMS,
    P25_DATAF,
    P25_DATA,
    PROVOICE_DATAF,
    ENTRY_COUNT,
};

static const char* const k_entry_names[ENTRY_COUNT] = {
    "mbe_decodeAmbe2400Parms",  "mbe_processAmbe2400Dataf",
    "mbe_processAmbe2400Data",  "mbe_decodeAmbe2450Parms",
    "mbe_processAmbe2450Dataf", "mbe_processAmbe2450Data",
    "mbe_decodeImbe4400Parms",  "mbe_processImbe4400Dataf",
    "mbe_processImbe4400Data",  "mbe_processImbe4400Dataf (ProVoice)",
};

static size_t
bit_count(enum entry e) {
    return (e >= P25_PARMS) ? (size_t)88 : (size_t)49;
}

/* A fixed xorshift sequence: the test's own bits, the same in every build. */
static uint32_t
next_random(uint32_t* state) {
    *state ^= *state << 13;
    *state ^= *state >> 17;
    *state ^= *state << 5;
    return *state;
}

/* Tone frames that play: D-STAR's (b0 126, tone index 40, volume 180) and rate
 * 33's (tone ID 40 at amplitude 127), as their 49 parameter bits. Their paths
 * read the tone's fields after the decode. */
static const char k_dstar_tone[] = "1111110100001011000000000000000000000000001010000";
static const char k_r33_tone[] = "1111111111110010100000101000001010000010100010000";

/* The bit patterns: all zeros, all ones, a pseudo-random one, the codec's
 * tone frame (P25 has none of its own: a second pseudo-random one), and that
 * frame again with four corrected errors reported in the caller's result,
 * where rate 33 decides between the tone and a repeat on the tone's fields. */
#define PATTERN_COUNT 5
#define PATTERN_TONE  3
#define PATTERN_ERRS  4

static int
pattern_errors(int pattern) {
    return (pattern == PATTERN_ERRS) ? 4 : 0;
}

static void
pattern_bits(enum entry e, int pattern, char* bits, size_t n) {
    const int shape = (pattern == PATTERN_ERRS) ? PATTERN_TONE : pattern;
    uint32_t state = 0x9E3779B9u + ((uint32_t)shape * 7919u);
    const char* tone = NULL;
    if (e <= DSTAR_DATA) {
        tone = k_dstar_tone;
    } else if (e <= R33_DATA) {
        tone = k_r33_tone;
    }
    for (size_t i = 0; i < n; ++i) {
        const uint32_t r = next_random(&state);
        bits[i] = (char)(r & 1u);
        if (shape <= 1) {
            bits[i] = (char)shape;
        } else if (shape == PATTERN_TONE && tone != NULL) {
            bits[i] = (char)(tone[i] - '0');
        }
    }
}

static int
process_float(enum entry e, float* out, mbe_process_result* r, const char* bits, mbe_parms st[3]) {
    if (e == DSTAR_DATAF) {
        return mbe_processAmbe2400Dataf(out, r, bits, &st[0], &st[1], &st[2]);
    }
    if (e == R33_DATAF) {
        return mbe_processAmbe2450Dataf(out, r, bits, &st[0], &st[1], &st[2]);
    }
    if (e == PROVOICE_DATAF) {
        r->flags |= MBE_PROCESS_FLAG_PROVOICE;
    }
    return mbe_processImbe4400Dataf(out, r, bits, &st[0], &st[1], &st[2]);
}

/* Three ordinary frames with their bits apart, so that the states are a stream's. */
static void
warm_up(enum entry e, struct block* b) {
    enum entry codec = (e == PROVOICE_DATAF) ? PROVOICE_DATAF : P25_DATAF;
    uint32_t state = 0x01234567u;
    if (e <= DSTAR_DATA) {
        codec = DSTAR_DATAF;
    } else if (e <= R33_DATA) {
        codec = R33_DATAF;
    }
    memset(b, 0, sizeof(*b));
    mbe_initMbeParms(&b->st[0], &b->st[1], &b->st[2]);
    for (int f = 0; f < 3; ++f) {
        char bits[88];
        float out[160];
        mbe_process_result r;
        for (size_t i = 0; i < sizeof(bits); ++i) {
            bits[i] = (char)(next_random(&state) & 1u);
        }
        bits[0] = 0; /* a voice pitch code in every codec */
        mbe_initProcessResult(&r);
        const int status = process_float(codec, out, &r, bits, b->st);
        assert(status >= 0);
    }
}

struct outcome {
    int status;
    float out[160];
    short pcm[160];
    mbe_process_result result;
};

static void
call(enum entry e, const char* bits, int errors, mbe_parms st[3], struct outcome* o) {
    memset(o, 0, sizeof(*o));
    mbe_initProcessResult(&o->result);
    o->result.total_errors = errors;
    /* The mute noise of a muted frame comes from the thread's generator. */
    mbe_setThreadRngSeed(0x4242u);
    switch (e) {
        case DSTAR_PARMS: o->status = mbe_decodeAmbe2400Parms(bits, &st[0], &st[1]); break;
        case R33_PARMS: o->status = mbe_decodeAmbe2450Parms(bits, &st[0], &st[1]); break;
        case P25_PARMS: o->status = mbe_decodeImbe4400Parms(bits, &st[0], &st[1]); break;
        case DSTAR_DATA: o->status = mbe_processAmbe2400Data(o->pcm, &o->result, bits, &st[0], &st[1], &st[2]); break;
        case R33_DATA: o->status = mbe_processAmbe2450Data(o->pcm, &o->result, bits, &st[0], &st[1], &st[2]); break;
        case P25_DATA: o->status = mbe_processImbe4400Data(o->pcm, &o->result, bits, &st[0], &st[1], &st[2]); break;
        default: o->status = process_float(e, o->out, &o->result, bits, st); break;
    }
}

/* Two objects by their bytes, a word at a time: the states hold floats,
 * compared as stored. */
static int
same_bytes(const void* a, const void* b, size_t n) {
    const unsigned char* x = (const unsigned char*)a;
    const unsigned char* y = (const unsigned char*)b;
    size_t i = 0;
    for (; i + sizeof(uint64_t) <= n; i += sizeof(uint64_t)) {
        uint64_t p, q;
        memcpy(&p, x + i, sizeof(p));
        memcpy(&q, y + i, sizeof(q));
        if (p != q) {
            return 0;
        }
    }
    for (; i < n; ++i) {
        if (x[i] != y[i]) {
            return 0;
        }
    }
    return 1;
}

static int
same_outcome(const struct outcome* a, const struct outcome* b) {
    return a->status == b->status && same_bytes(a->out, b->out, sizeof(a->out))
           && same_bytes(a->pcm, b->pcm, sizeof(a->pcm)) && a->result.flags == b->result.flags
           && a->result.total_errors == b->result.total_errors
           && a->result.protected_errors == b->result.protected_errors && a->result.c0_errors == b->result.c0_errors
           && a->result.c4_errors == b->result.c4_errors;
}

/*
 * One entry point: the bits of each pattern at every `step`-th offset from
 * where the buffer only just reaches the states to where it only just leaves
 * them. The states of the call with the bits inside hold those bits wherever
 * the call left them alone, and so does the copy the other call starts from:
 * the two blocks are compared whole.
 */
static long
check_entry(enum entry e, size_t step) {
    static struct block warm, inside, apart;
    const size_t n = bit_count(e);
    const size_t states_at = offsetof(struct block, st);
    const size_t first = states_at - (n - 1u);
    const size_t last = states_at + sizeof(warm.st) - 1u;
    long cases = 0;
    /* The buffer reaches into the room before the states and into the room
     * after them, and no further. */
    assert(n <= sizeof(warm.before));
    assert(n <= sizeof(warm.after));
    warm_up(e, &warm);
    for (int pattern = 0; pattern < PATTERN_COUNT; ++pattern) {
        char bits[88];
        pattern_bits(e, pattern, bits, n);
        for (size_t at = first; at <= last; at += step) {
            struct outcome with_inside, with_apart;
            char* const within = (char*)&inside + at;
            memcpy(&inside, &warm, sizeof(inside));
            memcpy(within, bits, n);
            memcpy(&apart, &inside, sizeof(apart));
            call(e, within, pattern_errors(pattern), inside.st, &with_inside);
            call(e, bits, pattern_errors(pattern), apart.st, &with_apart);
            if (!same_outcome(&with_inside, &with_apart) || !same_bytes(&inside, &apart, sizeof(inside))) {
                printf("%s, pattern %d, bits %zu bytes into the block (the states start at %zu): status %d inside, %d "
                       "apart\n",
                       k_entry_names[e], pattern, at, states_at, with_inside.status, with_apart.status);
                (void)fflush(stdout);
                assert(0);
            }
            ++cases;
        }
    }
    return cases;
}

/* The two tone frames play as tones, with four errors reported too: a fixture
 * that stopped doing so would leave the tone paths' reads unexercised. */
static void
check_tone_fixtures(void) {
    static const enum entry entries[] = {DSTAR_DATAF, R33_DATAF};

    for (size_t i = 0; i < sizeof(entries) / sizeof(entries[0]); ++i) {
        static struct block b;
        char bits[49];
        struct outcome o;
        warm_up(entries[i], &b);
        for (int pattern = PATTERN_TONE; pattern <= PATTERN_ERRS; ++pattern) {
            pattern_bits(entries[i], pattern, bits, sizeof(bits));
            call(entries[i], bits, pattern_errors(pattern), b.st, &o);
            assert(o.status >= 0);
            assert((o.result.flags & MBE_PROCESS_FLAG_TONE) != 0u);
            assert((o.result.flags & (MBE_PROCESS_FLAG_ERASURE | MBE_PROCESS_FLAG_REPEAT)) == 0u);
        }
    }
}

int
main(void) {
    long cases = 0;
    check_tone_fixtures();
    for (int e = 0; e < ENTRY_COUNT; ++e) {
        /* Each byte of the buffer lies on each four-byte field of a state at
         * four consecutive offsets, so a step of four or less leaves out no
         * pairing of a bit and a field: the parameter decoders at every third
         * offset, the float frame paths, which run them after writes of their
         * own, at every fourth. The 16-bit variants convert the float frame,
         * and ProVoice runs P25's path with another pitch table: both are
         * sampled at every sixteenth. */
        const int decodes = (e == DSTAR_PARMS || e == R33_PARMS || e == P25_PARMS);
        const int floats = (e == DSTAR_DATAF || e == R33_DATAF || e == P25_DATAF);
        size_t step = 16u;
        if (decodes) {
            step = 3u;
        } else if (floats) {
            step = 4u;
        }
        cases += check_entry((enum entry)e, step);
    }
    printf("parameter bits inside the states' storage decode as the same bits apart: %ld cases\n", cases);
    return 0;
}
