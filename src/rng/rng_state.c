/*
 * rng_state.c — RNG state management (Philox4x32-10, MT19937, PCG64)
 */
#include "fb_rng.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>


/* =========================================================================
 * Internal RNG state structure
 * ========================================================================= */
typedef struct {
    fb_rng_type_t type;
    /* Philox4x32-10 state */
    struct {
        uint32_t ctr[4];
        uint32_t key[2];
    } philox;
    /* MT19937 state */
    struct {
        uint32_t mt[624];
        int index;
    } mt;
    /* PCG64 state */
    struct {
        uint64_t state;
        uint64_t inc;
    } pcg;
    /* Gaussian spare (Box-Muller) */
    double gauss_spare;
    int gauss_spare_valid;
} fb_rng_impl_t;

/* Convert opaque handle */
#define IMPL(s) ((fb_rng_impl_t *)(s))

double *fb_rng_internal_gauss_spare_ptr(fb_rng_state_t *state) {
    return &IMPL(state)->gauss_spare;
}

int *fb_rng_internal_gauss_spare_valid_ptr(fb_rng_state_t *state) {
    return &IMPL(state)->gauss_spare_valid;
}

/* =========================================================================
 * Philox4x32-10 helpers
 * ========================================================================= */
static inline uint32_t philox_mulhilo32(uint32_t a, uint32_t b, uint32_t *hi) {
    uint64_t r = (uint64_t)a * b;
    *hi = (uint32_t)(r >> 32);
    return (uint32_t)r;
}

static void philox4x32_round(uint32_t ctr[4], const uint32_t key[2]) {
    static const uint32_t M0 = 0xD2511F53u;
    static const uint32_t M1 = 0xCD9E8D57u;
    uint32_t hi0, hi1;
    uint32_t lo0 = philox_mulhilo32(M0, ctr[0], &hi0);
    uint32_t lo1 = philox_mulhilo32(M1, ctr[2], &hi1);
    uint32_t out[4];
    out[0] = hi1 ^ ctr[1] ^ key[0];
    out[1] = lo1;
    out[2] = hi0 ^ ctr[3] ^ key[1];
    out[3] = lo0;
    memcpy(ctr, out, 4 * sizeof(uint32_t));
}

static void philox4x32_bump_key(uint32_t key[2]) {
    key[0] += 0x9E3779B9u;
    key[1] += 0xBB67AE85u;
}

/* Generate next 4 uint32 from Philox state (internal, takes impl pointer) */
static void philox_next4_impl(fb_rng_impl_t *s, uint32_t out[4]) {
    uint32_t key[2] = {s->philox.key[0], s->philox.key[1]};
    memcpy(out, s->philox.ctr, 4 * sizeof(uint32_t));
    for (int round = 0; round < 10; ++round) {
        philox4x32_round(out, key);
        if (round < 9)
            philox4x32_bump_key(key);
    }
    /* Increment counter (128-bit) */
    if (++s->philox.ctr[0] == 0)
        if (++s->philox.ctr[1] == 0)
            if (++s->philox.ctr[2] == 0)
                ++s->philox.ctr[3];
}

/* Public API: generate next 4 uint32 from a Philox state */
FBR_EXPORT void fb_rng_philox_next4(fb_rng_state_t *state, uint32_t out[4]) {
    philox_next4_impl(IMPL(state), out);
}

/* =========================================================================
 * MT19937 helpers
 * ========================================================================= */
static void mt_init(fb_rng_impl_t *s, uint32_t seed) {
    s->mt.mt[0] = seed;
    for (int i = 1; i < 624; ++i)
        s->mt.mt[i] = 1812433253u * (s->mt.mt[i - 1] ^ (s->mt.mt[i - 1] >> 30)) + (uint32_t)i;
    s->mt.index = 624;
}

static void mt_generate(fb_rng_impl_t *s) {
    static const uint32_t mag01[2] = {0x0u, 0x9908B0DFu};
    for (int i = 0; i < 624; ++i) {
        uint32_t y = (s->mt.mt[i] & 0x80000000u) | (s->mt.mt[(i + 1) % 624] & 0x7FFFFFFFu);
        s->mt.mt[i] = s->mt.mt[(i + 397) % 624] ^ (y >> 1) ^ mag01[y & 1u];
    }
    s->mt.index = 0;
}

static uint32_t mt_next(fb_rng_impl_t *s) {
    if (s->mt.index >= 624)
        mt_generate(s);
    uint32_t y = s->mt.mt[s->mt.index++];
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9D2C5680u;
    y ^= (y << 15) & 0xEFC60000u;
    y ^= (y >> 18);
    return y;
}

/* =========================================================================
 * PCG64 helpers
 * ========================================================================= */
static uint32_t pcg_next(fb_rng_impl_t *s) {
    uint64_t old = s->pcg.state;
    s->pcg.state = old * 6364136223846793005ULL + s->pcg.inc;
    uint32_t xorshifted = (uint32_t)(((old >> 18u) ^ old) >> 27u);
    uint32_t rot = (uint32_t)(old >> 59u);
    return (xorshifted >> rot) | (xorshifted << ((-(int32_t)rot) & 31));
}

/* =========================================================================
 * Internal generic next_u32 dispatcher
 * ========================================================================= */
uint32_t fb_rng_next_u32(fb_rng_state_t *state) {
    fb_rng_impl_t *s = IMPL(state);
    switch (s->type) {
    case FB_RNG_PHILOX4X32_10: {
        uint32_t buf[4];
        philox_next4_impl(s, buf);
        return buf[0]; /* Use first word; caller should batch if needed */
    }
    case FB_RNG_MT19937:
        return mt_next(s);
    case FB_RNG_PCG64:
        return pcg_next(s);
    }
    return 0;
}

/* 52-bit mantissa population for double U[0,1) */
FBR_EXPORT double fb_rng_next_double(fb_rng_state_t *state) {
    uint64_t hi = fb_rng_next_u32(state);
    uint64_t lo = fb_rng_next_u32(state);
    uint64_t bits = (hi << 20) | (lo >> 12);
    /* IEEE 754 trick: set exponent to 1.0, subtract 1.0 */
    union {
        uint64_t u;
        double d;
    } u;
    u.u = 0x3FF0000000000000ULL | bits;
    return u.d - 1.0;
}

FBR_EXPORT float fb_rng_next_float(fb_rng_state_t *state) {
    uint32_t bits = fb_rng_next_u32(state) >> 9;
    union {
        uint32_t u;
        float f;
    } u;
    u.u = 0x3F800000u | bits;
    return u.f - 1.0f;
}

/* =========================================================================
 * Public API
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_rng_create_philox(fb_rng_state_t **out, uint64_t seed) {
    fb_rng_impl_t *s = (fb_rng_impl_t *)calloc(1, sizeof *s);
    if (!s)
        return FB_STATUS_ALLOC_FAILED;
    s->type = FB_RNG_PHILOX4X32_10;
    s->philox.key[0] = (uint32_t)(seed & 0xFFFFFFFFu);
    s->philox.key[1] = (uint32_t)((seed >> 32) & 0xFFFFFFFFu);
    *out = (fb_rng_state_t *)s;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_rng_create_mt19937(fb_rng_state_t **out, uint64_t seed) {
    fb_rng_impl_t *s = (fb_rng_impl_t *)calloc(1, sizeof *s);
    if (!s)
        return FB_STATUS_ALLOC_FAILED;
    s->type = FB_RNG_MT19937;
    mt_init(s, (uint32_t)(seed & 0xFFFFFFFFu));
    *out = (fb_rng_state_t *)s;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_rng_create_pcg(fb_rng_state_t **out, uint64_t seed) {
    fb_rng_impl_t *s = (fb_rng_impl_t *)calloc(1, sizeof *s);
    if (!s)
        return FB_STATUS_ALLOC_FAILED;
    s->type = FB_RNG_PCG64;
    s->pcg.state = 0;
    s->pcg.inc = (seed << 1) | 1u; /* inc must be odd */
    pcg_next(s);                   /* advance once to mix seed */
    s->pcg.state += seed;
    pcg_next(s);
    *out = (fb_rng_state_t *)s;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_rng_create(fb_rng_state_t **out, fb_rng_type_t type, uint64_t seed) {
    switch (type) {
    case FB_RNG_PHILOX4X32_10:
        return fb_rng_create_philox(out, seed);
    case FB_RNG_MT19937:
        return fb_rng_create_mt19937(out, seed);
    case FB_RNG_PCG64:
        return fb_rng_create_pcg(out, seed);
    }
    return FB_STATUS_NOT_SUPPORTED;
}

FBR_EXPORT fb_status_t fb_rng_set_seed(fb_rng_state_t *state, uint64_t seed) {
    fb_rng_impl_t *s = IMPL(state);
    switch (s->type) {
    case FB_RNG_PHILOX4X32_10:
        memset(s->philox.ctr, 0, sizeof s->philox.ctr);
        s->philox.key[0] = (uint32_t)(seed & 0xFFFFFFFFu);
        s->philox.key[1] = (uint32_t)((seed >> 32) & 0xFFFFFFFFu);
        break;
    case FB_RNG_MT19937:
        mt_init(s, (uint32_t)(seed & 0xFFFFFFFFu));
        break;
    case FB_RNG_PCG64:
        s->pcg.state = 0;
        s->pcg.inc = (seed << 1) | 1u;
        pcg_next(s);
        s->pcg.state += seed;
        pcg_next(s);
        break;
    }
    s->gauss_spare_valid = 0;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_rng_skip_ahead(fb_rng_state_t *state, uint64_t count) {
    /* For Philox, advance counter directly (exact) */
    fb_rng_impl_t *s = IMPL(state);
    if (s->type == FB_RNG_PHILOX4X32_10) {
        /* Each call to philox_next4 increments counter by 1 */
        uint64_t old = (uint64_t)s->philox.ctr[0] | ((uint64_t)s->philox.ctr[1] << 32);
        old += count;
        s->philox.ctr[0] = (uint32_t)(old & 0xFFFFFFFFu);
        s->philox.ctr[1] = (uint32_t)(old >> 32);
        /* Upper 64 bits unchanged for simplicity */
        return FB_STATUS_SUCCESS;
    }
    /* For other types: draw and discard */
    for (uint64_t i = 0; i < count; ++i)
        fb_rng_next_u32(state);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT size_t fb_rng_get_state_size(fb_rng_type_t type) {
    (void)type;
    return sizeof(fb_rng_impl_t);
}

FBR_EXPORT void fb_rng_destroy(fb_rng_state_t *state) {
    free(state);
}
