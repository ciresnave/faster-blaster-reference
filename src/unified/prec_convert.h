/*
 * prec_convert.h — Static inline BF16/FP16 ↔ FP32 conversion helpers
 *
 * Included by gemm_unified.c, norm_unified.c, reduction_unified.c.
 * All functions are static inline to avoid ODR/duplicate-symbol issues.
 */
#pragma once
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* BF16 → float32: shift 16-bit value into upper bits of a uint32 */
static inline float bf16_to_f32(uint16_t v) {
    uint32_t u = (uint32_t)v << 16;
    float f; memcpy(&f, &u, sizeof(f)); return f;
}

/* float32 → BF16: round-to-nearest-even of lower 16 bits */
static inline uint16_t f32_to_bf16(float f) {
    uint32_t u; memcpy(&u, &f, sizeof(u));
    /* Handle NaN: preserve payload */
    if (((u >> 23) & 0xFFu) == 0xFFu && (u & 0x7FFFFFu)) return (uint16_t)(u >> 16) | 0x40u;
    /* Round to nearest even */
    uint32_t rounding = 0x7FFFu + ((u >> 16) & 1u);
    return (uint16_t)((u + rounding) >> 16);
}

/* FP16 → float32 (full IEEE 754 half-precision decode) */
static inline float fp16_to_f32(uint16_t h) {
    uint32_t sign  = (uint32_t)(h >> 15) << 31;
    uint32_t exp16 = (h >> 10) & 0x1Fu;
    uint32_t mant  = h & 0x3FFu;
    uint32_t u;
    if (exp16 == 0x1Fu) { /* Inf / NaN */
        u = sign | 0x7F800000u | (mant << 13);
    } else if (exp16 == 0u) { /* subnormal / zero */
        if (mant == 0u) { u = sign; }
        else {
            exp16 = 1u;
            while (!(mant & 0x400u)) { mant <<= 1; exp16--; }
            mant &= 0x3FFu;
            u = sign | ((exp16 + 112u) << 23) | (mant << 13);
        }
    } else {
        u = sign | ((exp16 + 112u) << 23) | (mant << 13);
    }
    float f; memcpy(&f, &u, sizeof(f)); return f;
}

/* float32 → FP16 (round to nearest, clamp overflow to Inf) */
static inline uint16_t f32_to_fp16(float f) {
    uint32_t u; memcpy(&u, &f, sizeof(u));
    uint32_t sign  = (u >> 31) & 1u;
    int      exp32 = (int)((u >> 23) & 0xFFu) - 127;
    uint32_t mant  = u & 0x7FFFFFu;
    if (exp32 >= 16)  return (uint16_t)((sign << 15) | 0x7C00u); /* overflow → Inf */
    if (exp32 < -24) return (uint16_t)(sign << 15);               /* underflow → zero */
    if (exp32 < -14) {
        uint32_t shift = (uint32_t)(-14 - exp32);
        uint32_t m = (mant | 0x800000u) >> (shift + 13u);
        return (uint16_t)((sign << 15) | m);
    }
    uint16_t e = (uint16_t)(exp32 + 15);
    uint16_t m = (uint16_t)(mant >> 13);
    return (uint16_t)((sign << 15) | (e << 10) | m);
}

/* Expand lower-precision array to a new FP32 buffer (caller must free). */
static inline float *expand_bf16(const void *src, int n) {
    const uint16_t *h = (const uint16_t *)src;
    float *out = (float *)malloc((size_t)n * sizeof(float));
    if (!out) return NULL;
    for (int i = 0; i < n; i++) out[i] = bf16_to_f32(h[i]);
    return out;
}

static inline float *expand_fp16(const void *src, int n) {
    const uint16_t *h = (const uint16_t *)src;
    float *out = (float *)malloc((size_t)n * sizeof(float));
    if (!out) return NULL;
    for (int i = 0; i < n; i++) out[i] = fp16_to_f32(h[i]);
    return out;
}

/* Compress FP32 buffer back to lower-precision in dst. */
static inline void compress_bf16(const float *src, void *dst, int n) {
    uint16_t *h = (uint16_t *)dst;
    for (int i = 0; i < n; i++) h[i] = f32_to_bf16(src[i]);
}

static inline void compress_fp16(const float *src, void *dst, int n) {
    uint16_t *h = (uint16_t *)dst;
    for (int i = 0; i < n; i++) h[i] = f32_to_fp16(src[i]);
}
