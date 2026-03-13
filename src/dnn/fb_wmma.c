/**
 * fb_wmma.c — WMMA (Warp Matrix Multiply-Accumulate) Reference Implementation
 *
 * CPU reference for NVIDIA WMMA and AMD rocWMMA primitives (Section 7c).
 * On GPU these operate on warp/wavefront register tiles; here we use plain
 * 16×16 float arrays and sequential loops for correctness.
 *
 * Fragment layout: row-major, 16×16 = 256 elements per tile.
 * Precision naming: _f16/_bf16 use float storage (no hardware FP16 needed
 * on CPU); _f32 uses float; _f64 uses double.
 *
 * Counting: 8 operations × 4 precision variants = 32 ops total.
 *   NVIDIA WMMA: load, store, fill, mma (16 ops)
 *   AMD rocWMMA:  load, store, fill, mma (16 ops)
 */

#include "../include/fb_dnn.h"
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* Tile dimension (always 16×16 for reference) */
#define FB_WMMA_M 16
#define FB_WMMA_N 16
#define FB_WMMA_K 16
#define FB_WMMA_TILE (FB_WMMA_M * FB_WMMA_N)  /* 256 elements */

/* Fragment types — CPU reference uses plain arrays.
 * _f16 and _bf16 upcast to float since CPU has no native FP16 load.
 * _c variants use interleaved real+imag (float _Complex / double _Complex). */
typedef struct { float  data[FB_WMMA_TILE]; } fb_wmma_frag_f16_t;
typedef struct { float  data[FB_WMMA_TILE]; } fb_wmma_frag_bf16_t;
typedef struct { float  data[FB_WMMA_TILE]; } fb_wmma_frag_f32_t;
typedef struct { double data[FB_WMMA_TILE]; } fb_wmma_frag_f64_t;

/* ============================================================
 * Helpers: load/store with row-major stride
 * ============================================================ */

static void wmma_load_f32(float *dst, const float *src, int ldm) {
    for (int i = 0; i < FB_WMMA_M; i++)
        for (int j = 0; j < FB_WMMA_N; j++)
            dst[i * FB_WMMA_N + j] = src[i * ldm + j];
}
static void wmma_store_f32(float *dst, const float *src, int ldm) {
    for (int i = 0; i < FB_WMMA_M; i++)
        for (int j = 0; j < FB_WMMA_N; j++)
            dst[i * ldm + j] = src[i * FB_WMMA_N + j];
}
static void wmma_load_f64(double *dst, const double *src, int ldm) {
    for (int i = 0; i < FB_WMMA_M; i++)
        for (int j = 0; j < FB_WMMA_N; j++)
            dst[i * FB_WMMA_N + j] = src[i * ldm + j];
}
static void wmma_store_f64(double *dst, const double *src, int ldm) {
    for (int i = 0; i < FB_WMMA_M; i++)
        for (int j = 0; j < FB_WMMA_N; j++)
            dst[i * ldm + j] = src[i * FB_WMMA_N + j];
}

/* 16×16 matrix multiply-accumulate: D = A * B + C (all float) */
static void mma_f32(float * restrict d,
                    const float *a, const float *b, const float *c) {
    for (int i = 0; i < FB_WMMA_M; i++) {
        for (int j = 0; j < FB_WMMA_N; j++) {
            double acc = (double)c[i * FB_WMMA_N + j];
            for (int k = 0; k < FB_WMMA_K; k++)
                acc += (double)a[i * FB_WMMA_K + k] * (double)b[k * FB_WMMA_N + j];
            d[i * FB_WMMA_N + j] = (float)acc;
        }
    }
}

/* 16×16 matrix multiply-accumulate: D = A * B + C (all double) */
static void mma_f64(double * restrict d,
                    const double *a, const double *b, const double *c) {
    for (int i = 0; i < FB_WMMA_M; i++) {
        for (int j = 0; j < FB_WMMA_N; j++) {
            double acc = c[i * FB_WMMA_N + j];
            for (int k = 0; k < FB_WMMA_K; k++)
                acc += a[i * FB_WMMA_K + k] * b[k * FB_WMMA_N + j];
            d[i * FB_WMMA_N + j] = acc;
        }
    }
}

/* ============================================================
 * NVIDIA WMMA — fb_wmma_*
 * ============================================================ */

/* --- Load (matrix A or B or C from memory into fragment) --- */

FBR_EXPORT fb_status_t fb_wmma_load_f16(fb_wmma_frag_f16_t *frag,
                                         const float *ptr, int ldm) {
    if (!frag || !ptr || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_load_f32(frag->data, ptr, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_load_bf16(fb_wmma_frag_bf16_t *frag,
                                          const float *ptr, int ldm) {
    if (!frag || !ptr || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_load_f32(frag->data, ptr, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_load_f32(fb_wmma_frag_f32_t *frag,
                                          const float *ptr, int ldm) {
    if (!frag || !ptr || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_load_f32(frag->data, ptr, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_load_f64(fb_wmma_frag_f64_t *frag,
                                          const double *ptr, int ldm) {
    if (!frag || !ptr || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_load_f64(frag->data, ptr, ldm);
    return FB_STATUS_SUCCESS;
}

/* --- Store (fragment result D to memory) --- */

FBR_EXPORT fb_status_t fb_wmma_store_f16(float *ptr, int ldm,
                                          const fb_wmma_frag_f16_t *frag) {
    if (!ptr || !frag || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_store_f32(ptr, frag->data, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_store_bf16(float *ptr, int ldm,
                                           const fb_wmma_frag_bf16_t *frag) {
    if (!ptr || !frag || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_store_f32(ptr, frag->data, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_store_f32(float *ptr, int ldm,
                                           const fb_wmma_frag_f32_t *frag) {
    if (!ptr || !frag || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_store_f32(ptr, frag->data, ldm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_store_f64(double *ptr, int ldm,
                                           const fb_wmma_frag_f64_t *frag) {
    if (!ptr || !frag || ldm < FB_WMMA_N) return FB_STATUS_INVALID_ARG;
    wmma_store_f64(ptr, frag->data, ldm);
    return FB_STATUS_SUCCESS;
}

/* --- Fill fragment with a constant --- */

FBR_EXPORT fb_status_t fb_wmma_fill_f16(fb_wmma_frag_f16_t *frag, float value) {
    if (!frag) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < FB_WMMA_TILE; i++) frag->data[i] = value;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_fill_bf16(fb_wmma_frag_bf16_t *frag, float value) {
    if (!frag) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < FB_WMMA_TILE; i++) frag->data[i] = value;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_fill_f32(fb_wmma_frag_f32_t *frag, float value) {
    if (!frag) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < FB_WMMA_TILE; i++) frag->data[i] = value;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_fill_f64(fb_wmma_frag_f64_t *frag, double value) {
    if (!frag) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < FB_WMMA_TILE; i++) frag->data[i] = value;
    return FB_STATUS_SUCCESS;
}

/* --- MMA: D = A * B + C --- */

FBR_EXPORT fb_status_t fb_wmma_mma_sync_f16(fb_wmma_frag_f16_t *d,
                                              const fb_wmma_frag_f16_t *a,
                                              const fb_wmma_frag_f16_t *b,
                                              const fb_wmma_frag_f16_t *c) {
    if (!d || !a || !b || !c) return FB_STATUS_INVALID_ARG;
    mma_f32(d->data, a->data, b->data, c->data);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_mma_sync_bf16(fb_wmma_frag_bf16_t *d,
                                               const fb_wmma_frag_bf16_t *a,
                                               const fb_wmma_frag_bf16_t *b,
                                               const fb_wmma_frag_bf16_t *c) {
    if (!d || !a || !b || !c) return FB_STATUS_INVALID_ARG;
    mma_f32(d->data, a->data, b->data, c->data);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_mma_sync_f32(fb_wmma_frag_f32_t *d,
                                              const fb_wmma_frag_f32_t *a,
                                              const fb_wmma_frag_f32_t *b,
                                              const fb_wmma_frag_f32_t *c) {
    if (!d || !a || !b || !c) return FB_STATUS_INVALID_ARG;
    mma_f32(d->data, a->data, b->data, c->data);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_wmma_mma_sync_f64(fb_wmma_frag_f64_t *d,
                                              const fb_wmma_frag_f64_t *a,
                                              const fb_wmma_frag_f64_t *b,
                                              const fb_wmma_frag_f64_t *c) {
    if (!d || !a || !b || !c) return FB_STATUS_INVALID_ARG;
    mma_f64(d->data, a->data, b->data, c->data);
    return FB_STATUS_SUCCESS;
}

/* ============================================================
 * AMD rocWMMA — fb_rocwmma_*
 * Mirror the NVIDIA WMMA API with rocWMMA naming convention.
 * On GPU these use MFMA instructions; here they alias to the same loops.
 * ============================================================ */

/* --- Load --- */

FBR_EXPORT fb_status_t fb_rocwmma_load_f16(fb_wmma_frag_f16_t *frag,
                                            const float *ptr, int ldm) {
    return fb_wmma_load_f16(frag, ptr, ldm);
}

FBR_EXPORT fb_status_t fb_rocwmma_load_bf16(fb_wmma_frag_bf16_t *frag,
                                             const float *ptr, int ldm) {
    return fb_wmma_load_bf16(frag, ptr, ldm);
}

FBR_EXPORT fb_status_t fb_rocwmma_load_f32(fb_wmma_frag_f32_t *frag,
                                             const float *ptr, int ldm) {
    return fb_wmma_load_f32(frag, ptr, ldm);
}

FBR_EXPORT fb_status_t fb_rocwmma_load_f64(fb_wmma_frag_f64_t *frag,
                                             const double *ptr, int ldm) {
    return fb_wmma_load_f64(frag, ptr, ldm);
}

/* --- Store --- */

FBR_EXPORT fb_status_t fb_rocwmma_store_f16(float *ptr, int ldm,
                                             const fb_wmma_frag_f16_t *frag) {
    return fb_wmma_store_f16(ptr, ldm, frag);
}

FBR_EXPORT fb_status_t fb_rocwmma_store_bf16(float *ptr, int ldm,
                                              const fb_wmma_frag_bf16_t *frag) {
    return fb_wmma_store_bf16(ptr, ldm, frag);
}

FBR_EXPORT fb_status_t fb_rocwmma_store_f32(float *ptr, int ldm,
                                              const fb_wmma_frag_f32_t *frag) {
    return fb_wmma_store_f32(ptr, ldm, frag);
}

FBR_EXPORT fb_status_t fb_rocwmma_store_f64(double *ptr, int ldm,
                                              const fb_wmma_frag_f64_t *frag) {
    return fb_wmma_store_f64(ptr, ldm, frag);
}

/* --- Fill --- */

FBR_EXPORT fb_status_t fb_rocwmma_fill_f16(fb_wmma_frag_f16_t *frag, float value) {
    return fb_wmma_fill_f16(frag, value);
}

FBR_EXPORT fb_status_t fb_rocwmma_fill_bf16(fb_wmma_frag_bf16_t *frag, float value) {
    return fb_wmma_fill_bf16(frag, value);
}

FBR_EXPORT fb_status_t fb_rocwmma_fill_f32(fb_wmma_frag_f32_t *frag, float value) {
    return fb_wmma_fill_f32(frag, value);
}

FBR_EXPORT fb_status_t fb_rocwmma_fill_f64(fb_wmma_frag_f64_t *frag, double value) {
    return fb_wmma_fill_f64(frag, value);
}

/* --- MMA --- */

FBR_EXPORT fb_status_t fb_rocwmma_mma_sync_f16(fb_wmma_frag_f16_t *d,
                                                 const fb_wmma_frag_f16_t *a,
                                                 const fb_wmma_frag_f16_t *b,
                                                 const fb_wmma_frag_f16_t *c) {
    return fb_wmma_mma_sync_f16(d, a, b, c);
}

FBR_EXPORT fb_status_t fb_rocwmma_mma_sync_bf16(fb_wmma_frag_bf16_t *d,
                                                  const fb_wmma_frag_bf16_t *a,
                                                  const fb_wmma_frag_bf16_t *b,
                                                  const fb_wmma_frag_bf16_t *c) {
    return fb_wmma_mma_sync_bf16(d, a, b, c);
}

FBR_EXPORT fb_status_t fb_rocwmma_mma_sync_f32(fb_wmma_frag_f32_t *d,
                                                 const fb_wmma_frag_f32_t *a,
                                                 const fb_wmma_frag_f32_t *b,
                                                 const fb_wmma_frag_f32_t *c) {
    return fb_wmma_mma_sync_f32(d, a, b, c);
}

FBR_EXPORT fb_status_t fb_rocwmma_mma_sync_f64(fb_wmma_frag_f64_t *d,
                                                 const fb_wmma_frag_f64_t *a,
                                                 const fb_wmma_frag_f64_t *b,
                                                 const fb_wmma_frag_f64_t *c) {
    return fb_wmma_mma_sync_f64(d, a, b, c);
}
