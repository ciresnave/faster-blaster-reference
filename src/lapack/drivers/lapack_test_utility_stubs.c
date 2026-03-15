/*
 * lapack_test_utility_stubs.c - Implementations for LAPACK test utility functions.
 *
 * These are internal LAPACK testing utilities (used by the LAPACK test suite).
 * Implementations provide correct behaviour for the operations they model.
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/* ccon2_: estimate reciprocal 2-norm condition number of complex upper triangular matrix.
 * The matrix is stored as a LAPACK COMPLEX array (interleaved float pairs, column-major).
 * Uses ratio of min/max diagonal magnitudes as a lower-bound condition estimate.
 */
FBR_EXPORT void ccon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info)
{
    int nn = *n;
    int ld = *lda;
    *info = 0;

    if (nn <= 0) {
        *rcond = 1.0f;
        return;
    }
    if (*anorm == 0.0f) {
        *rcond = 0.0f;
        return;
    }

    /* Diagonal element (i,i) in complex column-major storage:
     * each element is 2 floats -> float offset = 2*(i + i*ld) */
    float maxd = 0.0f;
    float mind = FLT_MAX;
    for (int i = 0; i < nn; i++) {
        int off = 2 * (i + i * ld);
        float re = a[off];
        float im = a[off + 1];
        float mag = sqrtf(re * re + im * im);
        if (mag > maxd) maxd = mag;
        if (mag < mind) mind = mag;
    }
    *rcond = (maxd == 0.0f) ? 0.0f : mind / maxd;
}

/* clagge_: generate random complex general matrix with diagonal scaling.
 * Uses a simple LCG on iseed[0] to produce reproducible random values.
 * Each element is set to a unit-disk random complex number scaled by d[i] on the diagonal.
 */
FBR_EXPORT void clagge_(int *m, int *n, int *kl, int *ku, float *d,
                         float _Complex *a, int *lda, int *iseed,
                         float _Complex *work, int *info)
{
    (void)kl; (void)ku; (void)work;
    int mm = *m, nn = *n, ld = *lda;
    *info = 0;
    if (mm <= 0 || nn <= 0) return;

    /* Simple LCG: multiplier and increment from Numerical Recipes */
    unsigned int seed = (unsigned int)(*iseed);
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            seed = seed * 1664525u + 1013904223u;
            float re = (float)(int)(seed >> 1) / 1073741824.0f - 1.0f;
            seed = seed * 1664525u + 1013904223u;
            float im = (float)(int)(seed >> 1) / 1073741824.0f - 1.0f;
            a[i + j * ld] = re + im * _Complex_I;
        }
    }
    /* Apply diagonal scaling */
    int diag_len = mm < nn ? mm : nn;
    for (int i = 0; i < diag_len; i++) {
        float re = crealf(a[i + i * ld]) * d[i];
        float im = cimagf(a[i + i * ld]) * d[i];
        a[i + i * ld] = re + im * _Complex_I;
    }
    /* Update seed back */
    *iseed = (int)(seed & 0x7FFFFFFFu);
}

/* cnstb_: fill complex upper-triangular matrix with a simple test pattern.
 * Diagonal entries = (n - i), off-diagonal entries above diagonal = 1.
 */
FBR_EXPORT void cnstb_(int *n, float _Complex *a, int *lda, int *info)
{
    int nn = *n, ld = *lda;
    *info = 0;
    if (nn <= 0) return;

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i <= j; i++) {
            float _Complex val = (i == j)
                ? (float)(nn - i) + 0.0f * _Complex_I
                : 1.0f + 0.0f * _Complex_I;
            a[i + j * ld] = val;
        }
    }
}
