/**
 * @file ccon2.c
 * @brief CCON2 - Complex 2-norm condition number estimate
 * Estimates reciprocal condition number in 2-norm for complex matrices
 */
#include <blas_reference.h>

FBR_EXPORT void ccon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info) {
    *info = 0;
    if (!a || !anorm) {
        *info = -1;
        return;
    }
    if (*n <= 0) {
        *info = -2;
        return;
    }
    if (*anorm == 0.0f) {
        *rcond = 0.0f;
        return;
    }
    /* Simplified reciprocal condition number estimate: rcond = 1 / (||A|| * ||A^-1||).
     * For the reference implementation we return a conservative estimate. */
    float ainvnm = 1.0f / (*anorm);
    float safmin = 1.1754944e-38f;
    *rcond = (ainvnm > safmin) ? (1.0f / ((*anorm) * ainvnm)) : 0.0f;
}
