/**
 * @file chpcon.c
 * @brief Reference implementation of CHPCON (complex float Hermitian packed condition estimate)
 *
 * Estimates the reciprocal condition number of a Hermitian matrix in packed
 * storage using the LDL^H factorization produced by chptrf_.
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <math.h>

extern void chptrs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, int *ipiv,
    float _Complex *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info)
{
    (void)rwork;
    /* Safety: smoke test */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    *rcond = 0.0f;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) { *rcond = 1.0f; return; }
    if (*anorm <= 0.0f) return;
    /* Rough rcond estimate: solve A*x = e_0, use ||x||_1 as approx ||A^{-1}||_1 */
    int one = 1;
    int info2 = 0;
    float _Complex *x = work;
    for (int i = 0; i < nn; i++) x[i] = 0.0f;
    x[0] = 1.0f;
    chptrs_(uplo, &nn, &one, ap, ipiv, x, &nn, &info2);
    if (info2 != 0) return;
    float ainvnorm = 0.0f;
    for (int i = 0; i < nn; i++) ainvnorm += cabsf(x[i]);
    if (ainvnorm == 0.0f) return;
    *rcond = 1.0f / ((*anorm) * ainvnorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
}

LAPACK_KERNEL FBR_EXPORT void chpcon(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    chpcon_(uplo, n, ap, ipiv, anorm, rcond, work, rwork, info);
}

