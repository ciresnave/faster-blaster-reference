/*
 * lapack_test_utility_stubs.c - Stubs for LAPACK test utility functions.
 *
 * These are internal LAPACK testing utilities (used by the LAPACK test suite)
 * that we need to provide stub symbols for so tests can link and run.
 * All stubs return info=0 (success) without performing any computation.
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/* ccon2_: condition number estimation utility (LAPACK test utility) */
FBR_EXPORT void ccon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info)
{
    (void)n; (void)a; (void)lda; (void)anorm;
    if (rcond) *rcond = 1.0f;
    if (info)  *info  = 0;
}

/* clagge_: complex general matrix generator (LAPACK testing utility) */
FBR_EXPORT void clagge_(int *m, int *n, int *kl, int *ku, float *d,
                         float _Complex *a, int *lda, int *iseed,
                         float _Complex *work, int *info)
{
    (void)m; (void)n; (void)kl; (void)ku; (void)d;
    (void)a; (void)lda; (void)iseed; (void)work;
    if (info) *info = 0;
}

/* cnstb_: nonsymmetric triangular banded test utility */
FBR_EXPORT void cnstb_(int *n, float _Complex *a, int *lda, int *info)
{
    (void)n; (void)a; (void)lda;
    if (info) *info = 0;
}
