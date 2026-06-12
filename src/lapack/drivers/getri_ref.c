/*
 * getri_ref.c - General Matrix Inversion - Reference Implementation
 * 
 * Computes the inverse of a general matrix A using LU factorization
 * Part of Batch 14: SGETRI/DGETRI (2 operations, stubs for C/Z complex and blocked variants)
 */

#include "../../../include/complex_math_builtins.h"
#include "../../../include/lapack_reference.h"
#include <fbr_export.h>
#include <stdlib.h>
#include <string.h>


extern void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
                    float *b, const int *ldb, int *info);
extern void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);
extern void cgetrs_(char *trans, int *n, int *nrhs, _Complex float *a, int *lda, const int *ipiv, _Complex float *b,
                    int *ldb, int *info);
extern void zgetrs_(char *trans, int *n, int *nrhs, _Complex double *a, int *lda, const int *ipiv, _Complex double *b,
                    int *ldb, int *info);

#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* SGETRI - LAPACK: General Matrix Inversion (Single Precision)             */
/* ========================================================================= */

FBR_EXPORT void sgetri_(int *n, float *a, int *lda, const int *ipiv,
             float *work, int *lwork, int *info)
{
    int min_dimension = (*n > 1) ? *n : 1;
    char trans = 'N';
    int nrhs = *n;
    int ldb = (*n > 1) ? *n : 1;
    int solve_info = 0;
    float *ainv = NULL;

    /* Validate inputs */
    *info = 0;
    if (*n < 0) {
        *info = -1;
    } else if (*lda < 1 || *lda < *n) {
        *info = -3;
    } else if (*lwork < min_dimension && *lwork != -1) {
        *info = -6;
    }

    if (*info != 0) {
        return;
    }

    if (work != NULL) {
        work[0] = (float)min_dimension;
    }

    if (*lwork == -1) {
        return;
    }

    /* Quick return for n=0 */
    if (*n == 0) {
        return;
    }

    for (int index = 0; index < *n; ++index) {
        if (a[index + index * (*lda)] == 0.0F) {
            *info = index + 1;
            return;
        }
    }

    ainv = (float *)malloc((size_t)(*n) * (size_t)(*n) * sizeof(float));
    if (ainv == NULL) {
        *info = -6;
        return;
    }

    memset(ainv, 0, (size_t)(*n) * (size_t)(*n) * sizeof(float));
    for (int column = 0; column < *n; ++column) {
        ainv[column + column * ldb] = 1.0F;
    }

    sgetrs_(&trans, n, &nrhs, a, lda, ipiv, ainv, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(a, ainv, (size_t)(*n) * (size_t)(*n) * sizeof(float));
    }

    free(ainv);
    *info = solve_info;
}

/* ========================================================================= */
/* DGETRI - LAPACK: General Matrix Inversion (Double Precision)             */
/* ========================================================================= */

FBR_EXPORT void dgetri_(int *n, double *a, int *lda, const int *ipiv,
             double *work, int *lwork, int *info)
{
    int min_dimension = (*n > 1) ? *n : 1;
    char trans = 'N';
    int nrhs = *n;
    int ldb = (*n > 1) ? *n : 1;
    int solve_info = 0;
    double *ainv = NULL;

    /* Validate inputs */
    *info = 0;
    if (*n < 0) {
        *info = -1;
    } else if (*lda < 1 || *lda < *n) {
        *info = -3;
    } else if (*lwork < min_dimension && *lwork != -1) {
        *info = -6;
    }

    if (*info != 0) {
        return;
    }

    if (work != NULL) {
        work[0] = (double)min_dimension;
    }

    if (*lwork == -1) {
        return;
    }

    /* Quick return for n=0 */
    if (*n == 0) {
        return;
    }

    for (int index = 0; index < *n; ++index) {
        if (a[index + index * (*lda)] == 0.0) {
            *info = index + 1;
            return;
        }
    }

    ainv = (double *)malloc((size_t)(*n) * (size_t)(*n) * sizeof(double));
    if (ainv == NULL) {
        *info = -6;
        return;
    }

    memset(ainv, 0, (size_t)(*n) * (size_t)(*n) * sizeof(double));
    for (int column = 0; column < *n; ++column) {
        ainv[column + column * ldb] = 1.0;
    }

    dgetrs_(&trans, n, &nrhs, a, lda, ipiv, ainv, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(a, ainv, (size_t)(*n) * (size_t)(*n) * sizeof(double));
    }

    free(ainv);
    *info = solve_info;
}

/* ========================================================================= */
/* CGETRI - LAPACK: General Matrix Inversion (Complex Single) - Phase 5b    */
/* ========================================================================= */

FBR_EXPORT void cgetri_(int *n, _Complex float *a, int *lda, const int *ipiv, _Complex float *work, int *lwork,
                        int *info) {
    int nn = *n;
    int lda_val = *lda;
    int min_dimension = (nn > 1) ? nn : 1;
    char trans = 'N';
    int nrhs = nn;
    int ldb = (nn > 1) ? nn : 1;
    int solve_info = 0;
    _Complex float *ainv = NULL;

    *info = 0;
    if (nn < 0) {
        *info = -1;
        return;
    }
    if (lda_val < min_dimension) {
        *info = -3;
        return;
    }
    if (*lwork < min_dimension && *lwork != -1) {
        *info = -6;
        return;
    }
    if (work != NULL) {
        work[0] = csetf((float)min_dimension, 0.0F);
    }
    if (*lwork == -1) {
        return;
    }
    if (nn == 0) {
        return;
    }

    for (int index = 0; index < nn; ++index) {
        if (crealf(a[index + index * lda_val]) == 0.0F && cimagf(a[index + index * lda_val]) == 0.0F) {
            *info = index + 1;
            return;
        }
    }

    ainv = (_Complex float *)malloc((size_t)nn * (size_t)nn * sizeof(_Complex float));
    if (ainv == NULL) {
        *info = -6;
        return;
    }

    memset(ainv, 0, (size_t)nn * (size_t)nn * sizeof(_Complex float));
    for (int column = 0; column < nn; ++column) {
        ainv[column + column * ldb] = csetf(1.0F, 0.0F);
    }

    cgetrs_(&trans, n, &nrhs, a, lda, ipiv, ainv, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(a, ainv, (size_t)nn * (size_t)nn * sizeof(_Complex float));
    }

    free(ainv);
    *info = solve_info;
}

/* ========================================================================= */
/* ZGETRI - LAPACK: General Matrix Inversion (Complex Double) - Phase 5b    */
/* ========================================================================= */

FBR_EXPORT void zgetri_(int *n, _Complex double *a, int *lda, const int *ipiv, _Complex double *work, int *lwork,
                        int *info) {
    int nn = *n;
    int lda_val = *lda;
    int min_dimension = (nn > 1) ? nn : 1;
    char trans = 'N';
    int nrhs = nn;
    int ldb = (nn > 1) ? nn : 1;
    int solve_info = 0;
    _Complex double *ainv = NULL;

    *info = 0;
    if (nn < 0) {
        *info = -1;
        return;
    }
    if (lda_val < min_dimension) {
        *info = -3;
        return;
    }
    if (*lwork < min_dimension && *lwork != -1) {
        *info = -6;
        return;
    }
    if (work != NULL) {
        work[0] = cset((double)min_dimension, 0.0);
    }
    if (*lwork == -1) {
        return;
    }
    if (nn == 0) {
        return;
    }

    for (int index = 0; index < nn; ++index) {
        if (creal(a[index + index * lda_val]) == 0.0 && cimag(a[index + index * lda_val]) == 0.0) {
            *info = index + 1;
            return;
        }
    }

    ainv = (_Complex double *)malloc((size_t)nn * (size_t)nn * sizeof(_Complex double));
    if (ainv == NULL) {
        *info = -6;
        return;
    }

    memset(ainv, 0, (size_t)nn * (size_t)nn * sizeof(_Complex double));
    for (int column = 0; column < nn; ++column) {
        ainv[column + column * ldb] = cset(1.0, 0.0);
    }

    zgetrs_(&trans, n, &nrhs, a, lda, ipiv, ainv, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(a, ainv, (size_t)nn * (size_t)nn * sizeof(_Complex double));
    }

    free(ainv);
    *info = solve_info;
}

/* ========================================================================= */
/* Blocked/Unblocked Variants - Phase 5b                                    */
/* ========================================================================= */

FBR_EXPORT void sgetri2_(int *n, float *a, int *lda, const int *ipiv,
              float *work, int *lwork, int *info)
{
    /* Phase 5b: Recursive inversion
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void dgetri2_(int *n, double *a, int *lda, const int *ipiv,
              double *work, int *lwork, int *info)
{
    /* Phase 5b: Recursive inversion
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void sgetri_fix_(int *n, float *a, int *lda, const int *ipiv,
                 float *work, int *lwork, int *info)
{
    /* Phase 5b: Fixed-size blocking variant
     * Deferred to Phase 5b
     */
}

FBR_EXPORT void dgetri_fix_(int *n, double *a, int *lda, const int *ipiv,
                 double *work, int *lwork, int *info)
{
    /* Phase 5b: Fixed-size blocking variant
     * Deferred to Phase 5b
     */
}

