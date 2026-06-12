/*
 * gesv_ref.c - General Linear System Solve - Reference Implementation
 * 
 * Solves general linear system A*X = B using LU factorization with partial pivoting
 * Part of Batch 13: SGESV/DGESV (2 operations, stubs for C/Z variants + expert variants)
 */

#include "../../../include/fbr_export.h"
#include "../../../include/lapack_reference.h"
#include <stdlib.h>
#include <string.h>


#define SAFE_MIN 1e-15f
#define SAFE_MIN_DOUBLE 1e-308

/* ========================================================================= */
/* SGESV - LAPACK: General Linear System Solve (Single Precision)           */
/* ========================================================================= */

FBR_EXPORT void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv,
            float *b, int *ldb, int *info)
{
    int i, j, k;
    float amax, temp;
    int kpiv;
    
    /* Validate inputs */
    *info = 0;
    if (*n < 0) {
        *info = -1;
    } else if (*nrhs < 0) {
        *info = -2;
    } else if (*lda < 1 || *lda < *n) {
        *info = -4;
    } else if (*ldb < 1 || *ldb < *n) {
        *info = -7;
    }
    
    if (*info != 0) {
        return;
    }
    
    /* Quick return for n=0 or nrhs=0 */
    if (*n == 0 || *nrhs == 0) {
        return;
    }
    
    /* LU factorization with partial pivoting */
    for (k = 0; k < *n; k++) {
        /* Find pivot element - max |a[i, k]| for i >= k */
        amax = fabsf(a[k + k * (*lda)]);
        kpiv = k;
        
        for (i = k + 1; i < *n; i++) {
            temp = fabsf(a[i + k * (*lda)]);
            if (temp > amax) {
                amax = temp;
                kpiv = i;
            }
        }
        
        /* Store pivot index (1-based for Fortran compatibility) */
        ipiv[k] = kpiv + 1;
        
        /* Check for singularity */
        if (fabsf(a[kpiv + k * (*lda)]) <= SAFE_MIN) {
            *info = k + 1;
            return;
        }
        
        /* Swap rows k and kpiv if needed */
        if (kpiv != k) {
            for (j = 0; j < *n; j++) {
                temp = a[k + j * (*lda)];
                a[k + j * (*lda)] = a[kpiv + j * (*lda)];
                a[kpiv + j * (*lda)] = temp;
            }
            /* Also swap in RHS */
            for (j = 0; j < *nrhs; j++) {
                temp = b[k + j * (*ldb)];
                b[k + j * (*ldb)] = b[kpiv + j * (*ldb)];
                b[kpiv + j * (*ldb)] = temp;
            }
        }
        
        /* Scale column k by pivot */
        float pivot = a[k + k * (*lda)];
        for (i = k + 1; i < *n; i++) {
            a[i + k * (*lda)] /= pivot;
        }
        
        /* Eliminate column k in rows k+1 to n-1 */
        for (j = k + 1; j < *n; j++) {
            float akj = a[k + j * (*lda)];
            if (fabsf(akj) > SAFE_MIN) {
                for (i = k + 1; i < *n; i++) {
                    a[i + j * (*lda)] -= a[i + k * (*lda)] * akj;
                }
            }
        }
    }
    
    /* Solve L*U*X = B using forward/backward substitution */
    
    /* Forward substitution: L*Y = B */
    for (j = 0; j < *nrhs; j++) {
        for (i = 0; i < *n; i++) {
            float sum = b[i + j * (*ldb)];
            for (k = 0; k < i; k++) {
                sum -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            }
            b[i + j * (*ldb)] = sum;
        }
    }
    
    /* Backward substitution: U*X = Y */
    for (j = 0; j < *nrhs; j++) {
        for (i = *n - 1; i >= 0; i--) {
            float sum = b[i + j * (*ldb)];
            for (k = i + 1; k < *n; k++) {
                sum -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            }
            
            float aii = a[i + i * (*lda)];
            if (fabsf(aii) <= SAFE_MIN) {
                *info = i + 1;
                return;
            }
            
            b[i + j * (*ldb)] = sum / aii;
        }
    }
    
    *info = 0;
}

/* ========================================================================= */
/* DGESV - LAPACK: General Linear System Solve (Double Precision)           */
/* ========================================================================= */

FBR_EXPORT void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv,
            double *b, int *ldb, int *info)
{
    int i, j, k;
    double amax, temp;
    int kpiv;
    
    /* Validate inputs */
    *info = 0;
    if (*n < 0) {
        *info = -1;
    } else if (*nrhs < 0) {
        *info = -2;
    } else if (*lda < 1 || *lda < *n) {
        *info = -4;
    } else if (*ldb < 1 || *ldb < *n) {
        *info = -7;
    }
    
    if (*info != 0) {
        return;
    }
    
    /* Quick return for n=0 or nrhs=0 */
    if (*n == 0 || *nrhs == 0) {
        return;
    }
    
    /* LU factorization with partial pivoting */
    for (k = 0; k < *n; k++) {
        /* Find pivot element - max |a[i, k]| for i >= k */
        amax = fabs(a[k + k * (*lda)]);
        kpiv = k;
        
        for (i = k + 1; i < *n; i++) {
            temp = fabs(a[i + k * (*lda)]);
            if (temp > amax) {
                amax = temp;
                kpiv = i;
            }
        }
        
        /* Store pivot index (1-based for Fortran compatibility) */
        ipiv[k] = kpiv + 1;
        
        /* Check for singularity */
        if (fabs(a[kpiv + k * (*lda)]) <= SAFE_MIN_DOUBLE) {
            *info = k + 1;
            return;
        }
        
        /* Swap rows k and kpiv if needed */
        if (kpiv != k) {
            for (j = 0; j < *n; j++) {
                temp = a[k + j * (*lda)];
                a[k + j * (*lda)] = a[kpiv + j * (*lda)];
                a[kpiv + j * (*lda)] = temp;
            }
            /* Also swap in RHS */
            for (j = 0; j < *nrhs; j++) {
                temp = b[k + j * (*ldb)];
                b[k + j * (*ldb)] = b[kpiv + j * (*ldb)];
                b[kpiv + j * (*ldb)] = temp;
            }
        }
        
        /* Scale column k by pivot */
        double pivot = a[k + k * (*lda)];
        for (i = k + 1; i < *n; i++) {
            a[i + k * (*lda)] /= pivot;
        }
        
        /* Eliminate column k in rows k+1 to n-1 */
        for (j = k + 1; j < *n; j++) {
            double akj = a[k + j * (*lda)];
            if (fabs(akj) > SAFE_MIN_DOUBLE) {
                for (i = k + 1; i < *n; i++) {
                    a[i + j * (*lda)] -= a[i + k * (*lda)] * akj;
                }
            }
        }
    }
    
    /* Solve L*U*X = B using forward/backward substitution */
    
    /* Forward substitution: L*Y = B */
    for (j = 0; j < *nrhs; j++) {
        for (i = 0; i < *n; i++) {
            double sum = b[i + j * (*ldb)];
            for (k = 0; k < i; k++) {
                sum -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            }
            b[i + j * (*ldb)] = sum;
        }
    }
    
    /* Backward substitution: U*X = Y */
    for (j = 0; j < *nrhs; j++) {
        for (i = *n - 1; i >= 0; i--) {
            double sum = b[i + j * (*ldb)];
            for (k = i + 1; k < *n; k++) {
                sum -= a[i + k * (*lda)] * b[k + j * (*ldb)];
            }
            
            double aii = a[i + i * (*lda)];
            if (fabs(aii) <= SAFE_MIN_DOUBLE) {
                *info = i + 1;
                return;
            }
            
            b[i + j * (*ldb)] = sum / aii;
        }
    }
    
    *info = 0;
}

/* ========================================================================= */
/* CGESV - LAPACK: General Linear System Solve (Complex Single)             */
/* ========================================================================= */

/* Forward declarations — cgetrf_/cgetrs_ are exported from computational/ */
extern void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);
extern void cgetrs_(const char *trans, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);

FBR_EXPORT void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv,
            float _Complex *b, int *ldb, int *info) {
    int min_leading_dimension;

    *info = 0;
    if (*n < 0)    { *info = -1; return; }
    if (*nrhs < 0) { *info = -2; return; }
    min_leading_dimension = (*n > 1) ? *n : 1;
    if (*lda < min_leading_dimension) {
        *info = -4;
        return;
    }
    if (*ldb < min_leading_dimension) {
        *info = -7;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    cgetrf_(n, n, a, lda, ipiv, info);
    if (*info != 0) {
        return;
    }

    const char trans = 'N';
    cgetrs_(&trans, n, nrhs, a, lda, ipiv, b, ldb, info);
}

/* ========================================================================= */
/* ZGESV - LAPACK: General Linear System Solve (Complex Double)             */
/* ========================================================================= */

/* Forward declarations — zgetrf_/zgetrs_ are exported from computational/ */
extern void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);
extern void zgetrs_(const char *trans, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);

FBR_EXPORT void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv,
            double _Complex *b, int *ldb, int *info) {
    int min_leading_dimension;

    *info = 0;
    if (*n < 0)    { *info = -1; return; }
    if (*nrhs < 0) { *info = -2; return; }
    min_leading_dimension = (*n > 1) ? *n : 1;
    if (*lda < min_leading_dimension) {
        *info = -4;
        return;
    }
    if (*ldb < min_leading_dimension) {
        *info = -7;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    zgetrf_(n, n, a, lda, ipiv, info);
    if (*info != 0) {
        return;
    }

    const char trans = 'N';
    zgetrs_(&trans, n, nrhs, a, lda, ipiv, b, ldb, info);
}

typedef struct {
    float r;
    float i;
} fb_f2c_complex;

typedef struct {
    double r;
    double i;
} fb_f2c_doublecomplex;

extern void sgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                     int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
                     float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
                     int *nparams, float *params, float *work, int *iwork, int *info);
extern void dgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                     int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx,
                     double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
                     double *err_bnds_comp, int *nparams, double *params, double *work, int *iwork, int *info);
extern void cgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, fb_f2c_complex *a, int *lda,
                     fb_f2c_complex *af, int *ldaf, int *ipiv, char *equed, float *r, float *c, fb_f2c_complex *b,
                     int *ldb, fb_f2c_complex *x, int *ldx, float *rcond, float *rpvgrw, float *berr, int *n_err_bnds,
                     float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, fb_f2c_complex *work,
                     float *rwork, int *info);
extern void zgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, fb_f2c_doublecomplex *a, int *lda,
                     fb_f2c_doublecomplex *af, int *ldaf, int *ipiv, char *equed, double *r, double *c,
                     fb_f2c_doublecomplex *b, int *ldb, fb_f2c_doublecomplex *x, int *ldx, double *rcond,
                     double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp,
                     int *nparams, double *params, fb_f2c_doublecomplex *work, double *rwork, int *info);

/* ========================================================================= */
/* SGESVX - LAPACK: General Expert Solve - Phase 5b                         */

/* Adapt GESVX onto the fuller GESVXX implementation to keep a single expert
   solve path in the reference backend. */
FBR_EXPORT void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af,
                        int *ldaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx,
                        float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    int bound_count = (nrhs != NULL && *nrhs > 0) ? *nrhs : 1;
    int n_err_bnds = 1;
    int nparams = 0;
    float params_dummy = 0.0f;
    float rpvgrw = 0.0f;
    float *norm_bounds = ferr;
    float *comp_bounds = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (n != NULL && nrhs != NULL && (*n == 0 || *nrhs == 0)) {
        if (equed != NULL) {
            *equed = 'N';
        }
        if (rcond != NULL) {
            *rcond = 1.0f;
        }
        return;
    }

    comp_bounds = (float *)calloc((size_t)bound_count, sizeof(*comp_bounds));
    if (norm_bounds == NULL) {
        norm_bounds = (float *)calloc((size_t)bound_count, sizeof(*norm_bounds));
    }
    if (comp_bounds == NULL || norm_bounds == NULL) {
        free(comp_bounds);
        if (norm_bounds != ferr) {
            free(norm_bounds);
        }
        *info = -1001;
        return;
    }

    sgesvxx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, &rpvgrw, berr,
             &n_err_bnds, norm_bounds, comp_bounds, &nparams, &params_dummy, work, iwork, info);

    if (ferr != NULL && norm_bounds != ferr) {
        memcpy(ferr, norm_bounds, sizeof(*ferr) * (size_t)bound_count);
    }

    free(comp_bounds);
    if (norm_bounds != ferr) {
        free(norm_bounds);
    }
}

/* ========================================================================= */
/* DGESVX - LAPACK: General Expert Solve - Phase 5b                         */

FBR_EXPORT void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af,
                        int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x,
                        int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info) {
    int bound_count = (nrhs != NULL && *nrhs > 0) ? *nrhs : 1;
    int n_err_bnds = 1;
    int nparams = 0;
    double params_dummy = 0.0;
    double rpvgrw = 0.0;
    double *norm_bounds = ferr;
    double *comp_bounds = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (n != NULL && nrhs != NULL && (*n == 0 || *nrhs == 0)) {
        if (equed != NULL) {
            *equed = 'N';
        }
        if (rcond != NULL) {
            *rcond = 1.0;
        }
        return;
    }

    comp_bounds = (double *)calloc((size_t)bound_count, sizeof(*comp_bounds));
    if (norm_bounds == NULL) {
        norm_bounds = (double *)calloc((size_t)bound_count, sizeof(*norm_bounds));
    }
    if (comp_bounds == NULL || norm_bounds == NULL) {
        free(comp_bounds);
        if (norm_bounds != ferr) {
            free(norm_bounds);
        }
        *info = -1001;
        return;
    }

    dgesvxx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, &rpvgrw, berr,
             &n_err_bnds, norm_bounds, comp_bounds, &nparams, &params_dummy, work, iwork, info);

    if (ferr != NULL && norm_bounds != ferr) {
        memcpy(ferr, norm_bounds, sizeof(*ferr) * (size_t)bound_count);
    }

    free(comp_bounds);
    if (norm_bounds != ferr) {
        free(norm_bounds);
    }
}

/* ========================================================================= */
/* CGESVX - LAPACK: General Expert Solve - Phase 5b                         */

FBR_EXPORT void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *lda,
                        float _Complex *af, int *ldaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b,
                        int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info) {
    int bound_count = (nrhs != NULL && *nrhs > 0) ? *nrhs : 1;
    int n_err_bnds = 1;
    int nparams = 0;
    float params_dummy = 0.0f;
    float rpvgrw = 0.0f;
    float *norm_bounds = ferr;
    float *comp_bounds = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (n != NULL && nrhs != NULL && (*n == 0 || *nrhs == 0)) {
        if (equed != NULL) {
            *equed = 'N';
        }
        if (rcond != NULL) {
            *rcond = 1.0f;
        }
        return;
    }

    comp_bounds = (float *)calloc((size_t)bound_count, sizeof(*comp_bounds));
    if (norm_bounds == NULL) {
        norm_bounds = (float *)calloc((size_t)bound_count, sizeof(*norm_bounds));
    }
    if (comp_bounds == NULL || norm_bounds == NULL) {
        free(comp_bounds);
        if (norm_bounds != ferr) {
            free(norm_bounds);
        }
        *info = -1001;
        return;
    }

    cgesvxx_(fact, trans, n, nrhs, (fb_f2c_complex *)a, lda, (fb_f2c_complex *)af, ldaf, ipiv, equed, r, c,
             (fb_f2c_complex *)b, ldb, (fb_f2c_complex *)x, ldx, rcond, &rpvgrw, berr, &n_err_bnds, norm_bounds,
             comp_bounds, &nparams, &params_dummy, (fb_f2c_complex *)work, rwork, info);

    if (ferr != NULL && norm_bounds != ferr) {
        memcpy(ferr, norm_bounds, sizeof(*ferr) * (size_t)bound_count);
    }

    free(comp_bounds);
    if (norm_bounds != ferr) {
        free(norm_bounds);
    }
}

/* ========================================================================= */
/* ZGESVX - LAPACK: General Expert Solve - Phase 5b                         */

FBR_EXPORT void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *lda,
                        double _Complex *af, int *ldaf, int *ipiv, char *equed, double *r, double *c,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info) {
    int bound_count = (nrhs != NULL && *nrhs > 0) ? *nrhs : 1;
    int n_err_bnds = 1;
    int nparams = 0;
    double params_dummy = 0.0;
    double rpvgrw = 0.0;
    double *norm_bounds = ferr;
    double *comp_bounds = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (n != NULL && nrhs != NULL && (*n == 0 || *nrhs == 0)) {
        if (equed != NULL) {
            *equed = 'N';
        }
        if (rcond != NULL) {
            *rcond = 1.0;
        }
        return;
    }

    comp_bounds = (double *)calloc((size_t)bound_count, sizeof(*comp_bounds));
    if (norm_bounds == NULL) {
        norm_bounds = (double *)calloc((size_t)bound_count, sizeof(*norm_bounds));
    }
    if (comp_bounds == NULL || norm_bounds == NULL) {
        free(comp_bounds);
        if (norm_bounds != ferr) {
            free(norm_bounds);
        }
        *info = -1001;
        return;
    }

    zgesvxx_(fact, trans, n, nrhs, (fb_f2c_doublecomplex *)a, lda, (fb_f2c_doublecomplex *)af, ldaf, ipiv, equed, r, c,
             (fb_f2c_doublecomplex *)b, ldb, (fb_f2c_doublecomplex *)x, ldx, rcond, &rpvgrw, berr, &n_err_bnds,
             norm_bounds, comp_bounds, &nparams, &params_dummy, (fb_f2c_doublecomplex *)work, rwork, info);

    if (ferr != NULL && norm_bounds != ferr) {
        memcpy(ferr, norm_bounds, sizeof(*ferr) * (size_t)bound_count);
    }

    free(comp_bounds);
    if (norm_bounds != ferr) {
        free(norm_bounds);
    }
}

/* ========================================================================= */
/* Iterative Refinement Variants - Phase 5b                                 */


/* ========================================================================= */
/* Mixed-Precision Variants - Phase 5b                                      */
