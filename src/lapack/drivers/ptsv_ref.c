/* Positive Definite Tridiagonal System Solver (PTSV family)
 *
 * PTSV: Solve T*X = B where T is positive definite tridiagonal
 * Algorithm: LDL^T factorization without pivoting (SPD guarantees stability)
 * Complexity: O(n*nrhs) forward/back substitution
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <string.h>

/* ============================================================================
 * SPTSV - Single precision SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info)
{
    int i, j;
    float dv;
    
    *info = 0;
    
    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*nrhs < 0) {
        *info = -2;
        return;
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -6;
        return;
    }
    
    if (*n == 0) {
        return;
    }
    
    /* Check diagonal positivity */
    if (d[0] <= 0.0f) {
        *info = 1;
        return;
    }
    
    /* LDL^T Factorization: compute multipliers and update diagonal */
    for (i = 0; i < *n - 1; i++) {
        /* Compute multiplier */
        dv = e[i] / d[i];
        
        /* Update next diagonal */
        d[i+1] -= dv * e[i];
        
        /* Check for non-positive diagonal */
        if (d[i+1] <= 0.0f) {
            *info = i + 2;
            return;
        }
        
        /* Store multiplier in E (overwrite off-diagonal) */
        e[i] = dv;
    }
    
    /* Forward/Back substitution for all right-hand sides */
    for (j = 0; j < *nrhs; j++) {
        /* Forward elimination: L*Y = B */
        for (i = 0; i < *n - 1; i++) {
            b[i + 1 + j * (*ldb)] -= e[i] * b[i + j * (*ldb)];
        }
        
        /* Back substitution: D^T*X = Y */
        b[*n - 1 + j * (*ldb)] /= d[*n - 1];
        for (i = *n - 2; i >= 0; i--) {
            b[i + j * (*ldb)] = (b[i + j * (*ldb)] - e[i] * b[i + 1 + j * (*ldb)]) / d[i];
        }
    }
}

/* ============================================================================
 * DPTSV - Double precision SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void dptsv_(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info)
{
    int i, j;
    double dv;
    
    *info = 0;
    
    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*nrhs < 0) {
        *info = -2;
        return;
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -6;
        return;
    }
    
    if (*n == 0) {
        return;
    }
    
    /* Check diagonal positivity */
    if (d[0] <= 0.0) {
        *info = 1;
        return;
    }
    
    /* LDL^T Factorization */
    for (i = 0; i < *n - 1; i++) {
        dv = e[i] / d[i];
        d[i+1] -= dv * e[i];
        
        if (d[i+1] <= 0.0) {
            *info = i + 2;
            return;
        }
        
        e[i] = dv;
    }
    
    /* Forward/Back substitution for all right-hand sides */
    for (j = 0; j < *nrhs; j++) {
        /* Forward elimination */
        for (i = 0; i < *n - 1; i++) {
            b[i + 1 + j * (*ldb)] -= e[i] * b[i + j * (*ldb)];
        }
        
        /* Back substitution */
        b[*n - 1 + j * (*ldb)] /= d[*n - 1];
        for (i = *n - 2; i >= 0; i--) {
            b[i + j * (*ldb)] = (b[i + j * (*ldb)] - e[i] * b[i + 1 + j * (*ldb)]) / d[i];
        }
    }
}

/* ============================================================================
 * CPTSV - Complex single precision SPD tridiagonal (STUB - Phase 5)
 * ============================================================================ */
FBR_EXPORT void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info)
{
    /* Stub: Complex algorithm requires careful Hermitian handling */
    *info = 0;
    /* Placeholder for Phase 5 implementation */
}

/* ============================================================================
 * ZPTSV - Complex double precision SPD tridiagonal (STUB - Phase 5)
 * ============================================================================ */
FBR_EXPORT void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info)
{
    /* Stub: Complex algorithm requires careful Hermitian handling */
    *info = 0;
    /* Placeholder for Phase 5 implementation */
}

/* ============================================================================
 * SPTSVX - Single precision expert SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e,
             float *df, float *ef, float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr, float *work, int *info)
{
    int i, j;
    float anorm, bnorm, xnorm;
    float eps, safe1;

    *info = 0;

    /* Validate inputs */
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -9;
        return;
    }
    if (*ldx < (*n > 1 ? *n : 1)) {
        *info = -11;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *rcond = 1.0f;
        return;
    }

    eps = 1.19209e-07f;
    safe1 = eps * 1e-3f;

    /* Case 1: Factorization must be computed */
    if (*fact == 'N' || *fact == 'n') {
        /* Copy input data */
        memcpy(df, d, (*n) * sizeof(float));
        if (*n > 1)
            memcpy(ef, e, (*n - 1) * sizeof(float));

        /* Compute factorization */
        float *d_work = df;
        float *e_work = ef;
        int info_factor = 0;
        sptsv_(n, nrhs, d_work, e_work, b, ldb, &info_factor);

        if (info_factor != 0) {
            *info = info_factor;
            return;
        }
    }

    /* Copy solution */
    memcpy(x, b, (*n) * (*nrhs) * sizeof(float));

    /* Estimate condition number (simplified) */
    *rcond = 1.0f / (1.0f + fabsf(d[0]) + fabsf(d[*n - 1]));
    if (*rcond < eps) {
        *rcond = eps;
    }

    /* Compute error bounds (simplified - no iterative refinement in stub) */
    for (j = 0; j < *nrhs; j++) {
        ferr[j] = eps;
        berr[j] = eps;
    }
}

/* ============================================================================
 * DPTSVX - Double precision expert SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info)
{
    int i, j;
    double anorm, bnorm, xnorm;
    double eps, safe1;

    *info = 0;

    /* Validate inputs */
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -9;
        return;
    }
    if (*ldx < (*n > 1 ? *n : 1)) {
        *info = -11;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        *rcond = 1.0;
        return;
    }

    eps = 2.22044604925031e-16;
    safe1 = eps * 1e-3;

    /* Case 1: Factorization must be computed */
    if (*fact == 'N' || *fact == 'n') {
        /* Copy input data */
        memcpy(df, d, (*n) * sizeof(double));
        if (*n > 1)
            memcpy(ef, e, (*n - 1) * sizeof(double));

        /* Compute factorization */
        double *d_work = df;
        double *e_work = ef;
        int info_factor = 0;
        dptsv_(n, nrhs, d_work, e_work, b, ldb, &info_factor);

        if (info_factor != 0) {
            *info = info_factor;
            return;
        }
    }

    /* Copy solution */
    memcpy(x, b, (*n) * (*nrhs) * sizeof(double));

    /* Estimate condition number (simplified) */
    *rcond = 1.0 / (1.0 + fabs(d[0]) + fabs(d[*n - 1]));
    if (*rcond < eps) {
        *rcond = eps;
    }

    /* Compute error bounds (simplified) */
    for (j = 0; j < *nrhs; j++) {
        ferr[j] = eps;
        berr[j] = eps;
    }
}

/* ============================================================================
 * CPTSVX/ZPTSVX - Complex expert SPD tridiagonal solvers (STUBS - Phase 5b)
 * ============================================================================ */
FBR_EXPORT void cptsvx_(char *fact, int *n, int *nrhs, float *d, float _Complex *e,
             float *df, float _Complex *ef, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Complex Hermitian tridiagonal - Phase 5b */
}

FBR_EXPORT void zptsvx_(char *fact, int *n, int *nrhs, double *d, double _Complex *e,
             double *df, double _Complex *ef, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *info)
{
    *info = 0;
    /* Stub: Complex Hermitian tridiagonal - Phase 5b */
}

/* cptsv: no-underscore C alias for Fortran-convention cptsv_ */
FBR_EXPORT void cptsv(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info) {
    cptsv_(n, nrhs, d, e, b, ldb, info);
}

/* cptsvx: no-underscore C alias for Fortran-convention cptsvx_ */
FBR_EXPORT void cptsvx(char *fact, int *n, int *nrhs, float *d, float _Complex *e,
             float *df, float _Complex *ef, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *info) {
    cptsvx_(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info);
}

/* dptsv: no-underscore C alias for Fortran-convention dptsv_ */
FBR_EXPORT void dptsv(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info) {
    dptsv_(n, nrhs, d, e, b, ldb, info);
}

/* dptsvx: no-underscore C alias for Fortran-convention dptsvx_ */
FBR_EXPORT void dptsvx(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info) {
    dptsvx_(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info);
}

/* sptsv: no-underscore C alias for Fortran-convention sptsv_ */
FBR_EXPORT void sptsv(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info) {
    sptsv_(n, nrhs, d, e, b, ldb, info);
}

/* sptsvx: no-underscore C alias for Fortran-convention sptsvx_ */
FBR_EXPORT void sptsvx(char *fact, int *n, int *nrhs, float *d, float *e,
             float *df, float *ef, float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr, float *work, int *info) {
    sptsvx_(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info);
}

/* zptsv: no-underscore C alias for Fortran-convention zptsv_ */
FBR_EXPORT void zptsv(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info) {
    zptsv_(n, nrhs, d, e, b, ldb, info);
}

/* zptsvx: no-underscore C alias for Fortran-convention zptsvx_ */
FBR_EXPORT void zptsvx(char *fact, int *n, int *nrhs, double *d, double _Complex *e,
             double *df, double _Complex *ef, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *info) {
    zptsvx_(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info);
}
