/* Positive Definite Tridiagonal System Solver (PTSV family)
 *
 * PTSV: Solve T*X = B where T is positive definite tridiagonal
 * Algorithm: LDL^T factorization without pivoting (SPD guarantees stability)
 * Complexity: O(n*nrhs) forward/back substitution
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <math.h>
#include <string.h>

extern void spttrf_(const int *n, float *d, float *e, int *info);
extern void spttrs_(const int *n, const int *nrhs, const float *d, const float *e, float *b, const int *ldb, int *info);
extern void sptcon_(const int *n, const float *d, const float *e, const float *anorm, float *rcond, float *work,
                    int *info);
extern void dpttrf_(const int *n, double *d, double *e, int *info);
extern void dpttrs_(const int *n, const int *nrhs, const double *d, const double *e, double *b, const int *ldb,
                    int *info);
extern void dptcon_(const int *n, const double *d, const double *e, const double *anorm, double *rcond, double *work,
                    int *info);
static char fb_ptsv_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static float fb_sptsv_one_norm(int n, const float *d, const float *e) {
    float max_norm = 0.0F;

    if (n <= 0) {
        return 0.0F;
    }

    for (int col = 0; col < n; ++col) {
        float column_sum = fabsf(d[col]);

        if (col > 0) {
            column_sum += fabsf(e[col - 1]);
        }
        if (col + 1 < n) {
            column_sum += fabsf(e[col]);
        }
        if (column_sum > max_norm) {
            max_norm = column_sum;
        }
    }

    return max_norm;
}

static double fb_dptsv_one_norm(int n, const double *d, const double *e) {
    double max_norm = 0.0;

    if (n <= 0) {
        return 0.0;
    }

    for (int col = 0; col < n; ++col) {
        double column_sum = fabs(d[col]);

        if (col > 0) {
            column_sum += fabs(e[col - 1]);
        }
        if (col + 1 < n) {
            column_sum += fabs(e[col]);
        }
        if (column_sum > max_norm) {
            max_norm = column_sum;
        }
    }

    return max_norm;
}

static void fb_sptsv_copy_rhs(int n, int nrhs, const float *b, int ldb, float *x, int ldx) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] = b[row + (rhs * ldb)];
        }
    }
}

static void fb_dptsv_copy_rhs(int n, int nrhs, const double *b, int ldb, double *x, int ldx) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] = b[row + (rhs * ldb)];
        }
    }
}

static void fb_sptsv_compute_error_bounds(int n, int nrhs, const float *d, const float *e, const float *b, int ldb,
                                          const float *x, int ldx, float rcond, float *ferr, float *berr) {
    const float safe_min = 1.17549435e-38F;
    const float reciprocal = (rcond > 1.19209290e-07F) ? rcond : 1.19209290e-07F;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        float rhs_berr = 0.0F;

        for (int row = 0; row < n; ++row) {
            const int b_index = row + (rhs * ldb);
            const int x_index = row + (rhs * ldx);
            float residual = b[b_index] - (d[row] * x[x_index]);
            float denominator = fabsf(b[b_index]) + fabsf(d[row] * x[x_index]);

            if (row > 0) {
                const int prev_x_index = (row - 1) + (rhs * ldx);
                residual -= e[row - 1] * x[prev_x_index];
                denominator += fabsf(e[row - 1] * x[prev_x_index]);
            }
            if (row + 1 < n) {
                const int next_x_index = (row + 1) + (rhs * ldx);
                residual -= e[row] * x[next_x_index];
                denominator += fabsf(e[row] * x[next_x_index]);
            }

            if (denominator < safe_min) {
                denominator = 1.0F;
            }
            rhs_berr = fmaxf(rhs_berr, fabsf(residual) / denominator);
        }

        berr[rhs] = rhs_berr;
        ferr[rhs] = rhs_berr / reciprocal;
    }
}

static void fb_dptsv_compute_error_bounds(int n, int nrhs, const double *d, const double *e, const double *b, int ldb,
                                          const double *x, int ldx, double rcond, double *ferr, double *berr) {
    const double safe_min = 2.2250738585072014e-308;
    const double reciprocal = (rcond > 2.2204460492503131e-16) ? rcond : 2.2204460492503131e-16;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        double rhs_berr = 0.0;

        for (int row = 0; row < n; ++row) {
            const int b_index = row + (rhs * ldb);
            const int x_index = row + (rhs * ldx);
            double residual = b[b_index] - (d[row] * x[x_index]);
            double denominator = fabs(b[b_index]) + fabs(d[row] * x[x_index]);

            if (row > 0) {
                const int prev_x_index = (row - 1) + (rhs * ldx);
                residual -= e[row - 1] * x[prev_x_index];
                denominator += fabs(e[row - 1] * x[prev_x_index]);
            }
            if (row + 1 < n) {
                const int next_x_index = (row + 1) + (rhs * ldx);
                residual -= e[row] * x[next_x_index];
                denominator += fabs(e[row] * x[next_x_index]);
            }

            if (denominator < safe_min) {
                denominator = 1.0;
            }
            rhs_berr = fmax(rhs_berr, fabs(residual) / denominator);
        }

        berr[rhs] = rhs_berr;
        ferr[rhs] = rhs_berr / reciprocal;
    }
}

/* ============================================================================
 * SPTSV - Single precision SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void sptsv_(const int *n, const int *nrhs, float *d, float *e, float *b, const int *ldb, int *info) {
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

    spttrf_(n, d, e, info);
    if (*info != 0) {
        return;
    }
    spttrs_(n, nrhs, d, e, b, ldb, info);
}

/* ============================================================================
 * DPTSV - Double precision SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void dptsv_(const int *n, const int *nrhs, double *d, double *e, double *b, const int *ldb, int *info) {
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

    dpttrf_(n, d, e, info);
    if (*info != 0) {
        return;
    }
    dpttrs_(n, nrhs, d, e, b, ldb, info);
}

/* ============================================================================
 * CPTSV - Complex single precision SPD tridiagonal (STUB - Phase 5)
 * ============================================================================ */


/* ============================================================================
 * ZPTSV - Complex double precision SPD tridiagonal (STUB - Phase 5)
 * ============================================================================ */


/* ============================================================================
 * SPTSVX - Single precision expert SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e,
             float *df, float *ef, float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr, float *work, int *info)
{
    char fact_ch;
    float anorm;
    int helper_info = 0;

    *info = 0;

    if (!fact) {
        *info = -1;
        return;
    }
    fact_ch = fb_ptsv_ascii_upper(*fact);
    if (fact_ch != 'N' && fact_ch != 'F') {
        *info = -1;
        return;
    }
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
        if (rcond) {
            *rcond = 1.0F;
        }
        if (ferr && berr) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0F;
                berr[rhs] = 0.0F;
            }
        }
        return;
    }

    if (fact_ch == 'N') {
        memcpy(df, d, (*n) * sizeof(float));
        if (*n > 1) {
            memcpy(ef, e, (*n - 1) * sizeof(float));
        }

        spttrf_(n, df, ef, &helper_info);
        if (helper_info != 0) {
            *info = helper_info;
            if (rcond) {
                *rcond = 0.0F;
            }
            return;
        }
    }

    anorm = fb_sptsv_one_norm(*n, d, e);
    if (rcond) {
        sptcon_(n, df, ef, &anorm, rcond, work, &helper_info);
        if (helper_info != 0) {
            *info = helper_info;
            return;
        }
    }

    fb_sptsv_copy_rhs(*n, *nrhs, b, *ldb, x, *ldx);
    spttrs_(n, nrhs, df, ef, x, ldx, &helper_info);
    if (helper_info != 0) {
        *info = helper_info;
        return;
    }

    if (ferr && berr) {
        fb_sptsv_compute_error_bounds(*n, *nrhs, d, e, b, *ldb, x, *ldx, rcond ? *rcond : 0.0F, ferr, berr);
    }

    if (rcond && *rcond < 1.19209290e-07F) {
        *info = *n + 1;
    }
}

/* ============================================================================
 * DPTSVX - Double precision expert SPD tridiagonal solver
 * ============================================================================ */
FBR_EXPORT void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info)
{
    char fact_ch;
    double anorm;
    int helper_info = 0;

    *info = 0;

    if (!fact) {
        *info = -1;
        return;
    }
    fact_ch = fb_ptsv_ascii_upper(*fact);
    if (fact_ch != 'N' && fact_ch != 'F') {
        *info = -1;
        return;
    }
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
        if (rcond) {
            *rcond = 1.0;
        }
        if (ferr && berr) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0;
                berr[rhs] = 0.0;
            }
        }
        return;
    }

    if (fact_ch == 'N') {
        memcpy(df, d, (*n) * sizeof(double));
        if (*n > 1) {
            memcpy(ef, e, (*n - 1) * sizeof(double));
        }

        dpttrf_(n, df, ef, &helper_info);
        if (helper_info != 0) {
            *info = helper_info;
            if (rcond) {
                *rcond = 0.0;
            }
            return;
        }
    }

    anorm = fb_dptsv_one_norm(*n, d, e);
    if (rcond) {
        dptcon_(n, df, ef, &anorm, rcond, work, &helper_info);
        if (helper_info != 0) {
            *info = helper_info;
            return;
        }
    }

    fb_dptsv_copy_rhs(*n, *nrhs, b, *ldb, x, *ldx);
    dpttrs_(n, nrhs, df, ef, x, ldx, &helper_info);
    if (helper_info != 0) {
        *info = helper_info;
        return;
    }

    if (ferr && berr) {
        fb_dptsv_compute_error_bounds(*n, *nrhs, d, e, b, *ldb, x, *ldx, rcond ? *rcond : 0.0, ferr, berr);
    }

    if (rcond && *rcond < 2.2204460492503131e-16) {
        *info = *n + 1;
    }
}

/* ============================================================================
 * CPTSVX/ZPTSVX - Complex expert SPD tridiagonal solvers (STUBS - Phase 5b)
 * ============================================================================ */
