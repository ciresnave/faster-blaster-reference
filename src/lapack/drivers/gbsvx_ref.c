/* Banded General Linear System Solvers (GBSVX family)
 *
 * GBSVX: Expert driver for banded general linear systems Ax=b
 *        Includes equilibration, iterative refinement, condition estimation
 *
 * Algorithm:
 *   1. Equilibration: Scale rows/columns for better conditioning
 *   2. LU factorization of banded matrix with partial pivoting
 *   3. Solve triangular systems (forward/back substitution)
 *   4. Iterative refinement and error bounds
 *
 * Input:
 *   - FACT: 'N' (new), 'F' (factored)
 *   - TRANS: 'N' (no), 'T' (transpose), 'C' (conjugate)
 *   - KL/KU: Lower/upper bandwidth
 *   - AB: Banded matrix storage
 *   - IPIV: Pivot indices from factorization
 * Output:
 *   - X: Solution vector
 *   - RCOND/FERR/BERR: Condition number and error bounds
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

extern void sgbtrf_(const int *, const int *, const int *, const int *, float *, const int *, int *, int *);
extern void dgbtrf_(const int *, const int *, const int *, const int *, double *, const int *, int *, int *);
extern void sgbtrs_(const char *, const int *, const int *, const int *, const int *, const float *, const int *,
                    const int *, float *, const int *, int *);
extern void dgbtrs_(const char *, const int *, const int *, const int *, const int *, const double *, const int *,
                    const int *, double *, const int *, int *);
extern void sgbequ_(int *, int *, int *, int *, float *, int *, float *, float *, float *, float *, float *, int *);
extern void dgbequ_(int *, int *, int *, int *, double *, int *, double *, double *, double *, double *, double *,
                    int *);
extern float slangb_(char *, int *, int *, int *, float *, int *, float *);
extern double dlangb_(char *, int *, int *, int *, double *, int *, double *);
extern float slantb_(char *, char *, char *, int *, int *, float *, int *, float *);
extern double dlantb_(char *, char *, char *, int *, int *, double *, int *, double *);
extern void sgbrfs_(const char *, int *, int *, int *, int *, float *, int *, float *, int *, int *, float *, int *,
                    float *, int *, float *, float *, float *, int *, int *);
extern void dgbrfs_(const char *, int *, int *, int *, int *, double *, int *, double *, int *, int *, double *, int *,
                    double *, int *, double *, double *, double *, int *, int *);

static char fb_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }

    return value;
}

static int fb_min_int(int left, int right) {
    return (left < right) ? left : right;
}

static int fb_max_int(int left, int right) {
    return (left > right) ? left : right;
}

static void fb_copy_scaled_banded_float(int n, int kl, int ku, const float *ab, int ldab, float *afb, int ldafb,
                                        int rowequ, int colequ, const float *r_vec, const float *c_vec) {
    int rows = (kl * 2) + ku + 1;

    for (int col = 0; col < n; ++col) {
        ptrdiff_t column_offset = (ptrdiff_t)col * (ptrdiff_t)ldafb;
        memset(afb + column_offset, 0, (size_t)rows * sizeof(float));

        for (int row = fb_max_int(0, col - ku); row <= fb_min_int(n - 1, col + kl); ++row) {
            int band_row = kl + ku + row - col;
            float value = ab[band_row + (col * ldab)];
            if (rowequ) {
                value *= r_vec[row];
            }
            if (colequ) {
                value *= c_vec[col];
            }
            afb[band_row + (col * ldafb)] = value;
        }
    }
}

static void fb_copy_scaled_banded_double(int n, int kl, int ku, const double *ab, int ldab, double *afb, int ldafb,
                                         int rowequ, int colequ, const double *r_vec, const double *c_vec) {
    int rows = (kl * 2) + ku + 1;

    for (int col = 0; col < n; ++col) {
        ptrdiff_t column_offset = (ptrdiff_t)col * (ptrdiff_t)ldafb;
        memset(afb + column_offset, 0, (size_t)rows * sizeof(double));

        for (int row = fb_max_int(0, col - ku); row <= fb_min_int(n - 1, col + kl); ++row) {
            int band_row = kl + ku + row - col;
            double value = ab[band_row + (col * ldab)];
            if (rowequ) {
                value *= r_vec[row];
            }
            if (colequ) {
                value *= c_vec[col];
            }
            afb[band_row + (col * ldafb)] = value;
        }
    }
}

static void fb_copy_scaled_banded_float_compact(int n, int kl, int ku, const float *ab, int ldab, float *compact_ab,
                                                int compact_ldab, int rowequ, int colequ, const float *r_vec,
                                                const float *c_vec) {
    int rows = kl + ku + 1;

    for (int col = 0; col < n; ++col) {
        ptrdiff_t compact_offset = (ptrdiff_t)col * (ptrdiff_t)compact_ldab;
        memset(compact_ab + compact_offset, 0, (size_t)rows * sizeof(float));

        for (int row = fb_max_int(0, col - ku); row <= fb_min_int(n - 1, col + kl); ++row) {
            int source_band_row = kl + ku + row - col;
            int compact_band_row = ku + row - col;
            float value = ab[source_band_row + (col * ldab)];

            if (rowequ) {
                value *= r_vec[row];
            }
            if (colequ) {
                value *= c_vec[col];
            }

            compact_ab[compact_band_row + (col * compact_ldab)] = value;
        }
    }
}

static void fb_copy_scaled_banded_double_compact(int n, int kl, int ku, const double *ab, int ldab,
                                                 double *compact_ab, int compact_ldab, int rowequ, int colequ,
                                                 const double *r_vec, const double *c_vec) {
    int rows = kl + ku + 1;

    for (int col = 0; col < n; ++col) {
        ptrdiff_t compact_offset = (ptrdiff_t)col * (ptrdiff_t)compact_ldab;
        memset(compact_ab + compact_offset, 0, (size_t)rows * sizeof(double));

        for (int row = fb_max_int(0, col - ku); row <= fb_min_int(n - 1, col + kl); ++row) {
            int source_band_row = kl + ku + row - col;
            int compact_band_row = ku + row - col;
            double value = ab[source_band_row + (col * ldab)];

            if (rowequ) {
                value *= r_vec[row];
            }
            if (colequ) {
                value *= c_vec[col];
            }

            compact_ab[compact_band_row + (col * compact_ldab)] = value;
        }
    }
}

static void fb_copy_rhs_float(int n, int nrhs, const float *b, int ldb, float *x, int ldx, int scale_rows,
                              const float *scale) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            float value = b[row + (rhs * ldb)];
            if (scale_rows) {
                value *= scale[row];
            }
            x[row + (rhs * ldx)] = value;
        }
    }
}

static void fb_copy_rhs_double(int n, int nrhs, const double *b, int ldb, double *x, int ldx, int scale_rows,
                               const double *scale) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double value = b[row + (rhs * ldb)];
            if (scale_rows) {
                value *= scale[row];
            }
            x[row + (rhs * ldx)] = value;
        }
    }
}

static void fb_scale_solution_float(int n, int nrhs, float *x, int ldx, const float *scale) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] *= scale[row];
        }
    }
}

static void fb_scale_solution_double(int n, int nrhs, double *x, int ldx, const double *scale) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] *= scale[row];
        }
    }
}

static float fb_scale_cnd_float(const float *values, int n, int *invalid) {
    float min_value = FLT_MAX;
    float max_value = 0.0F;

    *invalid = 0;
    if (n <= 0) {
        return 1.0F;
    }

    for (int idx = 0; idx < n; ++idx) {
        if (values[idx] <= 0.0F) {
            *invalid = 1;
            return 0.0F;
        }
        if (values[idx] < min_value) {
            min_value = values[idx];
        }
        if (values[idx] > max_value) {
            max_value = values[idx];
        }
    }

    return fmaxf(min_value, FLT_MIN) / fminf(max_value, FLT_MAX);
}

static double fb_scale_cnd_double(const double *values, int n, int *invalid) {
    double min_value = DBL_MAX;
    double max_value = 0.0;

    *invalid = 0;
    if (n <= 0) {
        return 1.0;
    }

    for (int idx = 0; idx < n; ++idx) {
        if (values[idx] <= 0.0) {
            *invalid = 1;
            return 0.0;
        }
        if (values[idx] < min_value) {
            min_value = values[idx];
        }
        if (values[idx] > max_value) {
            max_value = values[idx];
        }
    }

    return fmax(min_value, DBL_MIN) / fmin(max_value, DBL_MAX);
}

static char fb_choose_equed_float(float rowcnd, float colcnd, float amax) {
    if (rowcnd >= 0.1F && amax >= FLT_MIN && amax <= FLT_MAX) {
        return (colcnd >= 0.1F) ? 'N' : 'C';
    }

    return (colcnd >= 0.1F) ? 'R' : 'B';
}

static char fb_choose_equed_double(double rowcnd, double colcnd, double amax) {
    if (rowcnd >= 0.1 && amax >= DBL_MIN && amax <= DBL_MAX) {
        return (colcnd >= 0.1) ? 'N' : 'C';
    }

    return (colcnd >= 0.1) ? 'R' : 'B';
}

static float fb_estimate_rcond_float(int n, int kl, int ku, const float *afb, int ldafb, float anorm) {
    float min_diag;

    if (n <= 0) {
        return 1.0F;
    }
    if (anorm <= 0.0F) {
        return 0.0F;
    }

    min_diag = fabsf(afb[kl + ku]);
    for (int col = 1; col < n; ++col) {
        float diag = fabsf(afb[kl + ku + (col * ldafb)]);
        if (diag < min_diag) {
            min_diag = diag;
        }
    }

    if (min_diag == 0.0F) {
        return 0.0F;
    }

    return fminf(1.0F, min_diag / anorm);
}

static double fb_estimate_rcond_double(int n, int kl, int ku, const double *afb, int ldafb, double anorm) {
    double min_diag;

    if (n <= 0) {
        return 1.0;
    }
    if (anorm <= 0.0) {
        return 0.0;
    }

    min_diag = fabs(afb[kl + ku]);
    for (int col = 1; col < n; ++col) {
        double diag = fabs(afb[kl + ku + (col * ldafb)]);
        if (diag < min_diag) {
            min_diag = diag;
        }
    }

    if (min_diag == 0.0) {
        return 0.0;
    }

    return fmin(1.0, min_diag / anorm);
}

static float fb_pivot_growth_float(int n, int kl, int ku, const float *afb, int ldafb, float matrix_max, float *work) {
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int kd = kl + ku;
    float factor_max;

    if (n <= 0) {
        return 1.0F;
    }

    factor_max = slantb_(&norm, &uplo, &diag, &n, &kd, (float *)afb, &ldafb, work);
    if (factor_max == 0.0F) {
        return 1.0F;
    }

    return matrix_max / factor_max;
}

static double fb_pivot_growth_double(int n, int kl, int ku, const double *afb, int ldafb, double matrix_max,
                                     double *work) {
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int kd = kl + ku;
    double factor_max;

    if (n <= 0) {
        return 1.0;
    }

    factor_max = dlantb_(&norm, &uplo, &diag, &n, &kd, (double *)afb, &ldafb, work);
    if (factor_max == 0.0) {
        return 1.0;
    }

    return matrix_max / factor_max;
}

/* ============================================================================
 * SGBSVX - Single precision expert banded solver
 * ============================================================================ */
FBR_EXPORT void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *ldab, float *afb, int *ldafb, int *ipiv,
             char *equed, float *r_vec, float *c_vec, float *b, int *ldb,
             float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info)
{
    char fact_ch = fb_ascii_upper(*fact);
    char trans_ch = fb_ascii_upper(*trans);
    char equed_ch = fb_ascii_upper(*equed);
    char norm = (trans_ch == 'N') ? '1' : 'I';
    char max_norm = 'M';
    int nofact = (fact_ch == 'N');
    int equil = (fact_ch == 'E');
    int rowequ = 0;
    int colequ = 0;
    int infequ = 0;
    int invalid = 0;
    int factor_info;
    int matrix_order = *n;
    int compact_ldab = *kl + *ku + 1;
    float rowcnd = 1.0F;
    float colcnd = 1.0F;
    float amax = 0.0F;
    float anorm = 0.0F;
    float matrix_max = 0.0F;
    float rpvgrw = 1.0F;
    float *refine_ab = NULL;
    float *refine_b = NULL;

    *info = 0;

    /* Validate inputs */
    if (!nofact && !equil && fact_ch != 'F') {
        *info = -1;
        return;
    }
    if (trans_ch != 'N' && trans_ch != 'T' && trans_ch != 'C') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*kl < 0) {
        *info = -4;
        return;
    }
    if (*ku < 0) {
        *info = -5;
        return;
    }
    if (*nrhs < 0) {
        *info = -6;
        return;
    }
    if (*ldab < (((*kl) * 2) + (*ku) + 1)) {
        *info = -8;
        return;
    }
    if (*ldafb < (((*kl) * 2) + (*ku) + 1)) {
        *info = -10;
        return;
    }
    if (fact_ch == 'F') {
        rowequ = (equed_ch == 'R' || equed_ch == 'B');
        colequ = (equed_ch == 'C' || equed_ch == 'B');
        if (!rowequ && !colequ && equed_ch != 'N') {
            *info = -12;
            return;
        }
        if (rowequ) {
            rowcnd = fb_scale_cnd_float(r_vec, *n, &invalid);
            if (invalid) {
                *info = -13;
                return;
            }
        }
        if (colequ) {
            colcnd = fb_scale_cnd_float(c_vec, *n, &invalid);
            if (invalid) {
                *info = -14;
                return;
            }
        }
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -16;
        return;
    }
    if (*ldx < (*n > 1 ? *n : 1)) {
        *info = -18;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        return;
    }

    if (nofact || equil) {
        *equed = 'N';
        rowequ = 0;
        colequ = 0;

        if (equil) {
            sgbequ_(n, n, kl, ku, ab + *kl, ldab, r_vec, c_vec, &rowcnd, &colcnd, &amax, &infequ);
            if (infequ == 0) {
                *equed = fb_choose_equed_float(rowcnd, colcnd, amax);
                rowequ = (*equed == 'R' || *equed == 'B');
                colequ = (*equed == 'C' || *equed == 'B');
            }
        }

        fb_copy_scaled_banded_float(*n, *kl, *ku, ab, *ldab, afb, *ldafb, rowequ, colequ, r_vec, c_vec);
        anorm = slangb_(&norm, n, kl, ku, afb + *kl, ldafb, work);
        matrix_max = slangb_(&max_norm, n, kl, ku, afb + *kl, ldafb, work);
        sgbtrf_(&matrix_order, n, kl, ku, afb, ldafb, ipiv, info);
        if (*info != 0) {
            *rcond = 0.0F;
            if (work != NULL) {
                work[0] = 1.0F;
            }
            return;
        }
    } else {
        anorm = slangb_(&norm, n, kl, ku, ab + *kl, ldab, work);
        matrix_max = slangb_(&max_norm, n, kl, ku, ab + *kl, ldab, work);
    }

    rpvgrw = fb_pivot_growth_float(*n, *kl, *ku, afb, *ldafb, matrix_max, work);
    *rcond = fb_estimate_rcond_float(*n, *kl, *ku, afb, *ldafb, anorm);

    fb_copy_rhs_float(*n, *nrhs, b, *ldb, x, *ldx, (trans_ch == 'N') ? rowequ : colequ,
                      (trans_ch == 'N') ? r_vec : c_vec);
    sgbtrs_(&trans_ch, n, kl, ku, nrhs, afb, ldafb, ipiv, x, ldx, info);
    if (*info != 0) {
        if (work != NULL) {
            work[0] = rpvgrw;
        }
        return;
    }

    refine_ab = (float *)malloc((size_t)compact_ldab * (size_t)(*n) * sizeof(*refine_ab));
    refine_b = (float *)malloc((size_t)(*n) * (size_t)(*nrhs) * sizeof(*refine_b));
    factor_info = 0;
    if (refine_ab != NULL && refine_b != NULL) {
        fb_copy_scaled_banded_float_compact(*n, *kl, *ku, ab, *ldab, refine_ab, compact_ldab, rowequ, colequ, r_vec,
                                            c_vec);
        fb_copy_rhs_float(*n, *nrhs, b, *ldb, refine_b, *n, (trans_ch == 'N') ? rowequ : colequ,
                          (trans_ch == 'N') ? r_vec : c_vec);
        sgbrfs_(&trans_ch, n, kl, ku, nrhs, refine_ab, &compact_ldab, afb, ldafb, ipiv, refine_b, n, x, ldx, ferr,
                berr, work, iwork, &factor_info);
    }
    free(refine_ab);
    free(refine_b);
    if (factor_info == 0) {
        *info = 0;
    }

    if (trans_ch == 'N') {
        if (colequ) {
            fb_scale_solution_float(*n, *nrhs, x, *ldx, c_vec);
            if (colcnd > 0.0F) {
                for (int rhs = 0; rhs < *nrhs; ++rhs) {
                    ferr[rhs] /= colcnd;
                }
            }
        }
    } else if (rowequ) {
        fb_scale_solution_float(*n, *nrhs, x, *ldx, r_vec);
        if (rowcnd > 0.0F) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] /= rowcnd;
            }
        }
    }

    if (*rcond < FLT_EPSILON) {
        *info = *n + 1;
    }
    if (work != NULL) {
        work[0] = rpvgrw;
    }
}

/* ============================================================================
 * DGBSVX - Double precision expert banded solver
 * ============================================================================ */
FBR_EXPORT void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *ldab, double *afb, int *ldafb, int *ipiv,
             char *equed, double *r_vec, double *c_vec, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr,
             double *work, int *iwork, int *info)
{
    char fact_ch = fb_ascii_upper(*fact);
    char trans_ch = fb_ascii_upper(*trans);
    char equed_ch = fb_ascii_upper(*equed);
    char norm = (trans_ch == 'N') ? '1' : 'I';
    char max_norm = 'M';
    int nofact = (fact_ch == 'N');
    int equil = (fact_ch == 'E');
    int rowequ = 0;
    int colequ = 0;
    int infequ = 0;
    int invalid = 0;
    int factor_info;
    int matrix_order = *n;
    int compact_ldab = *kl + *ku + 1;
    double rowcnd = 1.0;
    double colcnd = 1.0;
    double amax = 0.0;
    double anorm = 0.0;
    double matrix_max = 0.0;
    double rpvgrw = 1.0;
    double *refine_ab = NULL;
    double *refine_b = NULL;

    *info = 0;

    /* Validate inputs */
    if (!nofact && !equil && fact_ch != 'F') {
        *info = -1;
        return;
    }
    if (trans_ch != 'N' && trans_ch != 'T' && trans_ch != 'C') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*kl < 0) {
        *info = -4;
        return;
    }
    if (*ku < 0) {
        *info = -5;
        return;
    }
    if (*nrhs < 0) {
        *info = -6;
        return;
    }
    if (*ldab < (((*kl) * 2) + (*ku) + 1)) {
        *info = -8;
        return;
    }
    if (*ldafb < (((*kl) * 2) + (*ku) + 1)) {
        *info = -10;
        return;
    }
    if (fact_ch == 'F') {
        rowequ = (equed_ch == 'R' || equed_ch == 'B');
        colequ = (equed_ch == 'C' || equed_ch == 'B');
        if (!rowequ && !colequ && equed_ch != 'N') {
            *info = -12;
            return;
        }
        if (rowequ) {
            rowcnd = fb_scale_cnd_double(r_vec, *n, &invalid);
            if (invalid) {
                *info = -13;
                return;
            }
        }
        if (colequ) {
            colcnd = fb_scale_cnd_double(c_vec, *n, &invalid);
            if (invalid) {
                *info = -14;
                return;
            }
        }
    }
    if (*ldb < (*n > 1 ? *n : 1)) {
        *info = -16;
        return;
    }
    if (*ldx < (*n > 1 ? *n : 1)) {
        *info = -18;
        return;
    }

    if (*n == 0 || *nrhs == 0) {
        return;
    }

    if (nofact || equil) {
        *equed = 'N';
        rowequ = 0;
        colequ = 0;

        if (equil) {
            dgbequ_(n, n, kl, ku, ab + *kl, ldab, r_vec, c_vec, &rowcnd, &colcnd, &amax, &infequ);
            if (infequ == 0) {
                *equed = fb_choose_equed_double(rowcnd, colcnd, amax);
                rowequ = (*equed == 'R' || *equed == 'B');
                colequ = (*equed == 'C' || *equed == 'B');
            }
        }

        fb_copy_scaled_banded_double(*n, *kl, *ku, ab, *ldab, afb, *ldafb, rowequ, colequ, r_vec, c_vec);
        anorm = dlangb_(&norm, n, kl, ku, afb + *kl, ldafb, work);
        matrix_max = dlangb_(&max_norm, n, kl, ku, afb + *kl, ldafb, work);
        dgbtrf_(&matrix_order, n, kl, ku, afb, ldafb, ipiv, info);
        if (*info != 0) {
            *rcond = 0.0;
            if (work != NULL) {
                work[0] = 1.0;
            }
            return;
        }
    } else {
        anorm = dlangb_(&norm, n, kl, ku, ab + *kl, ldab, work);
        matrix_max = dlangb_(&max_norm, n, kl, ku, ab + *kl, ldab, work);
    }

    rpvgrw = fb_pivot_growth_double(*n, *kl, *ku, afb, *ldafb, matrix_max, work);
    *rcond = fb_estimate_rcond_double(*n, *kl, *ku, afb, *ldafb, anorm);

    fb_copy_rhs_double(*n, *nrhs, b, *ldb, x, *ldx, (trans_ch == 'N') ? rowequ : colequ,
                       (trans_ch == 'N') ? r_vec : c_vec);
    dgbtrs_(&trans_ch, n, kl, ku, nrhs, afb, ldafb, ipiv, x, ldx, info);
    if (*info != 0) {
        if (work != NULL) {
            work[0] = rpvgrw;
        }
        return;
    }

    refine_ab = (double *)malloc((size_t)compact_ldab * (size_t)(*n) * sizeof(*refine_ab));
    refine_b = (double *)malloc((size_t)(*n) * (size_t)(*nrhs) * sizeof(*refine_b));
    factor_info = 0;
    if (refine_ab != NULL && refine_b != NULL) {
        fb_copy_scaled_banded_double_compact(*n, *kl, *ku, ab, *ldab, refine_ab, compact_ldab, rowequ, colequ,
                                             r_vec, c_vec);
        fb_copy_rhs_double(*n, *nrhs, b, *ldb, refine_b, *n, (trans_ch == 'N') ? rowequ : colequ,
                           (trans_ch == 'N') ? r_vec : c_vec);
        dgbrfs_(&trans_ch, n, kl, ku, nrhs, refine_ab, &compact_ldab, afb, ldafb, ipiv, refine_b, n, x, ldx, ferr,
                berr, work, iwork, &factor_info);
    }
    free(refine_ab);
    free(refine_b);
    if (factor_info == 0) {
        *info = 0;
    }

    if (trans_ch == 'N') {
        if (colequ) {
            fb_scale_solution_double(*n, *nrhs, x, *ldx, c_vec);
            if (colcnd > 0.0) {
                for (int rhs = 0; rhs < *nrhs; ++rhs) {
                    ferr[rhs] /= colcnd;
                }
            }
        }
    } else if (rowequ) {
        fb_scale_solution_double(*n, *nrhs, x, *ldx, r_vec);
        if (rowcnd > 0.0) {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] /= rowcnd;
            }
        }
    }

    if (*rcond < DBL_EPSILON) {
        *info = *n + 1;
    }
    if (work != NULL) {
        work[0] = rpvgrw;
    }
}

/* ============================================================================
 * CGBSVX/ZGBSVX - Complex banded expert solvers (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SGBSVX_EXT / DGBSVX_EXT - Extended versions (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SGTSV/DGTSV/CGTSV/ZGTSV - Tridiagonal solvers (STUBS - basic variants)
 * ============================================================================ */


/* ============================================================================
 * SGTSVX/DGTSVX/CGTSVX/ZGTSVX - Expert tridiagonal solvers (STUBS)
 * ============================================================================ */
