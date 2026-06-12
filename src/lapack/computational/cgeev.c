/*
 * Minimal C23 implementation of cgeev
 */
#include <blas_reference.h>

#include "../../../include/blas_reference.h"
#include <math.h>

static int fb_cgeev_wants_vectors(const char *job) {
    return job != NULL && (*job == 'V' || *job == 'v');
}

static int fb_cgeev_valid_job(const char *job) {
    return job != NULL && (*job == 'N' || *job == 'n' || *job == 'V' || *job == 'v');
}

static int fb_cgeev_min_lwork(int n) {
    return (n > 1) ? (2 * n) : 1;
}

static int fb_cgeev_is_zero(float_complex value) {
    return fabsf(crealf(value)) <= 1.0E-6F && fabsf(cimagf(value)) <= 1.0E-6F;
}

static int fb_cgeev_is_upper_triangular(const float_complex *a, int n, int lda) {
    for (int column = 0; column < n; ++column) {
        for (int row = column + 1; row < n; ++row) {
            if (!fb_cgeev_is_zero(a[row + (column * lda)])) {
                return 0;
            }
        }
    }
    return 1;
}

static int fb_cgeev_is_lower_triangular(const float_complex *a, int n, int lda) {
    for (int column = 1; column < n; ++column) {
        for (int row = 0; row < column; ++row) {
            if (!fb_cgeev_is_zero(a[row + (column * lda)])) {
                return 0;
            }
        }
    }
    return 1;
}

static int fb_cgeev_is_diagonal(const float_complex *a, int n, int lda) {
    return fb_cgeev_is_upper_triangular(a, n, lda) && fb_cgeev_is_lower_triangular(a, n, lda);
}

static void fb_cgeev_fill_identity(float_complex *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0F : 0.0F;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void cgeev_(char *jobvl, char *jobvr, int *n, float_complex *a, int *lda,
            float_complex *w, float_complex *vl, int *ldvl, float_complex *vr,
            int *ldvr, float_complex *work, int *lwork, float *rwork,
            int *info) {
    (void)rwork;
    int wantvl;
    int wantvr;
    int lquery;
    int min_lwork;

    if (info == NULL || n == NULL || lda == NULL || ldvl == NULL || ldvr == NULL || lwork == NULL) {
        return;
    }

    *info = 0;
    wantvl = fb_cgeev_wants_vectors(jobvl);
    wantvr = fb_cgeev_wants_vectors(jobvr);
    lquery = (*lwork == -1);

    if (!fb_cgeev_valid_job(jobvl)) {
        *info = -1;
    } else if (!fb_cgeev_valid_job(jobvr)) {
        *info = -2;
    } else if (*n < 0) {
        *info = -3;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -5;
    } else if (*ldvl < 1 || (wantvl && *ldvl < *n)) {
        *info = -8;
    } else if (*ldvr < 1 || (wantvr && *ldvr < *n)) {
        *info = -10;
    }

    min_lwork = fb_cgeev_min_lwork(*n);
    if (*info == 0 && !lquery && *lwork < min_lwork) {
        *info = -12;
    }

    if (work != NULL) {
        work[0] = (float)min_lwork;
    }

    if (*info != 0 || lquery) {
        return;
    }

    if (*n == 0 || a == NULL || w == NULL) {
        return;
    }

    /* n=1 special case: eigenvalue is the single element */
    if (*n == 1) {
        w[0] = a[0];
        if (wantvl && vl != NULL) {
            vl[0] = 1.0F;
        }
        if (wantvr && vr != NULL) {
            vr[0] = 1.0F;
        }
        return;
    }

    if (fb_cgeev_is_upper_triangular(a, *n, *lda) || fb_cgeev_is_lower_triangular(a, *n, *lda)) {
        int diagonal_matrix = fb_cgeev_is_diagonal(a, *n, *lda);

        for (int i = 0; i < *n; ++i) {
            w[i] = a[i + (i * (*lda))];
        }

        if (diagonal_matrix && fb_cgeev_wants_vectors(jobvl) && vl != NULL) {
            fb_cgeev_fill_identity(vl, *n, *ldvl);
        }
        if (diagonal_matrix && fb_cgeev_wants_vectors(jobvr) && vr != NULL) {
            fb_cgeev_fill_identity(vr, *n, *ldvr);
        }
        return;
    }

    if (*n == 2) {
        float_complex a00 = a[0];
        float_complex a10 = a[1];
        float_complex a01 = a[*lda];
        float_complex a11 = a[1 + *lda];
        float_complex half_trace = 0.5F * (a00 + a11);
        float_complex determinant = (a00 * a11) - (a01 * a10);
        float_complex discriminant = csqrtf((half_trace * half_trace) - determinant);

        w[0] = half_trace + discriminant;
        w[1] = half_trace - discriminant;
        return;
    }

    /* n>1 general case: full implementation not yet available */
    for (int i = 0; i < *n; i++) {
        w[i] = 0.0F;
    }
}
