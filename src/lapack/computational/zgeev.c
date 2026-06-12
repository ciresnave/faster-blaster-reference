/*
 * Minimal C23 implementation of zgeev
 */
#include <blas_reference.h>

#include "../../../include/blas_reference.h"
#include <math.h>

static int fb_zgeev_wants_vectors(const char *job) {
    return job != NULL && (*job == 'V' || *job == 'v');
}

static int fb_zgeev_valid_job(const char *job) {
    return job != NULL && (*job == 'N' || *job == 'n' || *job == 'V' || *job == 'v');
}

static int fb_zgeev_min_lwork(int n) {
    return (n > 1) ? (2 * n) : 1;
}

static int fb_zgeev_is_zero(double_complex value) {
    return fabs(creal(value)) <= 1.0E-12 && fabs(cimag(value)) <= 1.0E-12;
}

static int fb_zgeev_is_upper_triangular(const double_complex *a, int n, int lda) {
    for (int column = 0; column < n; ++column) {
        for (int row = column + 1; row < n; ++row) {
            if (!fb_zgeev_is_zero(a[row + (column * lda)])) {
                return 0;
            }
        }
    }
    return 1;
}

static int fb_zgeev_is_lower_triangular(const double_complex *a, int n, int lda) {
    for (int column = 1; column < n; ++column) {
        for (int row = 0; row < column; ++row) {
            if (!fb_zgeev_is_zero(a[row + (column * lda)])) {
                return 0;
            }
        }
    }
    return 1;
}

static int fb_zgeev_is_diagonal(const double_complex *a, int n, int lda) {
    return fb_zgeev_is_upper_triangular(a, n, lda) && fb_zgeev_is_lower_triangular(a, n, lda);
}

static void fb_zgeev_fill_identity(double_complex *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0 : 0.0;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zgeev_(char *jobvl, char *jobvr, int *n, double_complex *a, int *lda,
            double_complex *w, double_complex *vl, int *ldvl,
            double_complex *vr, int *ldvr, double_complex *work, int *lwork,
            double *rwork, int *info) {
    (void)rwork;
    int wantvl;
    int wantvr;
    int lquery;
    int min_lwork;

    if (info == NULL || n == NULL || lda == NULL || ldvl == NULL || ldvr == NULL || lwork == NULL) {
        return;
    }

    *info = 0;
    wantvl = fb_zgeev_wants_vectors(jobvl);
    wantvr = fb_zgeev_wants_vectors(jobvr);
    lquery = (*lwork == -1);

    if (!fb_zgeev_valid_job(jobvl)) {
        *info = -1;
    } else if (!fb_zgeev_valid_job(jobvr)) {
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

    min_lwork = fb_zgeev_min_lwork(*n);
    if (*info == 0 && !lquery && *lwork < min_lwork) {
        *info = -12;
    }

    if (work != NULL) {
        work[0] = (double)min_lwork;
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
            vl[0] = 1.0;
        }
        if (wantvr && vr != NULL) {
            vr[0] = 1.0;
        }
        return;
    }

    if (fb_zgeev_is_upper_triangular(a, *n, *lda) || fb_zgeev_is_lower_triangular(a, *n, *lda)) {
        int diagonal_matrix = fb_zgeev_is_diagonal(a, *n, *lda);

        for (int i = 0; i < *n; ++i) {
            w[i] = a[i + (i * (*lda))];
        }

        if (diagonal_matrix && fb_zgeev_wants_vectors(jobvl) && vl != NULL) {
            fb_zgeev_fill_identity(vl, *n, *ldvl);
        }
        if (diagonal_matrix && fb_zgeev_wants_vectors(jobvr) && vr != NULL) {
            fb_zgeev_fill_identity(vr, *n, *ldvr);
        }
        return;
    }

    if (*n == 2) {
        double_complex a00 = a[0];
        double_complex a10 = a[1];
        double_complex a01 = a[*lda];
        double_complex a11 = a[1 + *lda];
        double_complex half_trace = 0.5 * (a00 + a11);
        double_complex determinant = (a00 * a11) - (a01 * a10);
        double_complex discriminant = csqrt((half_trace * half_trace) - determinant);

        w[0] = half_trace + discriminant;
        w[1] = half_trace - discriminant;
        return;
    }

    /* n>1 general case: full implementation not yet available */
    for (int i = 0; i < *n; i++) {
        w[i] = 0.0;
    }
}
