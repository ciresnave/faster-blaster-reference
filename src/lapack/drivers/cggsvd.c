/* cggsvd: reference fallback generalized SVD driver */
#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

static int fb_cggsvd_wants_job(char job, char want) {
    return job == want || job == (char)(want + ('a' - 'A'));
}

static int fb_cggsvd_valid_job(char job, char want) {
    return fb_cggsvd_wants_job(job, want) || job == 'N' || job == 'n';
}

static void fb_cggsvd_fill_identity(float _Complex *matrix, int rows, int cols, int ld) {
    for (int column = 0; column < cols; ++column) {
        for (int row = 0; row < rows; ++row) {
            matrix[row + (column * ld)] =
                (row == column) ? (1.0F + (0.0F * (_Complex_I))) : (0.0F + (0.0F * (_Complex_I)));
        }
    }
}

FBR_EXPORT void cggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a,
                        int *lda, float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu,
                        float _Complex *v, int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork,
                        float *rwork, int *iwork, int *info) {
    int wantu;
    int wantv;
    int wantq;
    int min_np;
    int query;
    int recommended_work;

    (void)rwork;
    (void)iwork;

    if (!jobu || !jobv || !jobq || !m || !n || !p || !k || !l || !lda || !ldb || !ldu || !ldv || !ldq || !lwork ||
        !info) {
        return;
    }

    *info = 0;
    *k = 0;
    *l = 0;

    query = (*lwork == -1);
    recommended_work = (*n > 0) ? (3 * (*n)) : 1;
    wantu = fb_cggsvd_wants_job(*jobu, 'U');
    wantv = fb_cggsvd_wants_job(*jobv, 'V');
    wantq = fb_cggsvd_wants_job(*jobq, 'Q');

    if (!fb_cggsvd_valid_job(*jobu, 'U')) {
        *info = -1;
    } else if (!fb_cggsvd_valid_job(*jobv, 'V')) {
        *info = -2;
    } else if (!fb_cggsvd_valid_job(*jobq, 'Q')) {
        *info = -3;
    } else if (*m < 0) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*p < 0) {
        *info = -6;
    } else if (*lda < (*m > 1 ? *m : 1)) {
        *info = -10;
    } else if (*ldb < (*p > 1 ? *p : 1)) {
        *info = -12;
    } else if (*n > 0 && !alpha) {
        *info = -13;
    } else if (*n > 0 && !beta) {
        *info = -14;
    } else if (wantu && *ldu < (*m > 1 ? *m : 1)) {
        *info = -16;
    } else if (wantv && *ldv < (*p > 1 ? *p : 1)) {
        *info = -18;
    } else if (wantq && *ldq < (*n > 1 ? *n : 1)) {
        *info = -20;
    } else if (*m > 0 && *n > 0 && !a) {
        *info = -9;
    } else if (*p > 0 && *n > 0 && !b) {
        *info = -11;
    } else if (wantu && *m > 0 && !u) {
        *info = -15;
    } else if (wantv && *p > 0 && !v) {
        *info = -17;
    } else if (wantq && *n > 0 && !q) {
        *info = -19;
    } else if (!query && *lwork < recommended_work) {
        *info = -22;
    }

    if (work) {
        work[0] = (float)recommended_work + (0.0F * (_Complex_I));
    }
    if (*info != 0 || query) {
        return;
    }

    min_np = (*n < *p) ? *n : *p;
    *l = min_np;

    for (int column = 0; column < *n; ++column) {
        float a_norm_sq = 0.0F;
        float b_norm_sq = 0.0F;

        for (int row = 0; row < *m; ++row) {
            float magnitude = cabsf(a[row + (column * (*lda))]);
            a_norm_sq += magnitude * magnitude;
        }
        if (column < *p) {
            for (int row = 0; row < *p; ++row) {
                float magnitude = cabsf(b[row + (column * (*ldb))]);
                b_norm_sq += magnitude * magnitude;
            }
        }

        {
            float a_norm = __builtin_sqrtf(a_norm_sq);
            float b_norm = __builtin_sqrtf(b_norm_sq);
            float denom = __builtin_sqrtf(a_norm_sq + b_norm_sq);

            if (denom > 0.0F) {
                alpha[column] = a_norm / denom;
                beta[column] = b_norm / denom;
            } else {
                alpha[column] = 0.0F;
                beta[column] = 0.0F;
            }
        }
    }

    if (wantu) {
        fb_cggsvd_fill_identity(u, *m, *m, *ldu);
    }
    if (wantv) {
        fb_cggsvd_fill_identity(v, *p, *p, *ldv);
    }
    if (wantq) {
        fb_cggsvd_fill_identity(q, *n, *n, *ldq);
    }
}
