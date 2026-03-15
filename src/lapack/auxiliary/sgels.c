/* sgels_ - Single-precision least squares via Householder QR */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
                       int *lwork, int *info) {
    int i, j, k, ii, mm, nn, nrhs_, lda_, ldb_, minmn;
    float alpha, norm, dot, beta, u1, sum;
    float tau_buf[512];
    float *tau;
    (void)trans;
    (void)work;
    (void)lwork;

    *info = 0;
    mm = *m;
    nn = *n;
    nrhs_ = *nrhs;
    lda_ = *lda;
    ldb_ = *ldb;
    if (mm < 0 || nn < 0) {
        *info = -2;
        return;
    }
    minmn = (mm < nn) ? mm : nn;
    if (minmn > 512) {
        *info = -99;
        return;
    }
    tau = tau_buf;

    for (k = 0; k < minmn; k++) {
        norm = 0.0f;
        for (i = k; i < mm; i++) {
            norm += a[i + k * lda_] * a[i + k * lda_];
        }
        norm = sqrtf(norm);
        if (norm < 1e-7f) {
            tau[k] = 0.0f;
            continue;
        }
        alpha = (a[k + k * lda_] >= 0.0f) ? -norm : norm;
        u1 = a[k + k * lda_] - alpha;
        beta = u1 * u1;
        for (i = k + 1; i < mm; i++) {
            beta += a[i + k * lda_] * a[i + k * lda_];
        }
        tau[k] = (beta > 1e-20f) ? 2.0f * u1 * u1 / beta : 0.0f;
        if (fabsf(u1) > 1e-20f) {
            for (i = k + 1; i < mm; i++) {
                a[i + k * lda_] /= u1;
            }
        }
        a[k + k * lda_] = alpha;
        for (j = k + 1; j < nn; j++) {
            dot = a[k + j * lda_]; /* v[0]=1 */
            for (i = k + 1; i < mm; i++) {
                dot += a[i + k * lda_] * a[i + j * lda_];
            }
            dot *= tau[k];
            a[k + j * lda_] -= dot;
            for (i = k + 1; i < mm; i++) {
                a[i + j * lda_] -= a[i + k * lda_] * dot;
            }
        }
        for (j = 0; j < nrhs_; j++) {
            dot = b[k + j * ldb_]; /* v[0]=1 */
            for (i = k + 1; i < mm; i++) {
                dot += a[i + k * lda_] * b[i + j * ldb_];
            }
            dot *= tau[k];
            b[k + j * ldb_] -= dot;
            for (i = k + 1; i < mm; i++) {
                b[i + j * ldb_] -= a[i + k * lda_] * dot;
            }
        }
    }

    for (j = 0; j < nrhs_; j++) {
        for (k = minmn - 1; k >= 0; k--) {
            sum = b[k + j * ldb_];
            for (ii = k + 1; ii < nn; ii++) {
                sum -= a[k + ii * lda_] * b[ii + j * ldb_];
            }
            b[k + j * ldb_] = (fabsf(a[k + k * lda_]) > 1e-20f) ? sum / a[k + k * lda_] : 0.0f;
        }
    }
}

/* sgels: no-underscore C alias for Fortran-convention sgels_ */
FBR_EXPORT void sgels(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
                       int *lwork, int *info) {
    sgels_(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info);
}
