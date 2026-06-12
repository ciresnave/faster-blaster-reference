/* sgels_ - Single-precision least squares via Householder QR */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void sgels_(const char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb,
                                  float *work, int *lwork, int *info) {
    int i, j, k, ii, mm, nn, nrhs_, lda_, ldb_, lwork_, minmn, min_work;
    char trans_value;
    float alpha, norm, dot, beta, u1, sum;
    float tau_buf[512];
    float *tau;

    *info = 0;
    trans_value = (trans != NULL) ? *trans : '\0';
    mm = *m;
    nn = *n;
    nrhs_ = *nrhs;
    lda_ = *lda;
    ldb_ = *ldb;
    lwork_ = *lwork;
    minmn = (mm < nn) ? mm : nn;
    min_work = minmn + ((minmn > nrhs_) ? minmn : nrhs_);
    if (min_work < 1) {
        min_work = 1;
    }

    if (trans_value != 'N' && trans_value != 'n' && trans_value != 'T' && trans_value != 't') {
        *info = -1;
        return;
    }
    if (mm < 0) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (nrhs_ < 0) {
        *info = -4;
        return;
    }
    if (lda_ < ((mm > 1) ? mm : 1)) {
        *info = -6;
        return;
    }
    if (ldb_ < (((mm > nn) ? mm : nn) > 1 ? ((mm > nn) ? mm : nn) : 1)) {
        *info = -8;
        return;
    }
    if (lwork_ == -1) {
        if (work != NULL) {
            work[0] = (float)min_work;
        }
        return;
    }
    if (lwork_ < min_work) {
        *info = -10;
        return;
    }
    if (work != NULL && lwork_ > 0) {
        work[0] = (float)min_work;
    }
    if (mm == 0 || nn == 0 || nrhs_ == 0) {
        return;
    }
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
