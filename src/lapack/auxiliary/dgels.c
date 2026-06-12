/* dgels_ - Double-precision least squares via Householder QR */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dgels_(const char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b,
                                  int *ldb, double *work, int *lwork, int *info) {
    int i, j, k, ii, mm, nn, nrhs_, lda_, ldb_, lwork_, minmn, min_work;
    char trans_value;
    double alpha, norm, dot, beta, u1, sum;
    double tau_buf[512];
    double *tau;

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
            work[0] = (double)min_work;
        }
        return;
    }
    if (lwork_ < min_work) {
        *info = -10;
        return;
    }
    if (work != NULL && lwork_ > 0) {
        work[0] = (double)min_work;
    }
    if (mm == 0 || nn == 0 || nrhs_ == 0) {
        return;
    }
    if (minmn > 512) {
        *info = -99;
        return;
    }
    tau = tau_buf;

    /* Householder QR factorization.
     * At step k, form Householder reflector H = I - tau*v*v' where
     * v = [1; a[k+1:m, k]/u1] implicitly (v[0]=1, lower part stored in A).
     * tau = 2 / (v'v) = 2*u1^2 / (||u||^2) where u = [u1; a[k+1:m,k]].
     * After applying H, a[k,k] = alpha, a[k+1:m,k] = normalized v[1:].
     */
    for (k = 0; k < minmn; k++) {
        /* Compute ||a[k:m, k]|| */
        norm = 0.0;
        for (i = k; i < mm; i++) {
            norm += a[i + k * lda_] * a[i + k * lda_];
        }
        norm = sqrt(norm);
        if (norm < 1e-15) {
            tau[k] = 0.0;
            continue;
        }
        alpha = (a[k + k * lda_] >= 0.0) ? -norm : norm;
        u1 = a[k + k * lda_] - alpha; /* v[0] = u1 (unnormalized) */
        /* ||v||^2 = u1^2 + sum(a[k+1:m,k]^2) */
        beta = u1 * u1;
        for (i = k + 1; i < mm; i++) {
            beta += a[i + k * lda_] * a[i + k * lda_];
        }
        tau[k] = (beta > 1e-30) ? 2.0 * u1 * u1 / beta : 0.0;
        /* Normalize in-place: store v[1:]/u1 in a[k+1:m,k] */
        if (fabs(u1) > 1e-30) {
            for (i = k + 1; i < mm; i++) {
                a[i + k * lda_] /= u1;
            }
        }
        /* H*a[:,j] for j=k+1..n-1: dot = v[0]*a[k,j] + sum_{i>k} v[i]*a[i,j]
         * where v[0]=1 (normalized), v[i]=a[i,k] (already normalized) */
        a[k + k * lda_] = alpha; /* Store diagonal of R */
        for (j = k + 1; j < nn; j++) {
            dot = a[k + j * lda_]; /* v[0]=1 times a[k,j] */
            for (i = k + 1; i < mm; i++) {
                dot += a[i + k * lda_] * a[i + j * lda_];
            }
            dot *= tau[k];
            a[k + j * lda_] -= dot; /* v[0]=1 */
            for (i = k + 1; i < mm; i++) {
                a[i + j * lda_] -= a[i + k * lda_] * dot;
            }
        }
        /* H*b[:,j]: dot = v[0]*b[k,j] + sum_{i>k} v[i]*b[i,j] */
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

    /* Back-substitution: solve R*x = (Q'*b)[0:n] */
    for (j = 0; j < nrhs_; j++) {
        for (k = minmn - 1; k >= 0; k--) {
            sum = b[k + j * ldb_];
            for (ii = k + 1; ii < nn; ii++) {
                sum -= a[k + ii * lda_] * b[ii + j * ldb_];
            }
            b[k + j * ldb_] = (fabs(a[k + k * lda_]) > 1e-30) ? sum / a[k + k * lda_] : 0.0;
        }
    }
}
