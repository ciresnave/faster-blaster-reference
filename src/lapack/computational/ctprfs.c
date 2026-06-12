/**
 * CTPRFS - Provide error bounds for complex single triangular packed system.
 * Computes forward error (ferr) and backward error (berr) for op(A)*X = B.
 */
#include <blas_reference.h>
#include <math.h>

extern void ctptrs_(char *, char *, char *, int *, int *, float _Complex *, float _Complex *, int *, int *);

LAPACK_KERNEL FBR_EXPORT void ctprfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap,
                                      float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr,
                                      float *berr, float _Complex *work, float *rwork, int *info) {
    int nn = *n, nrhs_val = *nrhs, ldb_val = *ldb, ldx_val = *ldx;
    *info = 0;
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nrhs_val < 0) {
        *info = -5;
        return;
    }
    if (ldb_val < (nn > 1 ? nn : 1)) {
        *info = -8;
        return;
    }
    if (ldx_val < (nn > 1 ? nn : 1)) {
        *info = -10;
        return;
    }
    (void)rwork;

    if (nn == 0 || nrhs_val == 0) {
        for (int j = 0; j < nrhs_val; j++) {
            ferr[j] = 0.0F;
            berr[j] = 0.0F;
        }
        return;
    }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');
    int is_conj = (*trans == 'C' || *trans == 'c');

    for (int j = 0; j < nrhs_val; j++) {
        /* Compute residual r = b - op(A)*x */
        for (int i = 0; i < nn; i++)
            work[i] = b[i + j * ldb_val];

        if (is_upper) {
            if (is_notrans) {
                for (int col = 0; col < nn; col++) {
                    float _Complex xval = x[col + j * ldx_val];
                    for (int row = 0; row <= col; row++)
                        work[row] -= ap[col * (col + 1) / 2 + row] * xval;
                }
            } else {
                for (int row = 0; row < nn; row++) {
                    float _Complex s = 0.0F;
                    int jc = row * (row + 1) / 2;
                    for (int col = 0; col <= row; col++) {
                        float _Complex aval = ap[jc + col];
                        if (is_conj)
                            aval = conjf(aval);
                        s += aval * x[col + j * ldx_val];
                    }
                    work[row] -= s;
                }
            }
        } else {
            if (is_notrans) {
                for (int col = 0; col < nn; col++) {
                    float _Complex xval = x[col + j * ldx_val];
                    int jc = col * (2 * nn - col + 1) / 2;
                    for (int row = col; row < nn; row++)
                        work[row] -= ap[jc + (row - col)] * xval;
                }
            } else {
                for (int row = 0; row < nn; row++) {
                    float _Complex s = 0.0F;
                    int jc = row * (2 * nn - row + 1) / 2;
                    for (int col = row; col < nn; col++) {
                        float _Complex aval = ap[jc + (col - row)];
                        if (is_conj)
                            aval = conjf(aval);
                        s += aval * x[col + j * ldx_val];
                    }
                    work[row] -= s;
                }
            }
        }

        float max_berr = 0.0F;
        for (int i = 0; i < nn; i++) {
            float denom = cabsf(b[i + j * ldb_val]);
            if (is_upper) {
                if (is_notrans) {
                    for (int col = i; col < nn; col++)
                        denom += cabsf(ap[col * (col + 1) / 2 + i]) * cabsf(x[col + j * ldx_val]);
                } else {
                    for (int col = 0; col <= i; col++)
                        denom += cabsf(ap[i * (i + 1) / 2 + col]) * cabsf(x[col + j * ldx_val]);
                }
            } else {
                if (is_notrans) {
                    for (int col = 0; col <= i; col++) {
                        int jc = col * (2 * nn - col + 1) / 2;
                        denom += cabsf(ap[jc + (i - col)]) * cabsf(x[col + j * ldx_val]);
                    }
                } else {
                    for (int col = i; col < nn; col++) {
                        int jc = i * (2 * nn - i + 1) / 2;
                        denom += cabsf(ap[jc + (col - i)]) * cabsf(x[col + j * ldx_val]);
                    }
                }
            }
            float ratio = (denom > 0.0F) ? cabsf(work[i]) / denom : cabsf(work[i]);
            if (ratio > max_berr)
                max_berr = ratio;
        }
        berr[j] = max_berr;

        char uplo_c = *uplo, trans_c = *trans, diag_c = *diag;
        int one = 1, linfo = 0;
        ctptrs_(&uplo_c, &trans_c, &diag_c, &nn, &one, ap, work, &nn, &linfo);
        if (linfo != 0) {
            *info = linfo;
            return;
        }

        float dnorm = 0.0F, xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            float ad = cabsf(work[i]);
            float ax = cabsf(x[i + j * ldx_val]);
            if (ad > dnorm)
                dnorm = ad;
            if (ax > xnorm)
                xnorm = ax;
        }
        ferr[j] = (xnorm > 0.0F) ? dnorm / xnorm : dnorm;
    }
}
