/**
 * STBRFS - Provide error bounds for triangular banded system solution.
 * Computes forward error (ferr) and backward error (berr) for op(A)*X = B
 * where A is in banded triangular storage.
 *
 * Banded storage: AB(i-j+kd, j) for upper, AB(i-j, j) for lower
 * Column-major: ab[row + col * ldab]
 */
#include <blas_reference.h>
#include <math.h>

extern void stbtrs_(char *, char *, char *, int *, int *, int *, float *, int *, float *, int *, int *);

LAPACK_KERNEL FBR_EXPORT void stbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab,
                                      int *ldab, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr,
                                      float *work, int *iwork, int *info) {
    int nn = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab;
    int ldb_val = *ldb, ldx_val = *ldx;
    *info = 0;
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (kd_val < 0) {
        *info = -5;
        return;
    }
    if (nrhs_val < 0) {
        *info = -6;
        return;
    }
    (void)iwork;

    if (nn == 0 || nrhs_val == 0) {
        for (int j = 0; j < nrhs_val; j++) {
            ferr[j] = 0.0F;
            berr[j] = 0.0F;
        }
        return;
    }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');

    for (int j = 0; j < nrhs_val; j++) {
        /* Compute residual r = b - op(A)*x */
        for (int i = 0; i < nn; i++)
            work[i] = b[i + j * ldb_val];

        /* Multiply op(A)*x and subtract from b */
        for (int col = 0; col < nn; col++) {
            int rmin, rmax;
            if (is_upper) {
                if (is_notrans) {
                    rmin = (col - kd_val > 0) ? col - kd_val : 0;
                    rmax = col;
                } else {
                    rmin = col;
                    rmax = (col + kd_val < nn - 1) ? col + kd_val : nn - 1;
                }
            } else {
                if (is_notrans) {
                    rmin = col;
                    rmax = (col + kd_val < nn - 1) ? col + kd_val : nn - 1;
                } else {
                    rmin = (col - kd_val > 0) ? col - kd_val : 0;
                    rmax = col;
                }
            }
            float xval = x[col + j * ldx_val];
            for (int row = rmin; row <= rmax; row++) {
                int band_row;
                if (is_upper) {
                    if (is_notrans)
                        band_row = kd_val + row - col;
                    else
                        band_row = kd_val + col - row;
                } else {
                    if (is_notrans)
                        band_row = row - col;
                    else
                        band_row = col - row;
                }
                work[row] -= ab[band_row + col * ldab_val] * xval;
            }
        }

        /* berr */
        float max_berr = 0.0F;
        for (int i = 0; i < nn; i++) {
            float denom = fabsf(b[i + j * ldb_val]);
            /* Add |A(i,:)| * |x| */
            for (int col = 0; col < nn; col++) {
                int diff = i - col;
                int in_band;
                if (is_upper) {
                    in_band = is_notrans ? (diff >= -kd_val && diff <= 0) : (diff >= 0 && diff <= kd_val);
                } else {
                    in_band = is_notrans ? (diff >= 0 && diff <= kd_val) : (diff >= -kd_val && diff <= 0);
                }
                if (in_band) {
                    int band_row;
                    if (is_upper) {
                        band_row = is_notrans ? kd_val + i - col : kd_val + col - i;
                    } else {
                        band_row = is_notrans ? i - col : col - i;
                    }
                    denom += fabsf(ab[band_row + col * ldab_val]) * fabsf(x[col + j * ldx_val]);
                }
            }
            float ratio = (denom > 0.0F) ? fabsf(work[i]) / denom : fabsf(work[i]);
            if (ratio > max_berr)
                max_berr = ratio;
        }
        berr[j] = max_berr;

        /* Solve for correction */
        char uplo_c = *uplo, trans_c = *trans, diag_c = *diag;
        int one = 1, linfo = 0;
        stbtrs_(&uplo_c, &trans_c, &diag_c, &nn, &kd_val, &one, ab, &ldab_val, work, &nn, &linfo);

        float dnorm = 0.0F, xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            float ad = fabsf(work[i]);
            float ax = fabsf(x[i + j * ldx_val]);
            if (ad > dnorm)
                dnorm = ad;
            if (ax > xnorm)
                xnorm = ax;
        }
        ferr[j] = (xnorm > 0.0F) ? dnorm / xnorm : dnorm;
    }
}
