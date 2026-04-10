/**
 * CTBRFS - Provide error bounds for complex float triangular banded system.
 */
#include <blas_reference.h>
#include <math.h>

extern void ctbtrs_(char *, char *, char *, int *, int *, int *, float _Complex *, int *, float _Complex *, int *,
                    int *);

static float cabsf_local(float _Complex z) {
    return sqrtf(__real__ z * __real__ z + __imag__ z * __imag__ z);
}

LAPACK_KERNEL FBR_EXPORT void ctbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs,
                                      float _Complex *ab, int *ldab, float _Complex *b, int *ldb, float _Complex *x,
                                      int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork,
                                      int *info) {
    int nn = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab;
    int ldb_val = *ldb, ldx_val = *ldx;
    *info = 0;
    (void)rwork;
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
        for (int i = 0; i < nn; i++)
            work[i] = b[i + j * ldb_val];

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
            float _Complex xval = x[col + j * ldx_val];
            if (*trans == 'C' || *trans == 'c') {
                for (int row = rmin; row <= rmax; row++) {
                    int band_row;
                    if (is_upper)
                        band_row = kd_val + col - row;
                    else
                        band_row = row - col;
                    work[row] -= conjf(ab[band_row + col * ldab_val]) * xval;
                }
            } else {
                for (int row = rmin; row <= rmax; row++) {
                    int band_row;
                    if (is_upper)
                        band_row = is_notrans ? kd_val + row - col : kd_val + col - row;
                    else
                        band_row = is_notrans ? row - col : col - row;
                    work[row] -= ab[band_row + col * ldab_val] * xval;
                }
            }
        }

        float max_berr = 0.0F;
        for (int i = 0; i < nn; i++) {
            float denom = cabsf_local(b[i + j * ldb_val]);
            for (int col = 0; col < nn; col++) {
                int diff = i - col;
                int in_band;
                if (is_upper)
                    in_band = is_notrans ? (diff >= -kd_val && diff <= 0) : (diff >= 0 && diff <= kd_val);
                else
                    in_band = is_notrans ? (diff >= 0 && diff <= kd_val) : (diff >= -kd_val && diff <= 0);
                if (in_band) {
                    int band_row;
                    if (is_upper)
                        band_row = is_notrans ? kd_val + i - col : kd_val + col - i;
                    else
                        band_row = is_notrans ? i - col : col - i;
                    denom += cabsf_local(ab[band_row + col * ldab_val]) * cabsf_local(x[col + j * ldx_val]);
                }
            }
            float ratio = (denom > 0.0F) ? cabsf_local(work[i]) / denom : cabsf_local(work[i]);
            if (ratio > max_berr)
                max_berr = ratio;
        }
        berr[j] = max_berr;

        char uplo_c = *uplo, trans_c = *trans, diag_c = *diag;
        int one = 1, linfo = 0;
        ctbtrs_(&uplo_c, &trans_c, &diag_c, &nn, &kd_val, &one, ab, &ldab_val, work, &nn, &linfo);

        float dnorm = 0.0F, xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            float ad = cabsf_local(work[i]);
            float ax = cabsf_local(x[i + j * ldx_val]);
            if (ad > dnorm)
                dnorm = ad;
            if (ax > xnorm)
                xnorm = ax;
        }
        ferr[j] = (xnorm > 0.0F) ? dnorm / xnorm : dnorm;
    }
}
