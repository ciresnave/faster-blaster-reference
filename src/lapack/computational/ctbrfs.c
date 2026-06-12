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

static float _Complex ctbrfs_matrix_entry(char uplo, char diag, const float _Complex *ab, int ldab, int kd, int row,
                                          int col) {
    if (row == col && (diag == 'U' || diag == 'u')) {
        return 1.0F;
    }
    if (uplo == 'U' || uplo == 'u') {
        if (row > col || (col - row) > kd) {
            return 0.0F;
        }
        return ab[(kd + row - col) + col * ldab];
    }
    if (row < col || (row - col) > kd) {
        return 0.0F;
    }
    return ab[(row - col) + col * ldab];
}

static float _Complex ctbrfs_op_entry(char uplo, char trans, char diag, const float _Complex *ab, int ldab, int kd,
                                      int row, int col) {
    float _Complex entry;

    if (trans == 'N' || trans == 'n') {
        return ctbrfs_matrix_entry(uplo, diag, ab, ldab, kd, row, col);
    }

    entry = ctbrfs_matrix_entry(uplo, diag, ab, ldab, kd, col, row);
    if (trans == 'C' || trans == 'c') {
        return conjf(entry);
    }
    return entry;
}

LAPACK_KERNEL FBR_EXPORT void ctbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs,
                                      float _Complex *ab, int *ldab, float _Complex *b, int *ldb, float _Complex *x,
                                      int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork,
                                      int *info) {
    int nn;
    int kd_val;
    int nrhs_val;
    int ldab_val;
    int ldb_val;
    int ldx_val;

    if (!uplo || !trans || !diag || !n || !kd || !nrhs || !ldab || !ldb || !ldx || !ferr || !berr || !info) {
        return;
    }

    *info = 0;
    (void)rwork;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c') {
        *info = -2;
        return;
    }
    if (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u') {
        *info = -3;
        return;
    }

    nn = *n;
    kd_val = *kd;
    nrhs_val = *nrhs;
    ldab_val = *ldab;
    ldb_val = *ldb;
    ldx_val = *ldx;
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
    if (ldab_val < kd_val + 1) {
        *info = -8;
        return;
    }
    if (ldb_val < (nn > 0 ? nn : 1)) {
        *info = -10;
        return;
    }
    if (ldx_val < (nn > 0 ? nn : 1)) {
        *info = -12;
        return;
    }

    if (nn == 0 || nrhs_val == 0) {
        for (int j = 0; j < nrhs_val; j++) {
            ferr[j] = 0.0F;
            berr[j] = 0.0F;
        }
        return;
    }

    for (int j = 0; j < nrhs_val; j++) {
        float max_berr = 0.0F;
        for (int row = 0; row < nn; row++) {
            float _Complex ax = 0.0F;
            float denom = cabsf_local(b[row + j * ldb_val]);

            for (int col = 0; col < nn; col++) {
                const float _Complex entry = ctbrfs_op_entry(*uplo, *trans, *diag, ab, ldab_val, kd_val, row, col);

                ax += entry * x[col + j * ldx_val];
                denom += cabsf_local(entry) * cabsf_local(x[col + j * ldx_val]);
            }

            work[row] = b[row + j * ldb_val] - ax;
            float ratio = (denom > 0.0F) ? cabsf_local(work[row]) / denom : cabsf_local(work[row]);
            if (ratio > max_berr)
                max_berr = ratio;
        }
        berr[j] = max_berr;

        char uplo_c = *uplo, trans_c = *trans, diag_c = *diag;
        int one = 1, linfo = 0;
        ctbtrs_(&uplo_c, &trans_c, &diag_c, &nn, &kd_val, &one, ab, &ldab_val, work, &nn, &linfo);
        if (linfo != 0) {
            *info = linfo;
            return;
        }

        float dnorm = 0.0F, xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            float ad = cabsf_local(work[i]);
            x[i + j * ldx_val] += work[i];
            float ax = cabsf_local(x[i + j * ldx_val]);
            if (ad > dnorm)
                dnorm = ad;
            if (ax > xnorm)
                xnorm = ax;
        }
        ferr[j] = (xnorm > 0.0F) ? dnorm / xnorm : dnorm;
    }
}
