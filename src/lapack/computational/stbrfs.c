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

static float stbrfs_matrix_entry(char uplo, char diag, const float *ab, int ldab, int kd, int row, int col) {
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

static float stbrfs_op_entry(char uplo, char trans, char diag, const float *ab, int ldab, int kd, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return stbrfs_matrix_entry(uplo, diag, ab, ldab, kd, row, col);
    }
    return stbrfs_matrix_entry(uplo, diag, ab, ldab, kd, col, row);
}

LAPACK_KERNEL FBR_EXPORT void stbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab,
                                      int *ldab, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr,
                                      float *work, int *iwork, int *info) {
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
    (void)iwork;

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
            float ax = 0.0F;
            float denom = fabsf(b[row + j * ldb_val]);

            for (int col = 0; col < nn; col++) {
                const float entry = stbrfs_op_entry(*uplo, *trans, *diag, ab, ldab_val, kd_val, row, col);

                ax += entry * x[col + j * ldx_val];
                denom += fabsf(entry) * fabsf(x[col + j * ldx_val]);
            }

            work[row] = b[row + j * ldb_val] - ax;
            float ratio = (denom > 0.0F) ? fabsf(work[row]) / denom : fabsf(work[row]);
            if (ratio > max_berr)
                max_berr = ratio;
        }
        berr[j] = max_berr;

        /* Solve for correction */
        char uplo_c = *uplo, trans_c = *trans, diag_c = *diag;
        int one = 1, linfo = 0;
        stbtrs_(&uplo_c, &trans_c, &diag_c, &nn, &kd_val, &one, ab, &ldab_val, work, &nn, &linfo);
        if (linfo != 0) {
            *info = linfo;
            return;
        }

        float dnorm = 0.0F, xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            float ad = fabsf(work[i]);
            x[i + j * ldx_val] += work[i];
            float ax = fabsf(x[i + j * ldx_val]);
            if (ad > dnorm)
                dnorm = ad;
            if (ax > xnorm)
                xnorm = ax;
        }
        ferr[j] = (xnorm > 0.0F) ? dnorm / xnorm : dnorm;
    }
}
