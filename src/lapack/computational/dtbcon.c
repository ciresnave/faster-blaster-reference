/**
 * @file dtbcon.c
 * @brief Reference implementation of DTBCON (Double banded triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dtbcon_(char *norm_ch, char *uplo, char *diag,
    int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info) {
    int nn;
    int kd_v;
    int ldab_v;
    int is_upper;
    int is_unit;
    int use_one;

    if (!norm_ch || !uplo || !diag || !n || !kd || !ldab || !rcond || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0;
    if (*norm_ch != '1' && *norm_ch != 'O' && *norm_ch != 'o' && *norm_ch != 'I' && *norm_ch != 'i') {
        *info = -1;
        return;
    }
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -2;
        return;
    }
    if (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u') {
        *info = -3;
        return;
    }

    nn = *n;
    kd_v = *kd;
    ldab_v = *ldab;
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (kd_v < 0) {
        *info = -5;
        return;
    }
    if (ldab_v < kd_v + 1) {
        *info = -7;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }

    (void)iwork;
    is_upper = (*uplo == 'U' || *uplo == 'u');
    is_unit = (*diag == 'U' || *diag == 'u');
    use_one = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    /* Compute norm */
    double anorm = 0;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            double cs = is_unit ? (double)1 : 0;
            if (is_upper) {
                for (int i = (j - kd_v > 0 ? j - kd_v : 0); i <= j; i++) {
                    if (!is_unit || i != j) cs += (double)fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }
            } else {
                for (int i = j; i <= (j + kd_v < nn - 1 ? j + kd_v : nn - 1); i++) {
                    if (!is_unit || i != j) cs += (double)fabs((double)ab[(i - j) + j * ldab_v]);
                }
            }
            if (cs > anorm) anorm = cs;
        }
    } else {
        for (int i = 0; i < nn; i++) {
            double rs = is_unit ? (double)1 : 0;
            if (is_upper) {
                for (int j = i; j <= (i + kd_v < nn - 1 ? i + kd_v : nn - 1); j++) {
                    if (!is_unit || i != j) rs += (double)fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }
            } else {
                for (int j = (i - kd_v > 0 ? i - kd_v : 0); j <= i; j++) {
                    if (!is_unit || i != j) rs += (double)fabs((double)ab[(i - j) + j * ldab_v]);
                }
            }
            if (rs > anorm) anorm = rs;
        }
    }
    if (anorm == 0) return;

    /* Estimate ||A^{-1}||_1 by direct column solves */
    double ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (double)1 : (double)0;
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {'N', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1, linfo = 0;
        dtbtrs_(uplo_c, trans_c, diag_c, &nn, &kd_v, &one, ab, &ldab_v, work, &nn, &linfo);
        double xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (double)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (double)(1.0 / ((double)anorm * (double)ainv_norm)) : (double)0;
}

