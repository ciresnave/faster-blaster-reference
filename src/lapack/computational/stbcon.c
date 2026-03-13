/**
 * @file stbcon.c
 * @brief Reference implementation of STBCON (Single banded triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void stbcon_(char *norm_ch, char *uplo, char *diag,
    int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info) {
    *info = 0;
    *rcond = 0;
    int nn = *n, kd_v = *kd, ldab_v = *ldab;
    (void)iwork; (void)work;
    if (nn <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    /* Compute norm */
    float anorm = 0;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            float cs = is_unit ? (float)1 : 0;
            if (is_upper) {
                for (int i = (j - kd_v > 0 ? j - kd_v : 0); i <= j; i++) {
                    if (!is_unit || i != j) cs += (float)fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }
            } else {
                for (int i = j; i <= (j + kd_v < nn - 1 ? j + kd_v : nn - 1); i++) {
                    if (!is_unit || i != j) cs += (float)fabs((double)ab[(i - j) + j * ldab_v]);
                }
            }
            if (cs > anorm) anorm = cs;
        }
    } else {
        for (int i = 0; i < nn; i++) {
            float rs = is_unit ? (float)1 : 0;
            if (is_upper) {
                for (int j = i; j <= (i + kd_v < nn - 1 ? i + kd_v : nn - 1); j++) {
                    if (!is_unit || i != j) rs += (float)fabs((double)ab[(kd_v + i - j) + j * ldab_v]);
                }
            } else {
                for (int j = (i - kd_v > 0 ? i - kd_v : 0); j <= i; j++) {
                    if (!is_unit || i != j) rs += (float)fabs((double)ab[(i - j) + j * ldab_v]);
                }
            }
            if (rs > anorm) anorm = rs;
        }
    }
    if (anorm == 0) return;

    /* Estimate ||A^{-1}||_1 by direct column solves */
    float ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float)1 : (float)0;
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {'N', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1, linfo = 0;
        stbtrs_(uplo_c, trans_c, diag_c, &nn, &kd_v, &one, ab, &ldab_v, work, &nn, &linfo);
        float xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (float)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (float)(1.0 / ((double)anorm * (double)ainv_norm)) : (float)0;
}

/* stbcon: C alias for Fortran-convention stbcon_ */
FBR_EXPORT void stbcon(char *norm_ch, char *uplo, char *diag,
    int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info) {
    stbcon_(norm_ch, uplo, diag, n, kd, ab, ldab, rcond, work, iwork, info);
}

