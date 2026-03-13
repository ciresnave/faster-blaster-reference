/**
 * @file stpcon.c
 * @brief Reference implementation of STPCON (Single packed triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void stpcon_(char *norm_ch, char *uplo, char *diag,
    int *n, float *ap, float *rcond, float *work, int *iwork, int *info) {
    *info = 0;
    *rcond = 0;
    int nn = *n;
    (void)iwork; (void)work;
    if (nn <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    float anorm = 0;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            float cs = is_unit ? (float)1 : 0;
            if (is_upper) {
                for (int i = 0; i <= j; i++) {
                    if (!is_unit || i != j) cs += (float)fabs((double)ap[j * (j + 1) / 2 + i]);
                }
            } else {
                int jc = j * (2 * nn - j - 1) / 2;
                for (int i = j; i < nn; i++) {
                    if (!is_unit || i != j) cs += (float)fabs((double)ap[jc + (i - j)]);
                }
            }
            if (cs > anorm) anorm = cs;
        }
    } else {
        for (int i = 0; i < nn; i++) {
            float rs = is_unit ? (float)1 : 0;
            if (is_upper) {
                for (int j = i; j < nn; j++) {
                    if (!is_unit || i != j) rs += (float)fabs((double)ap[j * (j + 1) / 2 + i]);
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    int jc = j * (2 * nn - j - 1) / 2;
                    if (!is_unit || i != j) rs += (float)fabs((double)ap[jc + (i - j)]);
                }
            }
            if (rs > anorm) anorm = rs;
        }
    }
    if (anorm == 0) return;

    float ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float)1 : (float)0;
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {'N', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1, linfo = 0;
        stptrs_(uplo_c, trans_c, diag_c, &nn, &one, ap, work, &nn, &linfo);
        float xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (float)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (float)(1.0 / ((double)anorm * (double)ainv_norm)) : (float)0;
}

/* stpcon: C alias for Fortran-convention stpcon_ */
FBR_EXPORT void stpcon(char *norm_ch, char *uplo, char *diag,
    int *n, float *ap, float *rcond, float *work, int *iwork, int *info) {
    stpcon_(norm_ch, uplo, diag, n, ap, rcond, work, iwork, info);
}

