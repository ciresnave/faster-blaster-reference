/**
 * @file ztrcon.c
 * @brief Reference implementation of ZTRCON (Complex double triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_KERNEL FBR_EXPORT void ztrcon_(const char *norm_ch, const char *uplo, const char *diag, int *n,
                                      const double _Complex *a, int *lda, double *rcond, double _Complex *work,
                                      double *rwork, int *info) {
    int nn = *n, lda_v = *lda;
    *info = 0;
    *rcond = 0;
    if (!(*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o' || *norm_ch == 'I' || *norm_ch == 'i')) {
        *info = -1;
        return;
    }
    if (!(*uplo == 'U' || *uplo == 'u' || *uplo == 'L' || *uplo == 'l')) {
        *info = -2;
        return;
    }
    if (!(*diag == 'U' || *diag == 'u' || *diag == 'N' || *diag == 'n')) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (lda_v < ((nn > 1) ? nn : 1)) {
        *info = -6;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    (void)rwork;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    double anorm = 0;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            double cs = 0;
            int i_lo = is_upper ? 0 : j;
            int i_hi = is_upper ? j : nn - 1;
            if (is_unit) cs += (double)1;
            for (int i = i_lo; i <= i_hi; i++) {
                if (!is_unit || i != j) cs += (double)cabs(a[i + j * lda_v]);
            }
            if (cs > anorm) anorm = cs;
        }
    } else {
        for (int i = 0; i < nn; i++) {
            double rs = 0;
            int j_lo = is_upper ? i : 0;
            int j_hi = is_upper ? nn - 1 : i;
            if (is_unit) rs += (double)1;
            for (int j = j_lo; j <= j_hi; j++) {
                if (!is_unit || i != j) rs += (double)cabs(a[i + j * lda_v]);
            }
            if (rs > anorm) anorm = rs;
        }
    }
    if (anorm == 0) return;

    double ainv_norm = 0;
    double _Complex *x = work;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) x[i] = (i == col) ? (double _Complex)1 : (double _Complex)0;
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {use_one ? 'N' : 'C', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1;
        int linfo = 0;
        ztrtrs_(uplo_c, trans_c, diag_c, &nn, &one, a, &lda_v, x, &nn, &linfo);
        if (linfo != 0) {
            *rcond = 0;
            return;
        }
        double xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (double)cabs(x[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (double)(1.0 / ((double)anorm * (double)ainv_norm)) : (double)0;
}
