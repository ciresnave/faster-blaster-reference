/**
 * @file ztptrs.c
 * @brief Reference implementation of ZTPTRS (Complex double packed triangular solve)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztptrs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info) {
    int nn = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;

    int is_upper  = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');
    int do_conj   = (*trans == 'C' || *trans == 'c');
    int is_unit   = (*diag == 'U' || *diag == 'u');
    (void)do_conj;

    for (int j = 0; j < nrhs_val; j++) {
        double _Complex *bj = &b[j * ldb_val];
        if (is_upper) {
            if (is_notrans) {
                /* Upper, no-trans: back substitution */
                for (int i = nn - 1; i >= 0; i--) {
                    /* AP[i*(i+1)/2 + i] = A[i,i] */
                    if (!is_unit) {
                        double _Complex dval = ap[i * (i + 1) / 2 + i];
                        if (cabs(dval) == 0) { *info = i + 1; return; }
                        bj[i] /= dval;
                    }
                    for (int k = 0; k < i; k++) {
                        /* A[k,i] = AP[i*(i+1)/2 + k] */
                        bj[k] -= ap[i * (i + 1) / 2 + k] * bj[i];
                    }
                }
            } else {
                /* Upper, trans: forward substitution */
                for (int i = 0; i < nn; i++) {
                    double _Complex sum = bj[i];
                    for (int k = 0; k < i; k++) {
                        double _Complex aval = ap[i * (i + 1) / 2 + k];
                                double _Complex aval_conj = (*trans == 'C' || *trans == 'c') ? conj(aval) : aval;
                        sum -= aval_conj * bj[k];
                    }
                    if (!is_unit) {
                        double _Complex dval = ap[i * (i + 1) / 2 + i];
                        if (cabs(dval) == 0) { *info = i + 1; return; }
                        sum /= dval;
                    }
                    bj[i] = sum;
                }
            }
        } else {
            /* Lower packed: A[i,j] (i>=j) at AP[j*(2n-j-1)/2 + (i-j)] */
            if (is_notrans) {
                /* Lower, no-trans: forward substitution */
                int jc = 0;
                for (int i = 0; i < nn; i++) {
                    double _Complex sum = bj[i];
                    for (int k = 0; k < i; k++) {
                        /* A[i,k] = AP[k*(2n-k-1)/2 + (i-k)] */
                        int kc_ik = k * (2 * nn - k - 1) / 2 + (i - k);
                        double _Complex aval = ap[kc_ik];
                                double _Complex aval_conj = (*trans == 'C' || *trans == 'c') ? conj(aval) : aval;
                        sum -= aval_conj * bj[k];
                    }
                    if (!is_unit) {
                        double _Complex dval = ap[jc];
                        if (cabs(dval) == 0) { *info = i + 1; return; }
                        sum /= dval;
                    }
                    bj[i] = sum;
                    jc += nn - i;
                }
            } else {
                /* Lower, trans: back substitution */
                int jc = nn * (nn + 1) / 2 - 1; /* last element */
                for (int i = nn - 1; i >= 0; i--) {
                    /* jc = i*(2n-i-1)/2 current column start */
                    jc = i * (2 * nn - i - 1) / 2;
                    if (!is_unit) {
                        double _Complex dval = ap[jc];
                        if (cabs(dval) == 0) { *info = i + 1; return; }
                        bj[i] /= dval;
                    }
                    for (int k = i + 1; k < nn; k++) {
                        double _Complex aval = ap[jc + (k - i)];
                                double _Complex aval_conj = (*trans == 'C' || *trans == 'c') ? conj(aval) : aval;
                        bj[k] -= aval_conj * bj[i];
                    }
                }
            }
        }
    }
}



/* ztptrs: C alias for Fortran-convention ztptrs_ */
FBR_EXPORT void ztptrs(char *uplo, char *trans, char *diag,
    int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info) {
    ztptrs_(uplo, trans, diag, n, nrhs, ap, b, ldb, info);
}

