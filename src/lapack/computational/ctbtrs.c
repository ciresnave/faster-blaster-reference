/**
 * @file ctbtrs.c
 * @brief Reference implementation of CTBTRS (Complex single banded triangular solve)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void ctbtrs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info) {
    int nn;
    int kd_val;
    int nrhs_val;
    int ldab_val;
    int ldb_val;

    if (!uplo || !trans || !diag || !n || !kd || !nrhs || !ldab || !ldb || !info) {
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
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (kd_val < 0) { *info = -5; return; }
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
    if (nn <= 0 || nrhs_val <= 0)
        return;

    int is_upper  = (*uplo == 'U' || *uplo == 'u');
    int is_notrans = (*trans == 'N' || *trans == 'n');
    int is_unit   = (*diag == 'U' || *diag == 'u');

    for (int j = 0; j < nrhs_val; j++) {
        float _Complex *bj = &b[j * ldb_val];

        if (is_upper) {
            if (is_notrans) {
                /* Upper, no-trans: back substitution column-by-column */
                for (int i = nn - 1; i >= 0; i--) {
                    if (!is_unit) {
                        float _Complex dval = ab[kd_val + (long)i * ldab_val];
                        if (cabsf(dval) == 0) { *info = i + 1; return; }
                        bj[i] /= dval;
                    }
                    int imin = (i - kd_val > 0) ? i - kd_val : 0;
                    for (int k = imin; k < i; k++) {
                        /* A[k,i] = ab[kd + k - i + i*ldab] */
                        bj[k] -= ab[(kd_val + k - i) + (long)i * ldab_val] * bj[i];
                    }
                }
            } else {
                /* Upper, trans/conj-trans: forward substitution */
                for (int i = 0; i < nn; i++) {
                    float _Complex sum = bj[i];
                    int imax = (i + kd_val < nn - 1) ? i + kd_val : nn - 1;
                    for (int k = i - 1; k >= (i - kd_val > 0 ? i - kd_val : 0); k--) {
                        float _Complex aval = ab[(kd_val + k - i) + (long)i * ldab_val];
                                float _Complex aval_conj = (*trans == 'C' || *trans == 'c') ? conjf(aval) : aval;
                        sum -= aval_conj * bj[k];
                    }
                    (void)imax;
                    if (!is_unit) {
                        float _Complex dval = ab[kd_val + (long)i * ldab_val];
                        if (cabsf(dval) == 0) { *info = i + 1; return; }
                        sum /= ((*trans == 'C' || *trans == 'c') ? conjf(dval) : dval);
                    }
                    bj[i] = sum;
                }
            }
        } else {
            if (is_notrans) {
                /* Lower, no-trans: forward substitution */
                for (int i = 0; i < nn; i++) {
                    if (!is_unit) {
                        float _Complex dval = ab[(long)i * ldab_val]; /* row offset 0 = diagonal */
                        if (cabsf(dval) == 0) { *info = i + 1; return; }
                        bj[i] /= dval;
                    }
                    int imax = (i + kd_val < nn - 1) ? i + kd_val : nn - 1;
                    for (int k = i + 1; k <= imax; k++) {
                        /* A[k,i] = ab[k-i + i*ldab] for lower */
                        bj[k] -= ab[(k - i) + (long)i * ldab_val] * bj[i];
                    }
                }
            } else {
                /* Lower, trans/conj-trans: back substitution */
                for (int i = nn - 1; i >= 0; i--) {
                    float _Complex sum = bj[i];
                    int imin = (i - kd_val > 0) ? i - kd_val : 0;
                    for (int k = i + 1; k <= (i + kd_val < nn - 1 ? i + kd_val : nn - 1); k++) {
                        float _Complex aval = ab[(k - i) + (long)i * ldab_val];
                                float _Complex aval_conj = (*trans == 'C' || *trans == 'c') ? conjf(aval) : aval;
                        sum -= aval_conj * bj[k];
                    }
                    (void)imin;
                    if (!is_unit) {
                        float _Complex dval = ab[(long)i * ldab_val];
                        if (cabsf(dval) == 0) { *info = i + 1; return; }
                        sum /= ((*trans == 'C' || *trans == 'c') ? conjf(dval) : dval);
                    }
                    bj[i] = sum;
                }
            }
        }
    }
}
