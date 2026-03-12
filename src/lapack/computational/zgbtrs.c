/* zgbtrs - Solve banded system using LU factorization (complex double) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL FBR_EXPORT void zgbtrs_(const char *trans, const int *n, const int *kl, const int *ku,
             const int *nrhs, const double _Complex *AB, const int *ldab,
             const int *ipiv, double _Complex *B, const int *ldb, int *info) {
    int nn = *n, kl_val = *kl, ku_val = *ku, nrhs_val = *nrhs;
    int ldab_val = *ldab, ldb_val = *ldb;
    int i, j, k, kp;
    double _Complex diag;
    int is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    int is_conj    = (trans[0] == 'C' || trans[0] == 'c');

    *info = 0;
    if (nn < 0)        { *info = -2;  return; }
    if (kl_val < 0)    { *info = -3;  return; }
    if (ku_val < 0)    { *info = -4;  return; }
    if (nrhs_val < 0)  { *info = -5;  return; }
    if (ldab_val < (2 * kl_val + ku_val + 1)) { *info = -7; return; }
    if (ldb_val < (nn > 1 ? nn : 1)) { *info = -10; return; }
    if (nn == 0 || nrhs_val == 0) return;

    /* Apply row interchanges */
    if (is_notrans) {
        for (i = 0; i < nn; i++) {
            kp = ipiv[i] - 1;
            if (kp != i) {
                for (j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val]  = B[kp + j * ldb_val];
                    B[kp + j * ldb_val] = tmp;
                }
            }
        }
    } else {
        for (i = nn - 1; i >= 0; i--) {
            kp = ipiv[i] - 1;
            if (kp != i) {
                for (j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val]  = B[kp + j * ldb_val];
                    B[kp + j * ldb_val] = tmp;
                }
            }
        }
    }

    if (is_notrans) {
        /* Solve L*y = b (forward substitution) */
        for (i = 0; i < nn; i++) {
            int i_start = (i > kl_val) ? (i - kl_val) : 0;
            for (j = 0; j < nrhs_val; j++) {
                for (k = i_start; k < i; k++) {
                    int band_idx = kl_val + ku_val + i - k;
                    B[i + j * ldb_val] -= AB[band_idx + k * ldab_val] * B[k + j * ldb_val];
                }
            }
        }
        /* Solve U*x = y (backward substitution) */
        for (i = nn - 1; i >= 0; i--) {
            int i_end = (i + ku_val < nn) ? (i + ku_val) : (nn - 1);
            diag = AB[kl_val + ku_val + i * ldab_val];
            for (j = 0; j < nrhs_val; j++) {
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl_val + ku_val + i - k;
                    if (band_idx >= 0)
                        B[i + j * ldb_val] -= AB[band_idx + k * ldab_val] * B[k + j * ldb_val];
                }
                B[i + j * ldb_val] /= diag;
            }
        }
    } else {
        /* Solve (U^T or U^H)*y = b (forward substitution) */
        for (i = 0; i < nn; i++) {
            int i_end = (i + ku_val < nn) ? (i + ku_val) : (nn - 1);
            diag = AB[kl_val + ku_val + i * ldab_val];
            if (is_conj) diag = conj(diag);
            for (j = 0; j < nrhs_val; j++) {
                B[i + j * ldb_val] /= diag;
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl_val + ku_val + i - k;
                    if (band_idx >= 0) {
                        double _Complex ab_val = AB[band_idx + k * ldab_val];
                        if (is_conj) ab_val = conj(ab_val);
                        B[k + j * ldb_val] -= ab_val * B[i + j * ldb_val];
                    }
                }
            }
        }
        /* Solve (L^T or L^H)*x = y (backward substitution) */
        for (i = nn - 1; i >= 0; i--) {
            int i_start = (i > kl_val) ? (i - kl_val) : 0;
            for (j = 0; j < nrhs_val; j++) {
                for (k = i_start; k < i; k++) {
                    int band_idx = kl_val + ku_val + i - k;
                    double _Complex ab_val = AB[band_idx + k * ldab_val];
                    if (is_conj) ab_val = conj(ab_val);
                    B[k + j * ldb_val] -= ab_val * B[i + j * ldb_val];
                }
            }
        }
    }
}

/* zgbtrs: no-underscore C alias for Fortran-convention zgbtrs_ */
FBR_EXPORT void zgbtrs(const char *trans, const int *n, const int *kl, const int *ku,
            const int *nrhs, const double _Complex *AB, const int *ldab,
            const int *ipiv, double _Complex *B, const int *ldb, int *info) {
    zgbtrs_(trans, n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb, info);
}
