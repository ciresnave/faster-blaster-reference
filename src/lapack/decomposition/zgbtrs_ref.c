/* zgbtrs_ref - Solve banded system using LU factorization (complex double precision)
 * Identical algorithm to cgbtrs_ref but for double complex.
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL int zgbtrs_ref(char trans, int n, int kl, int ku, int nrhs,
                              const double _Complex *AB, int ldab, const int *ipiv,
                              double _Complex *B, int ldb) {
    int i, j, k, kp;
    double _Complex tmp;
    double _Complex diag, elem;
    int is_notrans   = (trans == 'N' || trans == 'n');
    int is_conjtrans = (trans == 'C' || trans == 'c');

    /* Error checking */
    if (n < 0) return -2;
    if (kl < 0) return -3;
    if (ku < 0) return -4;
    if (nrhs < 0) return -5;
    if (ldab < (2 * kl + ku + 1)) return -7;
    if (ldb < (n > 1 ? n : 1)) return -10;
    if (n == 0 || nrhs == 0) return 0;

    /* Apply row interchanges */
    if (is_notrans) {
        for (i = 0; i < n; i++) {
            kp = ipiv[i] - 1;
            if (kp != i) {
                for (j = 0; j < nrhs; j++) {
                    tmp = B[i + j * ldb];
                    B[i + j * ldb] = B[kp + j * ldb];
                    B[kp + j * ldb] = tmp;
                }
            }
        }
    } else {
        for (i = n - 1; i >= 0; i--) {
            kp = ipiv[i] - 1;
            if (kp != i) {
                for (j = 0; j < nrhs; j++) {
                    tmp = B[i + j * ldb];
                    B[i + j * ldb] = B[kp + j * ldb];
                    B[kp + j * ldb] = tmp;
                }
            }
        }
    }

    if (is_notrans) {
        /* Solve L*y = b */
        /* L[i,k] stored at column k, row kl+ku+(i-k) in standard LAPACK band storage */
        for (i = 0; i < n; i++) {
            int i_start = (i > kl) ? (i - kl) : 0;
            for (j = 0; j < nrhs; j++) {
                for (k = i_start; k < i; k++) {
                    int band_idx = kl + ku + i - k;  /* positive offset, below diagonal */
                    B[i + j * ldb] -= AB[band_idx + k * ldab] * B[k + j * ldb];  /* col k */
                }
            }
        }

        /* Solve U*x = y */
        for (i = n - 1; i >= 0; i--) {
            int i_end = (i + ku < n) ? (i + ku) : (n - 1);
            diag = AB[(kl + ku) + i * ldab];
            for (j = 0; j < nrhs; j++) {
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + i - k;
                    if (band_idx >= 0) {
                        B[i + j * ldb] -= AB[band_idx + k * ldab] * B[k + j * ldb];
                    }
                }
                B[i + j * ldb] /= diag;
            }
        }
    } else if (!is_conjtrans) {
        /* Transpose: Solve U^T*y = b */
        for (i = 0; i < n; i++) {
            int i_end = (i + ku < n) ? (i + ku) : (n - 1);
            diag = AB[(kl + ku) + i * ldab];
            for (j = 0; j < nrhs; j++) {
                B[i + j * ldb] /= diag;
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + i - k;
                    if (band_idx >= 0) {
                        B[k + j * ldb] -= AB[band_idx + k * ldab] * B[i + j * ldb];
                    }
                }
            }
        }

        /* Transpose: Solve L^T*x = y */
        /* L[k,i] for k>i stored at column i, row kl+ku+(k-i) */
        for (i = n - 1; i >= 0; i--) {
            int i_end = (i + kl < n) ? (i + kl) : (n - 1);
            for (j = 0; j < nrhs; j++) {
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + k - i;  /* positive offset, below diag of col i */
                    B[i + j * ldb] -= AB[band_idx + i * ldab] * B[k + j * ldb];  /* col i */
                }
            }
        }
    } else {
        /* Conjugate transpose: Solve U^H*y = b */
        for (i = 0; i < n; i++) {
            int i_end = (i + ku < n) ? (i + ku) : (n - 1);
            diag = conj(AB[(kl + ku) + i * ldab]);
            for (j = 0; j < nrhs; j++) {
                B[i + j * ldb] /= diag;
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + i - k;
                    if (band_idx >= 0) {
                        elem = conj(AB[band_idx + k * ldab]);
                        B[k + j * ldb] -= elem * B[i + j * ldb];
                    }
                }
            }
        }

        /* Conjugate transpose: Solve L^H*x = y */
        /* L[k,i] for k>i stored at column i, row kl+ku+(k-i) */
        for (i = n - 1; i >= 0; i--) {
            int i_end = (i + kl < n) ? (i + kl) : (n - 1);
            for (j = 0; j < nrhs; j++) {
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + k - i;
                    elem = conj(AB[band_idx + i * ldab]);
                    B[i + j * ldb] -= elem * B[k + j * ldb];
                }
            }
        }
    }

    return 0;
}
