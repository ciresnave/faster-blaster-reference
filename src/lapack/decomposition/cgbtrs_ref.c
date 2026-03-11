/* cgbtrs_ref - Solve banded system using LU factorization (complex single precision)
 * Solves A * X = B, A^T * X = B, or A^H * X = B where A was factored by cblas_cgbtrf.
 *
 * trans: 'N' = no transpose, 'T' = transpose, 'C' = conjugate transpose
 * n   : order of matrix A
 * kl  : number of subdiagonals in A
 * ku  : number of superdiagonals in A
 * nrhs: number of right-hand sides
 * AB  : factored banded matrix from cgbtrf, ldab >= 2*kl+ku+1
 * ldab: leading dimension of AB
 * ipiv: pivot indices from cgbtrf (1-based)
 * B   : on entry, RHS; on exit, solution X
 * ldb : leading dimension of B
 * info: 0 = success, <0 = bad argument
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL int cgbtrs_ref(char trans, int n, int kl, int ku, int nrhs,
                              const float _Complex *AB, int ldab, const int *ipiv,
                              float _Complex *B, int ldb) {
    int i, j, k, kp;
    float _Complex tmp;
    float _Complex diag, elem;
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
        /* Forward interchanges for L*U*x = P*b */
        for (i = 0; i < n; i++) {
            kp = ipiv[i] - 1;  /* convert to 0-based */
            if (kp != i) {
                for (j = 0; j < nrhs; j++) {
                    tmp = B[i + j * ldb];
                    B[i + j * ldb] = B[kp + j * ldb];
                    B[kp + j * ldb] = tmp;
                }
            }
        }
    } else {
        /* Backward interchanges for (L*U)^T / (L*U)^H */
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
        /* Solve L*y = b (forward substitution) */
        /* L[i,k] is stored at column k, row kl+ku+(i-k) in standard LAPACK band storage */
        for (i = 0; i < n; i++) {
            int i_start = (i > kl) ? (i - kl) : 0;
            for (j = 0; j < nrhs; j++) {
                for (k = i_start; k < i; k++) {
                    int band_idx = kl + ku + i - k;  /* positive offset, below diagonal */
                    B[i + j * ldb] -= AB[band_idx + k * ldab] * B[k + j * ldb];  /* col k */
                }
            }
        }

        /* Solve U*x = y (backward substitution) */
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
        /* Transpose: Solve U^T*y = b (forward substitution) */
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

        /* Transpose: Solve L^T*x = y (backward substitution) */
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
            diag = conjf(AB[(kl + ku) + i * ldab]);
            for (j = 0; j < nrhs; j++) {
                B[i + j * ldb] /= diag;
                for (k = i + 1; k <= i_end; k++) {
                    int band_idx = kl + ku + i - k;
                    if (band_idx >= 0) {
                        elem = conjf(AB[band_idx + k * ldab]);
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
                    elem = conjf(AB[band_idx + i * ldab]);
                    B[i + j * ldb] -= elem * B[k + j * ldb];
                }
            }
        }
    }

    return 0;
}
