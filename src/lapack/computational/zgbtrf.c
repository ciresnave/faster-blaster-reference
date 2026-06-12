/* zgbtrf - Banded LU factorization complex double with partial pivoting */
#include <blas_reference.h>
#include <stddef.h>
#include "../../../include/complex_math_builtins.h"

LAPACK_KERNEL FBR_EXPORT void zgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double _Complex *ab,
                                      const int *ldab, int *ipiv, int *info) {
    int kl_val = *kl, ku_val = *ku;
    int m_val = *m, n_val = *n, ldab_val = *ldab;
    int minmn, i, j, k, kv;
    double pivot_val, abs_val;
    double _Complex temp, alpha;

    *info = 0;
    if (m_val < 0)  { *info = -1; return; }
    if (n_val < 0)  { *info = -2; return; }
    if (kl_val < 0) { *info = -3; return; }
    if (ku_val < 0) { *info = -4; return; }
    if (ldab_val < 2 * kl_val + ku_val + 1) { *info = -6; return; }

    minmn = (m_val < n_val) ? m_val : n_val;

    /* kv = index of diagonal within a column of AB
     * AB[kl+ku + (i-j) + j*ldab] = A[i,j]   (LAPACK band storage)
     * so A[j,j] is at AB[kl+ku + j*ldab], and kv = kl+ku for column j=0
     * In this loops we use kv = kl+ku (constant), and access row offset i-j relative to that.
     * Equivalently: AB[(kl+ku) + offset + j*ldab] where offset in [-ku..kl] */
    kv = kl_val + ku_val;

    for (j = 0; j < minmn && *info == 0; j++) {
        /* Find row index (in original matrix) of pivot element in column j */
        int ipiv_j = j;
        pivot_val = 0.0;

        for (i = j; i < m_val && i <= j + kl_val; i++) {
            int row = kv + (i - j);
            if (row >= 0 && row < ldab_val) {
                double re = __real__(ab[row + j * ldab_val]);
                double im = __imag__(ab[row + j * ldab_val]);
                abs_val = re * re + im * im;
                if (abs_val > pivot_val) {
                    ipiv_j = i;
                    pivot_val = abs_val;
                }
            }
        }

        ipiv[j] = ipiv_j + 1;

        if (pivot_val == 0.0) {
            if (*info == 0) *info = j + 1;
            continue;
        }

        /* Swap rows j and ipiv_j across all relevant columns */
        if (ipiv_j != j) {
            int col_lo = (j - ku_val   > 0)       ? j - ku_val   : 0;
            int col_hi = (j + kl_val   < n_val-1) ? j + kl_val   : n_val - 1;
            for (k = col_lo; k <= col_hi; k++) {
                int row_j     = kv + (j     - k);
                int row_ipivj = kv + (ipiv_j - k);
                if (row_j >= 0 && row_j < ldab_val &&
                    row_ipivj >= 0 && row_ipivj < ldab_val) {
                    temp = ab[row_j + k * ldab_val];
                    ab[row_j     + k * ldab_val] = ab[row_ipivj + k * ldab_val];
                    ab[row_ipivj + k * ldab_val] = temp;
                }
            }
        }

        /* Scale subdiagonal elements by 1/pivot */
        alpha = 1.0 / ab[kv + j * ldab_val]; /* 1 / A[j,j] */
        for (i = j + 1; i < m_val && i <= j + kl_val; i++) {
            int row = kv + (i - j);
            if (row < ldab_val)
                ab[row + j * ldab_val] *= alpha;
        }

        /* Rank-1 update of the submatrix */
        for (k = j + 1; k < n_val && k <= j + ku_val + kl_val; k++) {
            int row_kj = kv + (j - k); /* A[j,k] row index in col k */
            if (row_kj < 0 || row_kj >= ldab_val) continue;
            double _Complex a_jk = ab[row_kj + k * ldab_val];
            for (i = j + 1; i < m_val && i <= j + kl_val; i++) {
                int row_ij = kv + (i - j); /* A[i,j] row in col j (=multiplier) */
                int row_ik = kv + (i - k); /* A[i,k] row in col k */
                if (row_ij < ldab_val && row_ik >= 0 && row_ik < ldab_val)
                    ab[row_ik + k * ldab_val] -= ab[row_ij + j * ldab_val] * a_jk;
            }
        }
    }
}
