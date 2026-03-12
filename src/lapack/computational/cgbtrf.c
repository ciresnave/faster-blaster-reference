/* LU factorization of banded matrix with partial pivoting */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

FBR_EXPORT void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info) {
    int kl_val = *kl, ku_val = *ku;
    int m_val = *m, n_val = *n, ldab_val = *ldab;
    int minmn, i, j, k, kv;
    float pivot_val, abs_val;
    float _Complex temp, alpha;

    *info = 0;
    if (m_val < 0)  { *info = -1; return; }
    if (n_val < 0)  { *info = -2; return; }
    if (kl_val < 0) { *info = -3; return; }
    if (ku_val < 0) { *info = -4; return; }
    if (ldab_val < 2 * kl_val + ku_val + 1) { *info = -6; return; }

    minmn = (m_val < n_val) ? m_val : n_val;

    /* AB[kl+ku + (i-j) + j*ldab] = A[i,j]  (LAPACK band storage, 0-based)
     * kv = kl+ku is the diagonal row offset (constant). */
    kv = kl_val + ku_val;

    for (j = 0; j < minmn && *info == 0; j++) {
        /* Find pivot in column j (rows j..j+kl) */
        int ipiv_j = j;
        pivot_val = 0.0f;

        for (i = j; i < m_val && i <= j + kl_val; i++) {
            int row = kv + (i - j);
            if (row >= 0 && row < ldab_val) {
                float re = __real__(ab[row + j * ldab_val]);
                float im = __imag__(ab[row + j * ldab_val]);
                abs_val = re * re + im * im;
                if (abs_val > pivot_val) {
                    ipiv_j = i;
                    pivot_val = abs_val;
                }
            }
        }

        ipiv[j] = ipiv_j + 1;

        if (pivot_val == 0.0f) {
            if (*info == 0) *info = j + 1;
            continue;
        }

        /* Swap rows j and ipiv_j across all columns that touch both */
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

        /* Scale subdiagonal elements by 1/A[j,j] */
        alpha = 1.0f / ab[kv + j * ldab_val];
        for (i = j + 1; i < m_val && i <= j + kl_val; i++) {
            int row = kv + (i - j);
            if (row < ldab_val)
                ab[row + j * ldab_val] *= alpha;
        }

        /* Rank-1 update of the trailing submatrix */
        for (k = j + 1; k < n_val && k <= j + ku_val + kl_val; k++) {
            int row_jk = kv + (j - k); /* row index of A[j,k] in col k */
            if (row_jk < 0 || row_jk >= ldab_val) continue;
            float _Complex a_jk = ab[row_jk + k * ldab_val];
            for (i = j + 1; i < m_val && i <= j + kl_val; i++) {
                int row_ij = kv + (i - j); /* A[i,j] row in col j (multiplier) */
                int row_ik = kv + (i - k); /* A[i,k] row in col k (to update) */
                if (row_ij < ldab_val && row_ik >= 0 && row_ik < ldab_val)
                    ab[row_ik + k * ldab_val] -= ab[row_ij + j * ldab_val] * a_jk;
            }
        }
    }
}

/* cgbtrf: no-underscore C alias for Fortran-convention cgbtrf_ */
FBR_EXPORT void cgbtrf(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info) {
    cgbtrf_(m, n, kl, ku, ab, ldab, ipiv, info);
}
