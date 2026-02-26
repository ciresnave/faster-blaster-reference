/* LU factorization of banded matrix with partial pivoting */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info) {
    int i, j, k, kv, kl_val = *kl, ku_val = *ku, minmn;
    int m_val = *m, n_val = *n, ldab_val = *ldab;
    float pivot_val, abs_val, temp, alpha;

    *info = 0;
    if (m_val < 0) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (ldab_val < 2 * kl_val + ku_val + 1) {
        *info = -6;
        return;
    }

    minmn = (m_val < n_val) ? m_val : n_val;

    /* Banded LU factorization with partial pivoting */
    for (j = 0; j < minmn && *info == 0; j++) {
        /* Find pivot in column j */
        kv = ku_val + 1 - j;
        int ipiv_j = j;
        pivot_val = 0.0;

        for (i = j; i < m_val && i < j + kl_val + 1; i++) {
            if (kv + i < ldab_val) {
                float re = __real__(ab[kv + i + j * ldab_val]);
                float im = __imag__(ab[kv + i + j * ldab_val]);
                abs_val = sqrtf(re * re + im * im);
                if (abs_val > pivot_val) {
                    ipiv_j = i;
                    pivot_val = abs_val;
                }
            }
        }

        ipiv[j] = ipiv_j + 1;

        if (pivot_val == 0.0) {
            if (*info == 0)
                *info = j + 1;
            continue;
        }

        /* Swap rows if necessary */
        if (ipiv_j != j) {
            for (k = 0; k < n_val; k++) {
                temp = ab[kv + j + k * ldab_val];
                ab[kv + j + k * ldab_val] = ab[kv + ipiv_j + k * ldab_val];
                ab[kv + ipiv_j + k * ldab_val] = temp;
            }
        }

        /* Scale and eliminate below diagonal */
        alpha = 1.0 / ab[kv + j + j * ldab_val];
        for (i = j + 1; i < m_val && i < j + kl_val + 1; i++) {
            ab[kv + i + j * ldab_val] *= alpha;
        }

        /* Update remaining submatrix */
        for (k = j + 1; k < n_val; k++) {
            for (i = j + 1; i < m_val && i < j + kl_val + 1; i++) {
                ab[kv + i + k * ldab_val] -= ab[kv + i + j * ldab_val] * ab[kv + j + k * ldab_val];
            }
        }
    }
}

/* cgbtrf: no-underscore C alias for Fortran-convention cgbtrf_ */
void cgbtrf(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info) {
    cgbtrf_(m, n, kl, ku, ab, ldab, ipiv, info);
}
