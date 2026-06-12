#include <blas_reference.h>
#include <string.h>

/* Solve tridiagonal system using LU factorization from DGTTRF */
LAPACK_KERNEL FBR_EXPORT void dgttrs_(const char *trans, const int *n, const int *nrhs, double *dl,
             double *d, double *du, double *du2, const int *ipiv, double *B,
             const int *ldb, int *info) {
    int notrans;
    int n_val = *n;
    int nrhs_val = *nrhs;
    int ldb_val = *ldb;
    *info = 0;

    if (trans[0] != 'N' && trans[0] != 'n' && trans[0] != 'T' && trans[0] != 't' && trans[0] != 'C' &&
        trans[0] != 'c') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < 1 || (n_val > 0 && ldb_val < n_val)) {
        *info = -10;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) {
        return;
    }

    notrans = (trans[0] == 'N' || trans[0] == 'n');

    if (notrans) {
        /* Apply permutations from factorization */
        for (int i = 0; i < n_val; i++) {
            int piv_idx = ipiv[i] - 1; /* Convert to 0-based */
            if (piv_idx != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv_idx + j * ldb_val];
                    B[piv_idx + j * ldb_val] = tmp;
                }
            }
        }

        /* Forward substitution (L*y = permuted B) */
        for (int i = 0; i < n_val - 1; i++) {
            for (int j = 0; j < nrhs_val; j++) {
                B[i + 1 + j * ldb_val] -= dl[i] * B[i + j * ldb_val];
            }
        }

        /* Diagonal scaling (D*z = y) and back substitution (U*x = z) */
        for (int j = 0; j < nrhs_val; j++) {
            B[n_val - 1 + j * ldb_val] /= d[n_val - 1];
            if (n_val > 1) {
                B[n_val - 2 + j * ldb_val] =
                    (B[n_val - 2 + j * ldb_val] - du[n_val - 2] * B[n_val - 1 + j * ldb_val]) / d[n_val - 2];
            }
            for (int i = n_val - 3; i >= 0; i--) {
                B[i + j * ldb_val] =
                    (B[i + j * ldb_val] - du[i] * B[i + 1 + j * ldb_val] - du2[i] * B[i + 2 + j * ldb_val]) / d[i];
            }
        }
    } else {
        for (int j = 0; j < nrhs_val; j++) {
            double *rhs = B + j * ldb_val;

            rhs[0] /= d[0];
            if (n_val > 1) {
                rhs[1] = (rhs[1] - du[0] * rhs[0]) / d[1];
            }
            for (int i = 2; i < n_val; i++) {
                rhs[i] = (rhs[i] - du[i - 1] * rhs[i - 1] - du2[i - 2] * rhs[i - 2]) / d[i];
            }

            for (int i = n_val - 2; i >= 0; i--) {
                rhs[i] -= dl[i] * rhs[i + 1];
            }
        }

        for (int i = n_val - 1; i >= 0; i--) {
            int piv_idx = ipiv[i] - 1;
            if (piv_idx != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv_idx + j * ldb_val];
                    B[piv_idx + j * ldb_val] = tmp;
                }
            }
        }
    }
}

