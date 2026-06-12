#include <blas_reference.h>

/* DTPTRI_ - In-place inversion of double-precision triangular packed matrix */
/* Upper packed: AP[j*(j+1)/2+i] = T[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j+1)/2+(i-j)] = T[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void dtptri_(const char *uplo, const char *diag,
    const int *n, double *ap, int *info) {
    int n_val = *n;
    *info = 0;
    if (!(uplo[0] == 'U' || uplo[0] == 'u' || uplo[0] == 'L' || uplo[0] == 'l')) {
        *info = -1;
        return;
    }
    if (!(diag[0] == 'N' || diag[0] == 'n' || diag[0] == 'U' || diag[0] == 'u')) {
        *info = -2;
        return;
    }
    if (n_val < 0) { *info = -3; return; }
    if (n_val == 0) return;

    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    int is_unit = (diag[0] == 'U' || diag[0] == 'u');

    if (!is_lower) {
        /* Upper: process columns right to left, rows top-down within each column */
        for (int j = n_val-1; j >= 0; j--) {
            int jj = j*(j+1)/2 + j;  /* diagonal index */
            double ajj_inv;
            if (!is_unit) {
                if (ap[jj] == (double)0) { *info = j+1; return; }
                ap[jj] = (double)1 / ap[jj];
                ajj_inv = ap[jj];
            } else {
                ajj_inv = (double)1;
            }
            for (int i = j-1; i >= 0; i--) {
                int ii = i*(i+1)/2 + i;
                /* T^-1[i,j] = -(1/T[i,i]) * (T[i,j]*T^-1[j,j] + sum_k T[i,k]*T^-1[k,j]) */
                double s = ap[j*(j+1)/2+i] * ajj_inv;  /* k=j term */
                for (int k = i+1; k < j; k++) {
                    /* AP[k*(k+1)/2+i] = T[i,k] (col k<j, not yet inverted) */
                    /* AP[j*(j+1)/2+k] = T^-1[k,j] (computed, row k>i, bottom-up in col j) */
                    s += ap[k*(k+1)/2+i] * ap[j*(j+1)/2+k];
                }
                if (!is_unit) {
                    /* ap[ii] still holds the original diagonal until column i is processed. */
                    if (ap[ii] == (double)0) { *info = i+1; return; }
                    ap[j*(j+1)/2+i] = -s / ap[ii];
                } else {
                    ap[j*(j+1)/2+i] = -s;
                }
            }
        }
    } else {
        /* Lower: process columns left to right, rows bottom-up within each column */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;  /* start of column j */
            double ljj_inv;
            if (!is_unit) {
                if (ap[jstart] == (double)0) { *info = j+1; return; }
                ap[jstart] = (double)1 / ap[jstart];
                ljj_inv = ap[jstart];
            } else {
                ljj_inv = (double)1;
            }
            for (int i = n_val-1; i > j; i--) {
                int istart = i*(2*n_val-i+1)/2;
                /* T^-1[i,j] = -(1/T[i,i]) * (T[i,j]*T^-1[j,j] + sum_k T[i,k]*T^-1[k,j]) */
                double s = ap[jstart+(i-j)] * ljj_inv;  /* k=j term */
                for (int k = j+1; k < i; k++) {
                    int kstart = k*(2*n_val-k+1)/2;
                    /* AP[kstart+(i-k)] = T[i,k] (col k>j, not yet processed) */
                    /* AP[jstart+(k-j)] = T^-1[k,j] (computed, row k<i, bottom-up in col j) */
                    s += ap[kstart+(i-k)] * ap[jstart+(k-j)];
                }
                if (!is_unit) {
                    /* AP[istart] = T[i,i] (col i>j, not yet processed -> original) */
                    if (ap[istart] == (double)0) { *info = i+1; return; }
                    ap[jstart+(i-j)] = -s / ap[istart];
                } else {
                    ap[jstart+(i-j)] = -s;
                }
            }
        }
    }
}

