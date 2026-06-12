#include <blas_reference.h>

/* SPPTRI_ - Compute inverse of symmetric positive-definite packed matrix using pptrf factor */
/* Upper packed: AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void spptri_(const char *uplo, const int *n, float *ap, int *info) {
    if (!n || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    int n_val = *n;
    if (n_val < 0) { *info = -2; return; }
    if (n_val == 0 || !ap)
        return;

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    if (!is_lower) {
        /* ---- Upper form: A = U^T * U ---- */

        /* Step 1: Invert U in-place (right-to-left columns, top-down rows) */
        for (int j = n_val-1; j >= 0; j--) {
            int jj = j*(j+1)/2 + j;
            float ujj = ap[jj];
            if (ujj == (float)0) { *info = j+1; return; }
            ap[jj] = (float)1 / ujj;
            for (int i = j-1; i >= 0; i--) {
                int ii = i*(i+1)/2 + i;
                /* U^-1[i,j] = -(1/U[i,i]) * (U[i,j]*U^-1[j,j] + sum_{k=i+1}^{j-1} U[i,k]*U^-1[k,j]) */
                float s = ap[j*(j+1)/2 + i] * ap[jj];  /* k=j term */
                for (int k = i+1; k < j; k++) {
                    /* U[i,k] = AP[k*(k+1)/2+i] (original, col k < j not yet inverted) */
                    /* U^-1[k,j] = AP[j*(j+1)/2+k] (already computed, row k > i, bottom-up) */
                    s += ap[k*(k+1)/2 + i] * ap[j*(j+1)/2 + k];
                }
                ap[j*(j+1)/2 + i] = -s / ap[ii];  /* ap[ii]=original U[i,i], col i<j not inverted */
            }
        }

        /* Step 2: Form A^-1 = U^-1 * U^-T (left-to-right columns, top-down rows) */
        for (int j = 0; j < n_val; j++) {
            int jj = j*(j+1)/2 + j;
            for (int i = 0; i <= j; i++) {
                /* A^-1[i,j] = sum_{k=j}^{n-1} U^-1[i,k] * U^-1[j,k] */
                float s = 0;
                for (int k = j; k < n_val; k++) {
                    /* U^-1[i,k] = AP[k*(k+1)/2+i] (col k>=j: not yet overwritten for k>j; k=j uses ap[j*(j+1)/2+i]) */
                    /* U^-1[j,k] = AP[k*(k+1)/2+j] */
                    s += ap[k*(k+1)/2 + i] * ap[k*(k+1)/2 + j];
                }
                ap[j*(j+1)/2 + i] = s;
            }
        }
    } else {
        /* ---- Lower form: A = L * L^T ---- */

        /* Step 1: Invert L in-place (left-to-right columns, bottom-up rows) */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;
            float ljj = ap[jstart];
            if (ljj == (float)0) { *info = j+1; return; }
            ap[jstart] = (float)1 / ljj;
            for (int i = n_val-1; i > j; i--) {
                /* L^-1[i,j] = -(1/L[i,i]) * (L[i,j]*L^-1[j,j] + sum_{k=j+1}^{i-1} L[i,k]*L^-1[k,j]) */
                float s = ap[jstart] * ap[jstart + (i-j)];  /* k=j term: L^-1[j,j]*L[i,j] */
                for (int k = j+1; k < i; k++) {
                    int kstart = k*(2*n_val-k+1)/2;
                    /* L[i,k] = AP[kstart+(i-k)] (original, col k>j not yet inverted) */
                    /* L^-1[k,j] = AP[jstart+(k-j)] (computed, row k<i, bottom-up) */
                    s += ap[kstart + (i-k)] * ap[jstart + (k-j)];
                }
                int istart = i*(2*n_val-i+1)/2;
                ap[jstart + (i-j)] = -s / ap[istart];  /* divide by L[i,i] (original, col i>j) */
            }
        }

        /* Step 2: Form A^-1 = L^-T * L^-1 (right-to-left columns, top-down rows) */
        for (int j = 0; j < n_val; j++) {
            int jstart = j*(2*n_val-j+1)/2;
            for (int i = j; i < n_val; i++) {
                /* A^-1[i,j] = sum_{k=i}^{n-1} L^-1[k,i] * L^-1[k,j] */
                int istart = i*(2*n_val-i+1)/2;
                float s = 0;
                for (int k = i; k < n_val; k++) {
                    /* L^-1[k,i] = AP[istart+(k-i)] (col i>j: not yet overwritten) */
                    /* L^-1[k,j] = AP[jstart+(k-j)] (col j, rows k>=i not yet overwritten, top-down) */
                    s += ap[istart + (k-i)] * ap[jstart + (k-j)];
                }
                ap[jstart + (i-j)] = s;
            }
        }
    }
}

