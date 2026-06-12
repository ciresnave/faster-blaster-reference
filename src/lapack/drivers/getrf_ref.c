/* LU Factorization (GETRF family)
 *
 * GETRF/DGETRF: Compute LU factorization with partial pivoting
 *               A = P*L*U, where P is permutation, L lower triangular, U upper
 *
 * Algorithm:
 *   1. For each step k, find pivot (partial pivoting)
 *   2. Swap rows to move pivot to position (k,k)
 *   3. Scale below to create multipliers (stored in L)
 *   4. Eliminate below diagonal (update L and U)
 *
 * Output:
 *   - A: Overwritten with L (below diagonal) and U (upper triangular)
 *   - IPIV: Pivot indices (row swaps applied)
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

static void cgetrf_swap_rows(int n, float _Complex *a, int lda, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }

    for (int column = 0; column < n; ++column) {
        int offset_a = row_a + (column * lda);
        int offset_b = row_b + (column * lda);
        float _Complex tmp = a[offset_a];
        a[offset_a] = a[offset_b];
        a[offset_b] = tmp;
    }
}

static void zgetrf_swap_rows(int n, double _Complex *a, int lda, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }

    for (int column = 0; column < n; ++column) {
        int offset_a = row_a + (column * lda);
        int offset_b = row_b + (column * lda);
        double _Complex tmp = a[offset_a];
        a[offset_a] = a[offset_b];
        a[offset_b] = tmp;
    }
}

/* ============================================================================
 * SGETRF - Single precision LU factorization
 * ============================================================================ */
FBR_EXPORT void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info)
{
    int i, j, k, minmn, kk;
    float pivot_val, max_val, aii;
    float eps;
    
    *info = 0;
    
    /* Validate inputs */
    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -4;
        return;
    }
    
    if (*m == 0 || *n == 0) {
        return;
    }
    
    minmn = (*m < *n) ? *m : *n;
    eps = 1.19209e-07f;
    
    /* Gaussian elimination with partial pivoting */
    for (k = 0; k < minmn; k++) {
        
        /* Step 1: Find pivot (max element in column k from row k down) */
        int pivot_row = k;
        max_val = fabsf(a[k + k * (*lda)]);
        
        for (i = k + 1; i < *m; i++) {
            pivot_val = fabsf(a[i + k * (*lda)]);
            if (pivot_val > max_val) {
                max_val = pivot_val;
                pivot_row = i;
            }
        }
        
        ipiv[k] = pivot_row + 1;  /* LAPACK uses 1-based indexing */
        
        /* Step 2: Swap rows if needed */
        if (pivot_row != k) {
            for (j = 0; j < *n; j++) {
                float tmp = a[k + j * (*lda)];
                a[k + j * (*lda)] = a[pivot_row + j * (*lda)];
                a[pivot_row + j * (*lda)] = tmp;
            }
        }
        
        /* Check for zero pivot */
        aii = a[k + k * (*lda)];
        if (fabsf(aii) < eps) {
            *info = k + 1;
            continue;  /* or break - depends on implementation */
        }
        
        /* Step 3: Scale column to get L multipliers */
        for (i = k + 1; i < *m; i++) {
            a[i + k * (*lda)] /= aii;
        }
        
        /* Step 4: Eliminate below diagonal */
        for (j = k + 1; j < *n; j++) {
            aii = a[k + j * (*lda)];
            for (i = k + 1; i < *m; i++) {
                a[i + j * (*lda)] -= a[i + k * (*lda)] * aii;
            }
        }
    }
}

/* ============================================================================
 * DGETRF - Double precision LU factorization
 * ============================================================================ */
FBR_EXPORT void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info)
{
    int i, j, k, minmn;
    double pivot_val, max_val, aii;
    double eps;
    
    *info = 0;
    
    /* Validate inputs */
    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -4;
        return;
    }
    
    if (*m == 0 || *n == 0) {
        return;
    }
    
    minmn = (*m < *n) ? *m : *n;
    eps = 2.22044604925031e-16;
    
    /* Gaussian elimination with partial pivoting */
    for (k = 0; k < minmn; k++) {
        
        /* Find pivot */
        int pivot_row = k;
        max_val = fabs(a[k + k * (*lda)]);
        
        for (i = k + 1; i < *m; i++) {
            pivot_val = fabs(a[i + k * (*lda)]);
            if (pivot_val > max_val) {
                max_val = pivot_val;
                pivot_row = i;
            }
        }
        
        ipiv[k] = pivot_row + 1;
        
        /* Swap rows */
        if (pivot_row != k) {
            for (j = 0; j < *n; j++) {
                double tmp = a[k + j * (*lda)];
                a[k + j * (*lda)] = a[pivot_row + j * (*lda)];
                a[pivot_row + j * (*lda)] = tmp;
            }
        }
        
        /* Check for zero pivot */
        aii = a[k + k * (*lda)];
        if (fabs(aii) < eps) {
            *info = k + 1;
            continue;
        }
        
        /* Scale column */
        for (i = k + 1; i < *m; i++) {
            a[i + k * (*lda)] /= aii;
        }
        
        /* Eliminate below */
        for (j = k + 1; j < *n; j++) {
            aii = a[k + j * (*lda)];
            for (i = k + 1; i < *m; i++) {
                a[i + j * (*lda)] -= a[i + k * (*lda)] * aii;
            }
        }
    }
}

/* ============================================================================
 * CGETRF - Complex single precision LU factorization
 * ============================================================================ */

FBR_EXPORT void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info) {
    int minmn;

    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -4;
        return;
    }

    if (*m == 0 || *n == 0) {
        return;
    }

    minmn = (*m < *n) ? *m : *n;

    for (int k = 0; k < minmn; ++k) {
        int pivot_row = k;
        float max_val = cabsf(a[k + (k * (*lda))]);

        for (int row = k + 1; row < *m; ++row) {
            float pivot_val = cabsf(a[row + (k * (*lda))]);

            if (pivot_val > max_val) {
                max_val = pivot_val;
                pivot_row = row;
            }
        }

        ipiv[k] = pivot_row + 1;
        cgetrf_swap_rows(*n, a, *lda, k, pivot_row);

        {
            float _Complex pivot = a[k + (k * (*lda))];

            if (cabsf(pivot) == 0.0f) {
                if (*info == 0) {
                    *info = k + 1;
                }
                continue;
            }

            for (int row = k + 1; row < *m; ++row) {
                a[row + (k * (*lda))] /= pivot;
            }

            for (int column = k + 1; column < *n; ++column) {
                float _Complex top_value = a[k + (column * (*lda))];

                for (int row = k + 1; row < *m; ++row) {
                    a[row + (column * (*lda))] -= a[row + (k * (*lda))] * top_value;
                }
            }
        }
    }
}

/* ============================================================================
 * ZGETRF - Complex double precision LU factorization
 * ============================================================================ */

FBR_EXPORT void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info) {
    int minmn;

    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -4;
        return;
    }

    if (*m == 0 || *n == 0) {
        return;
    }

    minmn = (*m < *n) ? *m : *n;

    for (int k = 0; k < minmn; ++k) {
        int pivot_row = k;
        double max_val = cabs(a[k + (k * (*lda))]);

        for (int row = k + 1; row < *m; ++row) {
            double pivot_val = cabs(a[row + (k * (*lda))]);

            if (pivot_val > max_val) {
                max_val = pivot_val;
                pivot_row = row;
            }
        }

        ipiv[k] = pivot_row + 1;
        zgetrf_swap_rows(*n, a, *lda, k, pivot_row);

        {
            double _Complex pivot = a[k + (k * (*lda))];

            if (cabs(pivot) == 0.0) {
                if (*info == 0) {
                    *info = k + 1;
                }
                continue;
            }

            for (int row = k + 1; row < *m; ++row) {
                a[row + (k * (*lda))] /= pivot;
            }

            for (int column = k + 1; column < *n; ++column) {
                double _Complex top_value = a[k + (column * (*lda))];

                for (int row = k + 1; row < *m; ++row) {
                    a[row + (column * (*lda))] -= a[row + (k * (*lda))] * top_value;
                }
            }
        }
    }
}

/* ============================================================================
 * SGETF2/DGETF2 - Unblocked LU (driver variants) (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SGETRF2/DGETRF2 - Recursive LU (variants) (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SGETFR/DGETFR - Expert LU with column exchange (STUBS)
 * ============================================================================ */


/* ============================================================================
 * GETF2X/GETRF_XX - Batch/GPU variants (STUBS)
 * ============================================================================ */
