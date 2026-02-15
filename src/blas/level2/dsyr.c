/**
 * @file dsyr.c
 * @brief Reference implementation of DSYR (Double precision symmetric rank-1 update)
 *
 * DSYR: A := alpha*x*x^T + A where A is symmetric
 */

#include <blas_reference.h>

void dsyr_ref(char uplo, int n, double alpha, const double *x, int incx,
              double *A, int lda) {
    
    if (n <= 0) return;
    if (alpha == 0.0) return;
    
    int is_lower = (uplo == 'L' || uplo == 'l');
    
    if (is_lower) {
        /* Lower triangle: A := alpha*x*x^T + A
         * Store only A[i,j] for i >= j
         */
        for (int j = 0; j < n; j++) {
            double xj = alpha * x[(size_t)j * (size_t)incx];
            for (int i = j; i < n; i++) {
                A[(size_t)i + (size_t)j * (size_t)lda] += x[(size_t)i * (size_t)incx] * xj;
            }
        }
    } else {
        /* Upper triangle: A := alpha*x*x^T + A
         * Store only A[i,j] for i <= j
         */
        for (int j = 0; j < n; j++) {
            double xj = alpha * x[(size_t)j * (size_t)incx];
            for (int i = 0; i <= j; i++) {
                A[(size_t)i + (size_t)j * (size_t)lda] += x[(size_t)i * (size_t)incx] * xj;
            }
        }
    }
}
