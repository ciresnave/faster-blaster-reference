#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZRANGE - Generate arithmetic sequence in vector (complex double) */

BLAS_L1_KERNEL
static inline void zrange_ref(int n, double _Complex start, double _Complex step, double _Complex *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* Fortran interface: ZRANGE_(N, START, STEP, X) */
void zrange_(const int *n_ptr, const double _Complex *start_ptr, const double _Complex *step_ptr, double _Complex *x) {
    zrange_ref(*n_ptr, *start_ptr, *step_ptr, x);
}

/* CBLAS interface: cblas_zrange(N, START, STEP, X) */
void cblas_zrange(int n, double _Complex start, double _Complex step, double _Complex *x) {
    zrange_ref(n, start, step, x);
}
