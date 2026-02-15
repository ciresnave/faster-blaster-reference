#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* DRANGE - Generate arithmetic sequence in vector (double precision) */

BLAS_L1_KERNEL
static inline void drange_ref(int n, double start, double step, double *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* Fortran interface: DRANGE_(N, START, STEP, X) */
void drange_(const int *n_ptr, const double *start_ptr, const double *step_ptr, double *x) {
    drange_ref(*n_ptr, *start_ptr, *step_ptr, x);
}

/* CBLAS interface: cblas_drange(N, START, STEP, X) */
void cblas_drange(int n, double start, double step, double *x) {
    drange_ref(n, start, step, x);
}
