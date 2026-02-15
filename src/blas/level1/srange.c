#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* SRANGE - Generate arithmetic sequence in vector (single precision) */

BLAS_L1_KERNEL
static inline void srange_ref(int n, float start, float step, float *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* Fortran interface: SRANGE_(N, START, STEP, X) */
void srange_(const int *n_ptr, const float *start_ptr, const float *step_ptr, float *x) {
    srange_ref(*n_ptr, *start_ptr, *step_ptr, x);
}

/* CBLAS interface: cblas_srange(N, START, STEP, X) */
void cblas_srange(int n, float start, float step, float *x) {
    srange_ref(n, start, step, x);
}
