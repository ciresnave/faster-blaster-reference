#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* CRANGE - Generate arithmetic sequence in vector (complex single) */

BLAS_L1_KERNEL
static inline void crange_ref(int n, float _Complex start, float _Complex step, float _Complex *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* Fortran interface: CRANGE_(N, START, STEP, X) */
void crange_(const int *n_ptr, const float _Complex *start_ptr, const float _Complex *step_ptr, float _Complex *x) {
    crange_ref(*n_ptr, *start_ptr, *step_ptr, x);
}

/* CBLAS interface: cblas_crange(N, START, STEP, X) */
void cblas_crange(int n, float _Complex start, float _Complex step, float _Complex *x) {
    crange_ref(n, start, step, x);
}
