#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CRANGE - Generate arithmetic sequence in vector (complex single) */

BLAS_L1_KERNEL
static inline void crange_ref(int n, float _Complex start, float _Complex step, float _Complex *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* CBLAS interface: cblas_crange(N, START, STEP, X) */
FBR_EXPORT void cblas_crange(int n, float _Complex start, float _Complex step, float _Complex *x) {
    crange_ref(n, start, step, x);
}

FBR_EXPORT void crange_(const int *n, const float _Complex *start, const float _Complex *step, float _Complex *x) {
    crange_ref(*n, *start, *step, x);
}
