#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SRANGE - Generate arithmetic sequence in vector (single precision) */

BLAS_L1_KERNEL
static inline void srange_ref(int n, float start, float step, float *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* CBLAS interface: cblas_srange(N, START, STEP, X) */
FBR_EXPORT void cblas_srange(int n, float start, float step, float *x) {
    srange_ref(n, start, step, x);
}

FBR_EXPORT void srange_(const int *n, const float *start, const float *step, float *x) {
    srange_ref(*n, *start, *step, x);
}
