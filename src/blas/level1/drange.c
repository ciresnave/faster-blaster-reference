#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* DRANGE - Generate arithmetic sequence in vector (double precision) */

BLAS_L1_KERNEL
static inline void drange_ref(int n, double start, double step, double *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

/* CBLAS interface: cblas_drange(N, START, STEP, X) */
FBR_EXPORT void cblas_drange(int n, double start, double step, double *x) {
    drange_ref(n, start, step, x);
}

FBR_EXPORT void drange_(const int *n, const double *start, const double *step, double *x) {
    drange_ref(*n, *start, *step, x);
}
