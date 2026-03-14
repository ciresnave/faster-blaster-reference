#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* DRANGE - Generate arithmetic sequence in vector (double precision) */

/* CBLAS interface: cblas_drange(N, START, STEP, X) */
FBR_EXPORT void cblas_drange(int n, double start, double step, double *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

FBR_EXPORT void drange_(const int *n, const double *start, const double *step, double *x) {
    cblas_drange(*n, *start, *step, x);
}
