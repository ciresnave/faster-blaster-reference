#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* ZRANGE - Generate arithmetic sequence in vector (complex double) */

/* CBLAS interface: cblas_zrange(N, START, STEP, X) */
FBR_EXPORT void cblas_zrange(int n, double _Complex start, double _Complex step, double _Complex *x) {
    for (int i = 0; i < n; i++) {
        x[i] = start + i * step;
    }
}

FBR_EXPORT void zrange_(const int *n, const double _Complex *start, const double _Complex *step, double _Complex *x) {
    cblas_zrange(*n, *start, *step, x);
}
