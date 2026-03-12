#include "blas_attributes.h"
#include <fbr_export.h>
#include "blas_complex.h"
/* zlahb - Prepare Hermitian band matrix (double_complex) */

LAPACK_AUX
FBR_EXPORT void zlahb_(const int *n, const int *kd, double *ab, const int *ldab) {
    if (!n || !kd || !ab || !ldab) {
        return;
    }
    int nn = *n;
    int bandwidth = *kd;
    int ld = *ldab; // Hermitian band: diagonal must be real
    for (int j = 0; j < nn; j++) {
        int idx_diag = 2 * (bandwidth + j * ld);
        ab[idx_diag + 1] = 0.0; // Imaginary part = 0
    }
}

