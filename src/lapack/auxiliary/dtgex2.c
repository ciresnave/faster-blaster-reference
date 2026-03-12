#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dtgex2_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq,
                        double *z, int *ldz, int *j1, int *info) {
    *info = 0;
}

/* dtgex2: no-underscore C alias for Fortran-convention dtgex2_ */
FBR_EXPORT void dtgex2(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq,
                        double *z, int *ldz, int *j1, int *info) {
    dtgex2_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, j1, info);
}
