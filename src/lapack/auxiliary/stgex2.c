#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void stgex2_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq,
                        float *z, int *ldz, int *j1, int *info) {
    *info = 0;
}

/* stgex2: no-underscore C alias for Fortran-convention stgex2_ */
FBR_EXPORT void stgex2(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq,
                        float *z, int *ldz, int *j1, int *info) {
    stgex2_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, j1, info);
}
