#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond,
                        int *rank, float *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}

/* sgelsy: no-underscore C alias for Fortran-convention sgelsy_ */
FBR_EXPORT void sgelsy(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond,
                        int *rank, float *work, int *lwork, int *info) {
    sgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}
