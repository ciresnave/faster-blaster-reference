#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                        float _Complex *rcond, int *rank, float _Complex *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}

/* cgelsy: no-underscore C alias for Fortran-convention cgelsy_ */
FBR_EXPORT void cgelsy(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                        float _Complex *rcond, int *rank, float _Complex *work, int *lwork, int *info) {
    cgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}
