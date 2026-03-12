#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}

/* zgelsy: no-underscore C alias for Fortran-convention zgelsy_ */
FBR_EXPORT void zgelsy(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int *lwork, int *info) {
    zgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}
