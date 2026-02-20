#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}
