#include "blas_complex.h"
LAPACK_AUX void zgelsy_(int *m, int *n, int *nrhs, double_complex *a,
                           int *lda, double_complex *b, int *ldb, int *jpvt,
                           double_complex *rcond, int *rank,
                           double_complex *work, int *lwork, int *info) {
  *info = 0;
  *rank = 0;
}



