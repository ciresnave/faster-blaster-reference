#include "blas_complex.h"
LAPACK_AUX void zgelsd_(int *m, int *n, int *nrhs, double_complex *a,
                           int *lda, double_complex *b, int *ldb,
                           double_complex *s, double_complex *rcond, int *rank,
                           double_complex *work, int *lwork, int *iwork,
                           int *info) {
  *info = 0;
  *rank = 0;
}



