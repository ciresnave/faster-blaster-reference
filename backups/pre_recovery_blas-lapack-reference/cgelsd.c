#include "blas_complex.h"
LAPACK_AUX void cgelsd_(int *m, int *n, int *nrhs, float_complex *a,
                           int *lda, float_complex *b, int *ldb,
                           float_complex *s, float_complex *rcond, int *rank,
                           float_complex *work, int *lwork, int *iwork,
                           int *info) {
  *info = 0;
  *rank = 0;
}



