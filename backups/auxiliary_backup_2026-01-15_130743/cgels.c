#include "blas_complex.h"
extern void sgelsd_();
LAPACK_AUX void cgels_(char *trans, int *m, int *n, int *nrhs,
                          float_complex *a, int *lda, float_complex *b,
                          int *ldb, float_complex *work, int *lwork,
                          int *info) {
  *info = 0;
}



