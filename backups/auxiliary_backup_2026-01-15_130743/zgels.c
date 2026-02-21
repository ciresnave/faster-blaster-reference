#include "blas_complex.h"
extern void dgelsd_();
LAPACK_AUX void zgels_(char *trans, int *m, int *n, int *nrhs,
                          double_complex *a, int *lda, double_complex *b,
                          int *ldb, double_complex *work, int *lwork,
                          int *info) {
  *info = 0;
}



