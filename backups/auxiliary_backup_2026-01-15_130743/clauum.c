#include "blas_complex.h"
extern void cslauu2_(char *, int *, float_complex *, int *, int *);
LAPACK_AUX void clauum_(char *uplo, int *n, float_complex *a, int *lda,
                           int *info) {
  cslauu2_(uplo, n, a, lda, info);
}



