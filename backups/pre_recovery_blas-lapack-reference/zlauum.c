#include "blas_complex.h"
extern void cdlauu2_(char *, int *, double_complex *, int *, int *);
LAPACK_AUX void zlauum_(char *uplo, int *n, double_complex *a, int *lda,
                           int *info) {
  cdlauu2_(uplo, n, a, lda, info);
}



