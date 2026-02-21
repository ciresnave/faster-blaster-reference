#include <blas_reference.h>
extern void slauu2_(char *, int *, float *, int *, int *);

LAPACK_AUX void slauum_(char *uplo, int *n, float *a, int *lda, int *info) {
    slauu2_(uplo, n, a, lda, info);
}

