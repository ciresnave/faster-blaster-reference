#include <blas_reference.h>
#include <complex.h>

extern void clauu2_(char *, int *, float _Complex *, int *, int *);

LAPACK_AUX void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info) {
    clauu2_(uplo, n, a, lda, info);
}
