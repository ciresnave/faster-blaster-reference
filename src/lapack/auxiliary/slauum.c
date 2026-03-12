#include <blas_reference.h>
extern void slauu2_(char *, int *, float *, int *, int *);

LAPACK_AUX FBR_EXPORT void slauum_(char *uplo, int *n, float *a, int *lda, int *info) {
    slauu2_(uplo, n, a, lda, info);
}

/* slauum: no-underscore C alias for Fortran-convention slauum_ */
FBR_EXPORT void slauum(char *uplo, int *n, float *a, int *lda, int *info) {
    slauum_(uplo, n, a, lda, info);
}
