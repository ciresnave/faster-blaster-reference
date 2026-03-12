#include <blas_reference.h>
extern void dlauu2_(char *, int *, double *, int *, int *);

LAPACK_AUX FBR_EXPORT void dlauum_(char *uplo, int *n, double *a, int *lda, int *info) {
    dlauu2_(uplo, n, a, lda, info);
}

/* dlauum: no-underscore C alias for Fortran-convention dlauum_ */
FBR_EXPORT void dlauum(char *uplo, int *n, double *a, int *lda, int *info) {
    dlauum_(uplo, n, a, lda, info);
}
