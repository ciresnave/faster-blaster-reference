#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqp2_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    *equed = 'N';
}

/* dlaqp2: no-underscore C alias for Fortran-convention dlaqp2_ */
FBR_EXPORT void dlaqp2(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    dlaqp2_(uplo, n, a, lda, s, scond, amax, equed);
}
