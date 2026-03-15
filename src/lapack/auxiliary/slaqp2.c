#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqp2_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    *equed = 'N';
}

/* slaqp2: no-underscore C alias for Fortran-convention slaqp2_ */
FBR_EXPORT void slaqp2(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqp2_(uplo, n, a, lda, s, scond, amax, equed);
}
