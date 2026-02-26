#include <blas_reference.h>
LAPACK_AUX void slaqsp_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    *equed = 'N';
}

/* slaqsp: no-underscore C alias for Fortran-convention slaqsp_ */
void slaqsp(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqsp_(uplo, n, a, lda, s, scond, amax, equed);
}
