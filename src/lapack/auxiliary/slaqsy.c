#include <blas_reference.h>
LAPACK_AUX void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    *equed = 'N';
}

/* slaqsy: no-underscore C alias for Fortran-convention slaqsy_ */
void slaqsy(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
