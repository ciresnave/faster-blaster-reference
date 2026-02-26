#include <blas_reference.h>
LAPACK_AUX void slaqsb_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    *equed = 'N';
}

/* slaqsb: no-underscore C alias for Fortran-convention slaqsb_ */
void slaqsb(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqsb_(uplo, n, a, lda, s, scond, amax, equed);
}
