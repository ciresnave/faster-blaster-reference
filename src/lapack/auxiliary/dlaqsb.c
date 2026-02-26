#include <blas_reference.h>
LAPACK_AUX void dlaqsb_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    *equed = 'N';
}

/* dlaqsb: no-underscore C alias for Fortran-convention dlaqsb_ */
void dlaqsb(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    dlaqsb_(uplo, n, a, lda, s, scond, amax, equed);
}
