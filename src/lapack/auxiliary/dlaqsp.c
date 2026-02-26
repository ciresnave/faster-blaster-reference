#include <blas_reference.h>
LAPACK_AUX void dlaqsp_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    *equed = 'N';
}

/* dlaqsp: no-underscore C alias for Fortran-convention dlaqsp_ */
void dlaqsp(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    dlaqsp_(uplo, n, a, lda, s, scond, amax, equed);
}
