#include <blas_reference.h>
LAPACK_AUX void dlaqsy_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    *equed = 'N';
}

/* dlaqsy: no-underscore C alias for Fortran-convention dlaqsy_ */
void dlaqsy(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    dlaqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
