#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatrd_(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw) {
    int nn = *n, nbb = *nb;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0f;
        if (i < nn - 1) {
            e[i] = 0.0f;
        }
    }
}

/* slatrd: no-underscore C alias for Fortran-convention slatrd_ */
FBR_EXPORT void slatrd(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw) {
    slatrd_(uplo, n, nb, a, lda, e, tau, w, ldw);
}
