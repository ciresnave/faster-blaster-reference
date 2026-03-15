#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatrd_(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw) {
    int nn = *n, nbb = *nb;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0;
        if (i < nn - 1) {
            e[i] = 0.0;
        }
    }
}

/* dlatrd: no-underscore C alias for Fortran-convention dlatrd_ */
FBR_EXPORT void dlatrd(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw) {
    dlatrd_(uplo, n, nb, a, lda, e, tau, w, ldw);
}
