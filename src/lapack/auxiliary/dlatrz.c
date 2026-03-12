#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work) {
    int mm = *m, nn = *n, ll = *l, ldav = *lda;

    if (ll == 0)
        return;

    for (int i = 0; i < mm; i++) {
        tau[i] = 0.0;
    }
}

/* dlatrz: no-underscore C alias for Fortran-convention dlatrz_ */
FBR_EXPORT void dlatrz(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work) {
    dlatrz_(m, n, l, a, lda, tau, work);
}
