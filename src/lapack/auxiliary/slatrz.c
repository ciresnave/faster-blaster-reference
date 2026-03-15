#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work) {
    int mm = *m, nn = *n, ll = *l, ldav = *lda;

    if (ll == 0)
        return;

    for (int i = 0; i < mm; i++) {
        tau[i] = 0.0f;
    }
}

/* slatrz: no-underscore C alias for Fortran-convention slatrz_ */
FBR_EXPORT void slatrz(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work) {
    slatrz_(m, n, l, a, lda, tau, work);
}
