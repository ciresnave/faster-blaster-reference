#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clahrd_(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t,
                        int *ldt, float _Complex *y, int *ldy) {
    int nn = *n, kk = *k, nbb = *nb, ldav = *lda, ldtv = *ldt, ldyv = *ldy;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0f;
    }
}

/* clahrd: no-underscore C alias for Fortran-convention clahrd_ */
FBR_EXPORT void clahrd(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t,
                        int *ldt, float _Complex *y, int *ldy) {
    clahrd_(n, k, nb, a, lda, tau, t, ldt, y, ldy);
}
