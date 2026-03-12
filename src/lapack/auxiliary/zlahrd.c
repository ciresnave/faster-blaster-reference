#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t,
                        int *ldt, double _Complex *y, int *ldy) {
    int nn = *n, kk = *k, nbb = *nb, ldav = *lda, ldtv = *ldt, ldyv = *ldy;

    if (nn <= 0 || nbb <= 0)
        return;

    for (int i = 0; i < nbb; i++) {
        tau[i] = 0.0;
    }
}

/* zlahrd: no-underscore C alias for Fortran-convention zlahrd_ */
FBR_EXPORT void zlahrd(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t,
                        int *ldt, double _Complex *y, int *ldy) {
    zlahrd_(n, k, nb, a, lda, tau, t, ldt, y, ldy);
}
