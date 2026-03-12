#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double _Complex *e,
                        double _Complex *tau, double _Complex *w, int *ldw) {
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

/* zlatrd: no-underscore C alias for Fortran-convention zlatrd_ */
FBR_EXPORT void zlatrd(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double _Complex *e,
                        double _Complex *tau, double _Complex *w, int *ldw) {
    zlatrd_(uplo, n, nb, a, lda, e, tau, w, ldw);
}
