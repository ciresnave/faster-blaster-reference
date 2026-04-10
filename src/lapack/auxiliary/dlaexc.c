#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaexc_(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2,
                        double *work, int *info) {
    *info = 0;
    int nn = *n, ldtv = *ldt, ldqv = *ldq;

    if (*n1 == 1 && *n2 == 1) {
        return;
    }
}

