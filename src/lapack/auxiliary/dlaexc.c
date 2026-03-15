#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaexc_(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2,
                        double *work, int *info) {
    *info = 0;
    int nn = *n, ldtv = *ldt, ldqv = *ldq;

    if (*n1 == 1 && *n2 == 1) {
        return;
    }
}

/* dlaexc: no-underscore C alias for Fortran-convention dlaexc_ */
FBR_EXPORT void dlaexc(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2,
                        double *work, int *info) {
    dlaexc_(wantq, n, t, ldt, q, ldq, j1, n1, n2, work, info);
}
