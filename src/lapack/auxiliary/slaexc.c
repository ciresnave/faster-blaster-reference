#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaexc_(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2,
                        float *work, int *info) {
    *info = 0;
    int nn = *n, ldtv = *ldt, ldqv = *ldq;

    if (*n1 == 1 && *n2 == 1) {
        return;
    }
}

/* slaexc: no-underscore C alias for Fortran-convention slaexc_ */
FBR_EXPORT void slaexc(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2,
                        float *work, int *info) {
    slaexc_(wantq, n, t, ldt, q, ldq, j1, n1, n2, work, info);
}
