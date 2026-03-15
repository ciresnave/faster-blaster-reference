#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr,
                        int *lddifr, double *dsigma, double *work, int *info) {
    *info = 0;
}

/* dlasd8: no-underscore C alias for Fortran-convention dlasd8_ */
FBR_EXPORT void dlasd8(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr,
                        int *lddifr, double *dsigma, double *work, int *info) {
    dlasd8_(icompq, k, d, z, vf, vl, difl, difr, lddifr, dsigma, work, info);
}
