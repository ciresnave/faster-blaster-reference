#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr,
                        int *lddifr, float *dsigma, float *work, int *info) {
    *info = 0;
}

/* slasd8: no-underscore C alias for Fortran-convention slasd8_ */
FBR_EXPORT void slasd8(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr,
                        int *lddifr, float *dsigma, float *work, int *info) {
    slasd8_(icompq, k, d, z, vf, vl, difl, difr, lddifr, dsigma, work, info);
}
