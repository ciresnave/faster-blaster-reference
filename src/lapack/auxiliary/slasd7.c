#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, int *dsigma,
                        float *w, float *ww, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, int *info) {
    *info = 0;
}

/* slasd7: no-underscore C alias for Fortran-convention slasd7_ */
FBR_EXPORT void slasd7(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, int *dsigma,
                        float *w, float *ww, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, int *info) {
    slasd7_(icompq, nl, nr, sqre, k, d, z, zw, dsigma, w, ww, perm, givptr, givcol, ldgcol, givnum, ldgnum, info);
}
