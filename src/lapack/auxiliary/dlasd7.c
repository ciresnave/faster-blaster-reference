#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, int *dsigma,
                        double *w, double *ww, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, int *info) {
    *info = 0;
}

/* dlasd7: no-underscore C alias for Fortran-convention dlasd7_ */
FBR_EXPORT void dlasd7(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, int *dsigma,
                        double *w, double *ww, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, int *info) {
    dlasd7_(icompq, nl, nr, sqre, k, d, z, zw, dsigma, w, ww, perm, givptr, givcol, ldgcol, givnum, ldgnum, info);
}
