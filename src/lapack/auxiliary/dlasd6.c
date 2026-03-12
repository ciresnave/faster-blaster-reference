#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasd6_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha,
                        double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s,
                        double *work, int *iwork, int *info) {
    *info = 0;
}

/* dlasd6: no-underscore C alias for Fortran-convention dlasd6_ */
FBR_EXPORT void dlasd6(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha,
                        double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s,
                        double *work, int *iwork, int *info) {
    dlasd6_(icompq, nl, nr, sqre, d, vf, vl, alpha, beta, idxq, perm, givptr, givcol, ldgcol, givnum, ldgnum, poles, difl, difr, z, k, c, s, work, iwork, info);
}
