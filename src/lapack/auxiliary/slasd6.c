#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha,
                        float *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s,
                        float *work, int *iwork, int *info) {
    *info = 0;
}

/* slasd6: no-underscore C alias for Fortran-convention slasd6_ */
FBR_EXPORT void slasd6(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha,
                        float *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s,
                        float *work, int *iwork, int *info) {
    slasd6_(icompq, nl, nr, sqre, d, vf, vl, alpha, beta, idxq, perm, givptr, givcol, ldgcol, givnum, ldgnum, poles, difl, difr, z, k, c, s, work, iwork, info);
}
