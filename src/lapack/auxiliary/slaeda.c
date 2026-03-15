#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        float *givnum, float *q, int *qptr, float *z, int *zptr, float *work, int *info) {
    *info = 0;
}

/* slaeda: no-underscore C alias for Fortran-convention slaeda_ */
FBR_EXPORT void slaeda(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        float *givnum, float *q, int *qptr, float *z, int *zptr, float *work, int *info) {
    slaeda_(n, tlvls, curlvl, curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, zptr, work, info);
}
