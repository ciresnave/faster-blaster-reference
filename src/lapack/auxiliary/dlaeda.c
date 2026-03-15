#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        double *givnum, double *q, int *qptr, double *z, int *zptr, double *work, int *info) {
    *info = 0;
}

/* dlaeda: no-underscore C alias for Fortran-convention dlaeda_ */
FBR_EXPORT void dlaeda(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        double *givnum, double *q, int *qptr, double *z, int *zptr, double *work, int *info) {
    dlaeda_(n, tlvls, curlvl, curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, zptr, work, info);
}
