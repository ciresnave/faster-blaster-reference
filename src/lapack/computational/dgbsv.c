/* dgbsv - General banded system solver (double precision)
 * Factor using DGBTRF, then solve using DGBTRS. */
#include "../../../include/blas_attributes.h"
#include <blas_reference.h>

extern void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double *ab, const int *ldab, int *ipiv,
                    int *info);
extern void dgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double *ab,
                    const int *ldab, const int *ipiv, double *b, const int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dgbsv_(const int *n, const int *kl, const int *ku, const int *nrhs, double *AB, const int *ldab,
                          int *ipiv, double *B, const int *ldb, int *info) {
    const char trans = 'N';
    dgbtrf_(n, n, kl, ku, AB, ldab, ipiv, info);
    if (*info != 0)
        return;
    dgbtrs_(&trans, n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb, info);
}

