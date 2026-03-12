/* sgbsv - General banded system solver (single precision)
 * Factor using SGBTRF, then solve using SGBTRS. */
#include <blas_reference.h>

extern void sgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float *ab, const int *ldab, int *ipiv,
                    int *info);
extern void sgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float *ab,
                    const int *ldab, const int *ipiv, float *b, const int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab,
                          int *ipiv, float *b, int *ldb, int *info) {
    const char trans = 'N';
    sgbtrf_(n, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0)
        return;
    sgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

