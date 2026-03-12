/* banded_linear_drivers_ref.c - General Banded Linear System Drivers
 *
 * SGBSV/DGBSV/CGBSV/ZGBSV: Solve A*X=B where A is a general banded matrix.
 * Algorithm: Factor using xGBTRF (banded LU), then solve using xGBTRS.
 *
 * Expert drivers (xGBSVX) are in gbsvx_ref.c.
 * Positive-definite tridiagonal (xPTSV/xPTSVX) are in ptsv_ref.c.
 */

#include <string.h>
#include <fbr_export.h>

extern void sgbtrf_(const int *, const int *, const int *, const int *, float *, const int *, int *, int *);
extern void sgbtrs_(const char *, const int *, const int *, const int *, const int *, const float *, const int *,
                    const int *, float *, const int *, int *);
extern void dgbtrf_(const int *, const int *, const int *, const int *, double *, const int *, int *, int *);
extern void dgbtrs_(const char *, const int *, const int *, const int *, const int *, const double *, const int *,
                    const int *, double *, const int *, int *);
extern void cgbtrf_(const int *, const int *, const int *, const int *, float _Complex *, const int *, int *, int *);
extern void cgbtrs_(const char *, const int *, const int *, const int *, const int *, const float _Complex *,
                    const int *, const int *, float _Complex *, const int *, int *);
extern void zgbtrf_(const int *, const int *, const int *, const int *, double _Complex *, const int *, int *, int *);
extern void zgbtrs_(const char *, const int *, const int *, const int *, const int *, const double _Complex *,
                    const int *, const int *, double _Complex *, const int *, int *);

FBR_EXPORT void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info) {
    int m = *n;
    char trans = 'N';
    sgbtrf_(&m, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0)
        return;
    sgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

FBR_EXPORT void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info) {
    int m = *n;
    char trans = 'N';
    dgbtrf_(&m, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0)
        return;
    dgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

FBR_EXPORT void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info) {
    int m = *n;
    char trans = 'N';
    cgbtrf_(&m, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0)
        return;
    cgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

FBR_EXPORT void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info) {
    int m = *n;
    char trans = 'N';
    zgbtrf_(&m, n, kl, ku, ab, ldab, ipiv, info);
    if (*info != 0)
        return;
    zgbtrs_(&trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

/* cgbsv: no-underscore C alias for Fortran-convention cgbsv_ */
FBR_EXPORT void cgbsv(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info) {
    cgbsv_(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}

/* zgbsv: no-underscore C alias for Fortran-convention zgbsv_ */
FBR_EXPORT void zgbsv(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info) {
    zgbsv_(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
}
